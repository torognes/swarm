/*
    SWARM

    Copyright (C) 2012-2026 Torbjorn Rognes and Frederic Mahe

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU Affero General Public License as
    published by the Free Software Foundation, either version 3 of the
    License, or (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU Affero General Public License for more details.

    You should have received a copy of the GNU Affero General Public License
    along with this program.  If not, see <http://www.gnu.org/licenses/>.

    Contact: Torbjorn Rognes <torognes@ifi.uio.no>,
    Department of Informatics, University of Oslo,
    PO Box 1080 Blindern, NO-0316 Oslo, Norway
*/

#include "swarm.hpp"
#include "db.hpp"
#include "utils/ceil_divide.hpp"  // ceil_divide
#include "utils/fatal.hpp"
#include "utils/hasher_fnv1a.hpp"
#include "utils/hasher_generic.hpp"
#include "utils/input_output.hpp"
#include "utils/make_unique.hpp"  // utils::make_unique
#include "utils/nt_codec.hpp"
#include "utils/print_view.hpp"  // fprint, fprint_integer
#include "utils/progress.hpp"
#include "utils/seq_index.hpp"
#include "utils/seqinfo.hpp"  // struct seqinfo_s
#include "utils/view.hpp"
// Needed even though nothing below names it: fatal() streams its arguments
// from a template in fatal.hpp, and the operator is looked up where that
// template is instantiated -- here. misc-include-cleaner reports it as
// unused for that reason; removing it breaks the build.
#include "utils/view_stream.hpp"  // operator<<(std::ostream &, View<char>)
#include "utils/zobrist.hpp"  // Zobrist
#include "utils/line_buffer.hpp"
#include <algorithm>  // std::all_of() std::copy_n() std::find() std::find_if_not() std::max() std::min() std::search() std::sort()
#include <array>
#include <cassert>  // assert()
#include <cerrno>  // errno, ERANGE
#include <cstddef>  // std::ptrdiff_t
#include <cstdint>  // int64_t, uint64_t
#include <cstdio>  // std::FILE, fileno // stdio.h: fdopen, ssize_t, getline
#include <cstdlib>  // std::strtoll()
#include <functional>  // std::reference_wrapper
#include <iterator>  // std::next()
#include <limits>
#include <memory>  // std::unique_ptr
#include <sys/stat.h>  // fstat, S_ISREG, stat
#include <vector>


// anonymous namespace: limit visibility and usage to this translation unit
namespace {

  constexpr unsigned int memchunk {1U << 20U};  // 1 megabyte
  constexpr unsigned int nt_per_byte {4};  // 2-bit fields, four per byte
  // the classifier below is indexed with an unsigned char, so it must
  // cover the whole byte range and not just its 7-bit ascii half
  constexpr auto uchar_max = std::numeric_limits<unsigned char>::max();
  constexpr long unsigned int n_chars {uchar_max + 1};  // 256 byte values
  constexpr unsigned int max_header_length {16777216 - 1};  // 2^24 minus 1
  constexpr unsigned int max_sequence_length {67108861};  // (2^26 - 3)
  // for longer sequences, 'zobrist_tab_byte_base' is bigger than 8 x
  // 2^32 (512 x max_sequence_length) and cannot be addressed with
  // uint32 pointers, which leads to a segmentation fault

  // Nucleotide character classification: the lookup table built by
  // make_nt_classifier() returns one of these for every byte value.
  // The four nucleotide values are also the packed 2-bit encoding,
  // so they can be passed straight to Nt_packer::push() after a cast
  // to the underlying type. Ordering matters: bases < skip < illegal,
  // so the hot-path test is a single "<" comparison.
  enum struct Nt_class : uint8_t {
    a       = 0,
    c       = 1,
    g       = 2,
    t       = 3,
    skip    = 4,
    illegal = 5,
  };

  struct File_info {
    uint64_t filesize {0};
    bool is_regular {false};
  };


  struct Seq_stats {
    uint64_t nucleotides {0};
    unsigned int longestheader {0};
    int missingabundance {0};
    uint64_t missingabundance_lineno {0};
    View<char> missingabundance_header;  // empty through View's own initializers
    unsigned int n_sequences {0};
    unsigned int longest_sequence {0};
    bool has_duplicates {false};
  };


  struct Parse_result {
    std::vector<struct Entry> entries;
    struct Seq_stats stats;
  };


  // Result of a successful abundance-annotation parse. 'found' is the
  // discriminator: when false, the other fields are meaningless.
  struct Abundance_match {
    int     start    {0};
    int     end      {0};
    int64_t number   {0};
    bool    found    {false};
    bool    overflow {false};  // a digit run was matched but exceeds int64_t
  };


  // Outcome of converting a matched digit run into an int64_t:
  // ok        - parsed into a representable value
  // overflow  - the digit run exceeds int64_t (errno == ERANGE)
  // malformed - strtoll stopped before the end of the run (defensive:
  //             callers pre-validate the run with std::all_of(is_digit))
  enum struct Abundance_status : unsigned char { ok, overflow, malformed };


  auto make_nt_classifier() -> std::array<Nt_class, n_chars> {
    // every byte value falls into exactly one of: nucleotide (A/C/G/T/U,
    // case insensitive) -> packed 2-bit encoding; line terminator
    // (CR or LF) -> silently skipped; anything else -> fatal error
    std::array<Nt_class, n_chars> table {};
    table.fill(Nt_class::illegal);
    table['A'] = Nt_class::a;  table['a'] = Nt_class::a;
    table['C'] = Nt_class::c;  table['c'] = Nt_class::c;
    table['G'] = Nt_class::g;  table['g'] = Nt_class::g;
    table['T'] = Nt_class::t;  table['t'] = Nt_class::t;
    table['U'] = Nt_class::t;  table['u'] = Nt_class::t;
    table['\n'] = Nt_class::skip;
    table['\r'] = Nt_class::skip;
    return table;
  }


  // The four nucleotides of every possible packed byte, as the ascii
  // characters Sequence_printer::print() writes, so that decoding a byte is one lookup
  // and one 4-character copy instead of four shift-mask-lookup-store
  // rounds. 1 KB, read only where the next thing to happen is a stdio
  // write.
  //
  // Nucleotides are packed lowest field first, so the byte 0x01 spells
  // "CAAA" and not "AAAC". The groups are therefore computed from
  // nt_extract() rather than written out as literals: transcribing 1024
  // characters by hand is precisely where that order gets reversed, and
  // deriving them cannot drift from the packing they decode.
  auto make_nt_quartets() -> std::array<char, nt_per_byte * n_chars> {
    static constexpr std::array<char, 32> sym_nt =
      {'-', 'A', 'C', 'G', 'T', ' ', ' ', ' ',
       ' ', ' ', ' ', ' ', ' ', ' ', ' ', ' ',
       ' ', ' ', ' ', ' ', ' ', ' ', ' ', ' ',
       ' ', ' ', ' ', ' ', ' ', ' ', ' ', ' ',};
    std::array<char, nt_per_byte * n_chars> table {};
    for (auto value = 0UL; value < n_chars; ++value) {
      for (auto field = 0U; field < nt_per_byte; ++field) {
        table[(nt_per_byte * value) + field] =
          sym_nt[1U + nt_extract(static_cast<char>(value), field)];
      }
    }
    return table;
  }

  // Deliberately here and not a function-local static in print():
  // there, GCC -O3 unrolls the initialiser into the function itself
  // (133 -> 2680 bytes, plus a guard variable tested on every call).
  // At namespace scope the initialiser runs once, before main().
  auto const nt_quartets = make_nt_quartets();


  auto warn_if_file_is_not_regular(struct Parameters const & parameters, bool const is_regular) -> void {
    if (not is_regular) {
      fprint(parameters.logfile, "Waiting for data... (hit Ctrl-C and run 'swarm -h' if you meant to read data from a file)\n");
    }
  }


  auto get_file_info(std::FILE * const input_handle) -> struct File_info {
    // get file size and file type (regular or pipe)
    // POSIX; C++17 refactoring: std::filesystem::file_size
    struct File_info file_info;
    struct stat fstat_buffer;  // refactoring: add initializer '{}' (warning with GCC < 5)

    // A stream that cannot be inspected is treated as a pipe rather than
    // refused. Both of these values only ever *improve* the run: filesize
    // sizes an initial reserve() and the read-progress denominator, and
    // is_regular decides whether that progress is reported at all. Neither
    // is needed to cluster the input.
    //
    // The fallback is not a new code path: a pipe is not S_ISREG, so every
    // "swarm -" and every piped invocation already produces exactly this
    // result -- filesize 0, is_regular false -- and prints "Waiting for
    // data..." followed by a progress line that jumps from 0 % to 100 %.
    // The default-constructed File_info is that state.
    //
    // Note that is_regular is what guards progress.update() at the read
    // loop below, and update() divides by filesize. That guard is therefore
    // load-bearing twice over: without it a zero filesize would divide by
    // zero, and this is now a second way to reach a zero filesize.
    //
    // Whatever eventually replaces the three markers here must ask the
    // operating system about the *file*, and must never ask the *stream*
    // for its size. Seeking to the end is the usual way to size a
    // std::istream, and on a FIFO that seek fails: it sets failbit,
    // failbit is sticky, and every later read returns nothing. swarm then
    // sees an empty input, clusters nothing and exits 0 -- the same silent
    // success the ferror() check in CloseFileHandle exists to stop, except
    // that the istream form of that check does not catch it. After a
    // failed seek bad() is false, and fail() is true at the end of every
    // healthy read as well, so only eof() tells the two apart.
    //
    // C++17 file_size() carries a sharper version of the same trap: on a
    // FIFO it reports "Operation not supported" and returns
    // uintmax_t(-1), which initial_allocation() below would take for an
    // exabyte and pass to reserve(). It is safe only behind the is_regular
    // test this function already makes, which is why that test comes
    // first and the size second.
    if (fstat(fileno(input_handle), &fstat_buffer) != 0) { // POSIX; C++17 refactoring: std::filesystem::status
      return file_info;
    }
    file_info.is_regular = S_ISREG(fstat_buffer.st_mode);  // POSIX; C++17 refactoring: std::filesystem::is_regular_file
    file_info.filesize = file_info.is_regular ? static_cast<uint64_t>(fstat_buffer.st_size) : 0U;
    return file_info;
  }


  // Both database vectors follow the same growth plan, so the two
  // helpers below are templates: sizes and offsets count elements of
  // the vector -- bytes for the header vector, 64-bit words for the
  // packed-sequence vector -- and the memchunk growth step is a byte
  // budget, converted to whole elements.
  template <typename element>
  auto initial_allocation(std::vector<element> & data_v, uint64_t const filesize) -> void {
    static constexpr uint64_t chunk_elements {memchunk / sizeof(element)};
    auto const minimal_reserve = (filesize >> 2U) / sizeof(element);  // 1/4 of filesize
    if (minimal_reserve > chunk_elements) {
      // in-RAM data cannot be smaller than 1/4 of the on-disk data
      data_v.reserve(minimal_reserve);
    }
    data_v.resize(chunk_elements);
  }


  template <typename element>
  auto linear_resize_if_need_be(std::vector<element> & data_v, uint64_t const minimal_size) -> void {
    static constexpr uint64_t chunk_elements {memchunk / sizeof(element)};
    auto const current_size = data_v.size();
    if (current_size > minimal_size) { return; }
    auto new_size = current_size;
    while (minimal_size > new_size) {
      assert(new_size <= std::numeric_limits<uint64_t>::max() - chunk_elements);
      new_size += chunk_elements;
    }
    data_v.resize(new_size);
  }


  // A database buffer while parsing: the storage, plus how much of it
  // is in use. The vector's own size() is not that number -- it is the
  // allocated length, grown in memchunk steps -- so the two had to travel
  // together, as a (data_v, datalen) argument pair through eight parsing
  // helpers, each writing through &data_v[datalen] after its own growth
  // call. Growth, the used length and the writes live here instead.
  //
  // A template because the database is two such buffers with different
  // element types: the '\0'-terminated headers in a byte vector
  // (Sink<char>) and the packed sequences in a 64-bit word vector
  // (Sink<uint64_t>). size() and the offsets derived from it count
  // elements, not bytes. Only the members a specialization uses are
  // instantiated, so the word sink compiles without append()'s
  // View<uint64_t> ever existing.
  //
  // Holds a reference rather than owning the vector: the caller keeps the
  // storage, because build_index() later takes raw pointers into it.
  template <typename element>
  class Sink {
  public:
    explicit Sink(std::vector<element> & storage) noexcept
      : storage_ (storage) {
    }

    // Elements written so far, and the offset the next append will land on.
    auto size() const noexcept -> uint64_t { return used_; }

    // The in-RAM form cannot be smaller than a quarter of the on-disk
    // form, so reserve that much up front for a regular file.
    auto reserve_for_file(uint64_t const filesize) -> void {
      initial_allocation(storage(), filesize);
    }

    auto append(View<element> const values) -> void {
      linear_resize_if_need_be(storage(), used_ + values.size());
      std::copy_n(values.cbegin(), values.size(),
                  std::next(storage().begin(), static_cast<std::ptrdiff_t>(used_)));
      used_ += values.size();
    }

    auto append_element(element const value) -> void {
      linear_resize_if_need_be(storage(), used_ + 1);
      storage()[used_] = value;
      ++used_;
    }

    // Reclaim the slack the growth steps left, before anything takes raw
    // pointers into the storage (a later shrink would reallocate and
    // dangle them). shrink_to_fit reallocates down to size(), so lower
    // size() to the used length first.
    auto shrink_to_used() -> void {
      storage().resize(used_);
      storage().shrink_to_fit();
    }

  private:
    // A reference_wrapper rather than a plain reference: a reference
    // member would delete the assignment operator, which is what
    // cppcoreguidelines-avoid-const-or-ref-data-members reports. The borrow
    // documented above is unchanged -- the caller still owns the storage --
    // and storage() hands the vector back so the members read as before.
    std::reference_wrapper<std::vector<element>> storage_;
    uint64_t used_ {0};

    auto storage() noexcept -> std::vector<element> & { return storage_; }
  };


  // Pack 4 nucleotides per byte into a 64-bit accumulator and flush
  // it to the word sink as one element whenever it fills up (the sink's
  // element type is the accumulator's, so this is a plain store, with
  // no memcpy or punning involved). A final flush() at end-of-sequence
  // writes the partially-filled buffer padded with zeros (so each
  // sequence occupies a whole number of words and the byte-level
  // layout of a sequence is unchanged).
  struct Nt_packer {
    auto push(uint64_t const nucleotide_code, Sink<uint64_t> & sink) -> void
    {
      buffer |= nucleotide_code << (2 * filled);
      ++filled;
      if (filled == capacity) { flush(sink); }
    }

    // flush the partially-filled buffer at end-of-sequence, if any
    auto finalize(Sink<uint64_t> & sink) -> void
    {
      if (filled > 0) { flush(sink); }
    }

  private:
    uint64_t buffer {0};
    unsigned int filled {0};
    static constexpr unsigned int capacity {4 * sizeof(buffer)};  // 32 bases per uint64

    auto flush(Sink<uint64_t> & sink) -> void
    {
      sink.append_element(buffer);
      buffer = 0;
      filled = 0;
    }
  };


  // Validate the '>' header line, copy the header bytes (everything
  // after '>' up to the first space, CR or LF) into the header vector,
  // and fill entry.header. Updates seq_stats.longestheader and aborts
  // when max_header_length is exceeded.
  auto store_header(Line_buffer const & line_buf,
                    struct Entry & entry,
                    Sink<char> & sink,
                    struct Seq_stats & seq_stats) -> void
  {
    if (line_buf.peek_first() != '>') {
      fatal("Illegal header line in fasta file.");
    }

    // The search returns size_t; check the untruncated length against
    // max_header_length before narrowing to unsigned int, so a header
    // longer than 4 GiB cannot wrap to a small value and slip through.
    static constexpr std::array<char, 3> header_separators {{' ', '\r', '\n'}};
    auto const header_line = line_buf.view().drop(1);  // drop the '>'
    auto const * const separator = std::find_first_of(header_line.cbegin(),
                                                      header_line.cend(),
                                                      header_separators.cbegin(),
                                                      header_separators.cend());
    auto const headerlen_full =
      static_cast<std::size_t>(std::distance(header_line.cbegin(), separator));

    if (headerlen_full > max_header_length) {
      fatal("Headers longer than 16,777,215 symbols are not supported.");
    }

    auto const headerlen = static_cast<unsigned int>(headerlen_full);

    seq_stats.longestheader = std::max(headerlen, seq_stats.longestheader);

    entry.header.offset = sink.size();
    entry.header.length = headerlen;  // '>' removed, so header is one byte shorter
    sink.append(header_line.first(headerlen));
    sink.append_element('\0');
  }


  // Read sequence lines starting at line_buf (already loaded with the
  // first line after a header) until the next header or end of input.
  // Pack nucleotides into the word vector via Nt_packer, validate
  // characters, enforce max_sequence_length, and write entry.sequence
  // + the running counters in seq_stats. Stops with line_buf holding
  // the line that broke the loop ('>' or '\0').
  auto parse_sequence_body(Line_buffer & line_buf, std::FILE * const stream,
                           std::array<Nt_class, n_chars> const & classify,
                           Sink<uint64_t> & sink,
                           uint64_t & filepos, uint64_t & lineno,
                           struct Entry & entry,
                           struct Seq_stats & seq_stats) -> void
  {
    static constexpr int start_chars_range {32};  // visible ascii chars: 32-126
    static constexpr int end_chars_range {126};

    Nt_packer packer;
    uint64_t length {0};
    entry.sequence.offset = sink.size();

    while ((not line_buf.at_end()) and (line_buf.peek_first() != '>')) {
        for (auto const byte : line_buf.view()) {
            auto const character = static_cast<unsigned char>(byte);
            auto const category = classify[character];
            if (category < Nt_class::skip) {
                packer.push(static_cast<uint8_t>(category), sink);
                ++length;
              }
            else if (category == Nt_class::illegal) {
                if ((character >= start_chars_range) and (character <= end_chars_range)) {
                  fatal("Illegal character '", static_cast<char>(character),
                        "' in sequence on line ", lineno, ".");
                }
                // "byte value" rather than "ascii no": this branch reports
                // every byte the branch above cannot print, which since the
                // classifier covers the whole byte range includes 128 to 255,
                // and those are not ascii character numbers
                fatal("Illegal character (byte value ", static_cast<unsigned int>(character),
                      ") in sequence on line ", lineno, ".");
              }
            // else: Nt_class::skip (CR or LF), silently ignored
          }

        /* check length of longest sequence */
        if (length > max_sequence_length) {
          fatal("Sequences longer than 67,108,861 symbols are not supported.");
        }

        line_buf.read_next(stream, filepos);

        ++lineno;
      }

    /* fill in real length */

    entry.sequence.length = length;

    if (length == 0) {
        fatal("Empty sequence found on line ", lineno - 1, ".");
      }

    seq_stats.nucleotides += length;
    seq_stats.longest_sequence = std::max(static_cast<unsigned int>(length), seq_stats.longest_sequence);


    /* save remaining padded 64-bit value with nt's, if any */

    packer.finalize(sink);
  }


  // Convert a validated, null-terminated run of decimal digits in
  // [digits_begin, digits_end) into an int64_t abundance value. Reports
  // overflow (errno == ERANGE) distinctly from a malformed run so the
  // caller can tell "abundance too large" apart from "no annotation".
  //
  // std::strtoll rather than std::stoll: stoll reports failure by throwing,
  // and swarm handles no exceptions -- and the distinction above is exactly
  // what an exception would flatten. std::from_chars is C++17.
  // C++17 refactoring: std::from_chars
  auto parse_abundance_digits(char const * const digits_begin,
                              char const * const digits_end,
                              int64_t & number) -> Abundance_status
  {
    static constexpr int base_value {10};
    char * end_ptr {nullptr};
    errno = 0;
    number = std::strtoll(digits_begin, &end_ptr, base_value);
    if (errno == ERANGE) {
      return Abundance_status::overflow;
    }
    if (end_ptr != digits_end) {
      return Abundance_status::malformed;
    }
    return Abundance_status::ok;
  }


  // Predicate for the digit run of an abundance annotation, shared by the
  // two annotation formats below. The range is spelled out rather than
  // delegated to std::isdigit(), which is locale-dependent and takes an
  // int, so a char argument would first have to be cast to unsigned char
  // to avoid undefined behaviour on the negative values a signed char can
  // hold.
  constexpr auto is_digit(char const character) noexcept -> bool {
    return (character >= '0') and (character <= '9');
  }


  auto find_swarm_abundance(View<char> const header_view) -> Abundance_match
  {
    /*
      Identify the first occurence of the pattern (_)([0-9]+)$
      in the header string.
    */

    // Find the last '_' via reverse scan over the header view.
    auto const r_underscore = std::find(header_view.crbegin(),
                                        header_view.crend(), '_');
    if (r_underscore == header_view.crend()) {
      return Abundance_match{};
    }

    // base() of a reverse iterator points one past the matched element,
    // i.e. at the first byte after the '_'.
    auto const * const digits_begin = r_underscore.base();
    auto const * const digits_end   = header_view.cend();
    auto const n_digits = static_cast<std::size_t>(
      std::distance(digits_begin, digits_end));

    if (n_digits == 0) {
      return Abundance_match{};
    }
    if (not std::all_of(digits_begin, digits_end, is_digit)) {
      return Abundance_match{};
    }

    auto const underscore_offset = std::distance(header_view.cbegin(),
                                                 std::prev(digits_begin));
    assert(underscore_offset >= 0);
    assert(underscore_offset <= std::numeric_limits<int>::max());
    assert(n_digits <= static_cast<std::size_t>(std::numeric_limits<int>::max()));

    Abundance_match match;
    match.start = static_cast<int>(underscore_offset);
    match.end   = match.start + 1 + static_cast<int>(n_digits);

    // strtoll still requires null-termination at the end of the digit run;
    // header_view points into Data::data_header_, where each header is
    // followed by a '\0' byte written at parse time.
    // The digit run has no length cap (leading zeros make long runs with
    // small values legitimate); flag values that overflow so the caller
    // reports them as too large rather than as a missing annotation.
    auto const status = parse_abundance_digits(digits_begin, digits_end, match.number);
    if (status == Abundance_status::overflow) {
      match.overflow = true;  // found stays false
      return match;
    }
    if (status != Abundance_status::ok) {
      return Abundance_match{};  // malformed run: treat as no annotation
    }
    match.found  = true;
    return match;
  }


  auto find_usearch_abundance(View<char> const header_view) -> Abundance_match
  {
    /*
      Identify the first occurence of the pattern (^|;)size=([0-9]+)(;|$)
      in the header string.
    */

    static constexpr std::array<char, 5> attribute {{'s', 'i', 'z', 'e', '='}};

    auto const * const header_begin = header_view.cbegin();
    auto const * const header_end   = header_view.cend();
    auto const * search_from = header_begin;

    while (search_from != header_end) {
        auto const * const match = std::search(search_from, header_end,
                                               attribute.cbegin(),
                                               attribute.cend());
        if (match == header_end) {
          return Abundance_match{};
        }

        auto const * const digits_begin = std::next(match, static_cast<std::ptrdiff_t>(attribute.size()));

        /* left context: start of header or ';' */
        bool const left_ok = (match == header_begin)
                          or (*std::prev(match) == ';');

        /* digit run, then right context: end of header or ';' */
        auto const * const digits_end = std::find_if_not(digits_begin, header_end,
                                                         is_digit);
        auto const n_digits = std::distance(digits_begin, digits_end);
        bool const right_ok = (digits_end == header_end)
                           or (*digits_end == ';');

        if (left_ok and (n_digits > 0) and right_ok) {
            auto const match_offset = std::distance(header_begin, match);
            assert(match_offset >= 0);
            assert(match_offset <= std::numeric_limits<int>::max());

            Abundance_match result;
            result.start = (match_offset > 0) ? static_cast<int>(match_offset - 1) : 0;

            // include the trailing ';' when present, otherwise stop at end
            auto end_offset = std::distance(header_begin, digits_end);
            if (digits_end != header_end) {
              ++end_offset;
            }
            assert(end_offset <= std::numeric_limits<int>::max());
            result.end = static_cast<int>(end_offset);

            // strtoll still requires null-termination at the end of the
            // digit run; the digit run is always followed by either ';'
            // or the '\0' at the end of the header in Data::data_header_.
            // Flag values that overflow int64_t so the caller reports
            // them as too large rather than as a missing annotation.
            auto const status = parse_abundance_digits(digits_begin, digits_end, result.number);
            if (status == Abundance_status::overflow) {
              result.overflow = true;  // found stays false
              return result;
            }
            if (status != Abundance_status::ok) {
              return Abundance_match{};  // malformed run: treat as no annotation
            }
            result.found  = true;
            return result;
          }

        // skip past this 'size=' and keep scanning
        search_from = digits_begin;
      }

    return Abundance_match{};
  }


  auto find_abundance(struct seqinfo_s & seqinfo, struct Seq_stats & seq_stats, uint64_t const lineno,
                      bool const opt_usearch_abundance, int64_t const opt_append_abundance) -> void
  {
    auto const & header_view = seqinfo.header_view;

    /* read size/abundance annotation */
    auto const match = opt_usearch_abundance
      ? find_usearch_abundance(header_view)  /* (^|;)size=([0-9]+)(;|$) */
      : find_swarm_abundance(header_view);   /* (_)([0-9]+)$ */

    int64_t abundance = 0;
    int start = match.start;
    int end   = match.end;

    if (match.found) {
        if (match.number <= 0) {
          fatal("Illegal abundance value on line ", lineno, ":\n",
                header_view, "\nAbundance values should be positive integers.");
        }
        abundance = match.number;
      }
    else if (match.overflow)
      {
        fatal("Abundance value on line ", lineno, " is too large:\n",
              header_view,
              "\nAbundance values must fit a 64-bit signed integer.");
      }
    else
      {
        start = static_cast<int>(header_view.size());
        end = start;

        if (opt_append_abundance != 0) {
          abundance = opt_append_abundance;
        }
        else
          {
            ++seq_stats.missingabundance;
            // record the position of the first missing abundance entry
            if (seq_stats.missingabundance == 1) {
                seq_stats.missingabundance_lineno = lineno;
                seq_stats.missingabundance_header = header_view;
              }
          }
      }

    seqinfo.abundance = static_cast<uint64_t>(abundance);
    seqinfo.abundance_start = start;
    seqinfo.abundance_end = end;
  }


  auto abort_if_duplicated_sequences(struct Seq_stats const & seq_stats) -> void {
    if (not seq_stats.has_duplicates) { return; }
    fatal(
          "some fasta entries have identical sequences.\n"
          "Swarm expects dereplicated fasta files.\n"
          "Such files can be produced with swarm or vsearch:\n"
          " swarm -d 0 -w derep.fasta -o /dev/null input.fasta\n"
          "or\n"
          " vsearch --derep_fulllength input.fasta --sizein --sizeout --output derep.fasta");
  }


  auto abort_if_missing_abundance(struct Seq_stats const & seq_stats) -> void {
    if (seq_stats.missingabundance == 0) { return; }
    fatal("Abundance annotations not found for ",
          seq_stats.missingabundance, " sequences, starting on line ",
          seq_stats.missingabundance_lineno, ".\n>",
          seq_stats.missingabundance_header, "\n",
          "Fasta headers must end with abundance annotations (_INT or ;size=INT).\n"
          "The -z option must be used if the abundance annotation is in the latter format.\n"
          "Abundance annotations can be produced by dereplicating the sequences.\n"
          "The header is defined as the string comprised between the \">\" symbol\n"
          "and the first space or the end of the line, whichever comes first.");
  }


  auto sort_index_if_need_be(struct Parameters const & parameters,
                             std::vector<struct seqinfo_s> & seqindex_v) -> void {
    Progress const progress("Abundance sorting:", 1, parameters);

    auto compare_entries = [](struct seqinfo_s const & lhs,
                              struct seqinfo_s const & rhs) -> bool {
      // sort by decreasing abundance
      if (lhs.abundance > rhs.abundance) {
        return true;
      }

      if (lhs.abundance < rhs.abundance) {
        return false;
      }

      // ...then ties are sorted by header (lexicographical order)
      return lhs.header_view < rhs.header_view;
    };

    if (not std::is_sorted(seqindex_v.begin(), seqindex_v.end(),
                           compare_entries)) {
      std::sort(seqindex_v.begin(), seqindex_v.end(), compare_entries);
    }
    progress.done();
  }


  auto print_user_report(struct Parameters const & parameters,
                         struct Seq_stats const & seq_stats) -> void {
    fprint(parameters.logfile, "Database info:     ");
    fprint_integer(parameters.logfile, seq_stats.nucleotides);
    fprint(parameters.logfile, " nt in ");
    fprint_integer(parameters.logfile, seq_stats.n_sequences);
    fprint(parameters.logfile, " sequences, longest ");
    fprint_integer(parameters.logfile, seq_stats.longest_sequence);
    fprint(parameters.logfile, " nt\n");
  }


  auto parse_fasta(struct Parameters const & parameters,
                   std::vector<char> & header_v,
                   std::vector<uint64_t> & sequence_v) -> struct Parse_result {
    static constexpr unsigned int linealloc {2048};

    auto const classify = make_nt_classifier();
    struct Parse_result result;
    auto & seq_stats = result.stats;
    auto & entries = result.entries;
    Sink<char> header_sink {header_v};
    Sink<uint64_t> sequence_sink {sequence_v};

    /* open input file or stream */

    // never empty: defaults to '-' (stdin), and cli.cpp rejects an empty
    // positional argument
    assert(not parameters.input_filename.empty());

    auto const input_fp_handle = fopen_input(parameters.input_filename);
    if (not input_fp_handle) {
        fatal("Unable to open input data file (", parameters.input_filename, ").\n");
      }

    auto const file_info = get_file_info(input_fp_handle.get());
    warn_if_file_is_not_regular(parameters, file_info.is_regular);

    /* allocate space */
    header_sink.reserve_for_file(file_info.filesize);
    sequence_sink.reserve_for_file(file_info.filesize);

    uint64_t filepos = 0;

    Line_buffer line_buf{linealloc};

    uint64_t lineno {1};


    Progress progress("Reading sequences:", file_info.filesize, parameters);

    line_buf.read_next(input_fp_handle.get(), filepos);

    while (not line_buf.at_end()) {
        /* read header */
        /* the header ends at a space, cr, lf or null character */

        struct Entry entry;
        entry.lineno = lineno;

        store_header(line_buf, entry, header_sink, seq_stats);

        /* get next line */

        line_buf.read_next(input_fp_handle.get(), filepos);

        ++lineno;


        /* read and store sequence */

        parse_sequence_body(line_buf, input_fp_handle.get(), classify,
                            sequence_sink, filepos, lineno,
                            entry, seq_stats);

        ++seq_stats.n_sequences;
        entries.push_back(entry);

        if (file_info.is_regular) {
          progress.update(filepos);
        }
      }
    progress.done();

    // Both vectors were grown with std::vector::resize, which doubles
    // capacity on reallocation, so each can hold up to ~2x the elements
    // really used. Reclaim that slack now: before build_index takes raw
    // pointers into them, and before the memory-heavy clustering phase.
    header_sink.shrink_to_used();
    sequence_sink.shrink_to_used();

    // Line_buffer is destroyed on return; indexing/hashing in
    // build_index can use the released memory
    return result;
  }


  // Populate header_view and the (seq, seqlen) pointer pair from a
  // parsed Entry into its destination seqinfo slot. Both offsets count
  // their vector's elements -- bytes for the header, 64-bit words for
  // the sequence -- and the sequence pointer keeps the storage's own
  // element type, so no cast is involved; byte-level consumers rebind
  // through View::as_bytes() instead.
  auto populate_views_from_entry(struct seqinfo_s & a_sequence,
                                 struct Entry const & entry,
                                 std::vector<char> const & header_v,
                                 std::vector<uint64_t> const & sequence_v) -> void {
    a_sequence.header_view = make_view(header_v)
      .subview(static_cast<std::size_t>(entry.header.offset), entry.header.length);
    a_sequence.seqlen = static_cast<unsigned int>(entry.sequence.length);
    a_sequence.seq    = std::next(sequence_v.data(),
                                  static_cast<std::ptrdiff_t>(entry.sequence.offset));
  }


  // Compute the identifier subview within header_view, given the
  // abundance range already filled in by find_abundance(). Aborts if
  // the identifier would be empty.
  auto compute_identifier_view(struct seqinfo_s const & a_sequence) -> View<char> {
    auto const headerlen_signed = static_cast<int>(a_sequence.header_view.size());
    if ((a_sequence.abundance_start == 0) and
        (a_sequence.abundance_end == headerlen_signed)) {
      fatal("Empty sequence identifier.");
    }

    int id_start {0};
    int id_len {0};
    if (a_sequence.abundance_start > 0) {
        /* id first, then abundance (e.g. >name;size=1 or >name_1) */
        id_start = 0;
        id_len = a_sequence.abundance_start;
      }
    else
      {
        /* abundance first then id (e.g. >size=1;name) */
        id_start = a_sequence.abundance_end;
        id_len = headerlen_signed - a_sequence.abundance_end;
      }

    return a_sequence.header_view.subview(
      static_cast<std::size_t>(id_start),
      static_cast<std::size_t>(id_len));
  }


  // Insert id_view into a flat open-addressing dedup table; abort
  // with the offending identifier in the error message if it was
  // already present. Linear probing on collision; the empty default-
  // constructed View<char> marks unused slots (a real identifier
  // cannot be empty - the caller has already aborted on those).
  auto register_unique_identifier(std::vector<View<char>> & hdr_table,
                                  View<char> const id_view) -> void {
    GenericHash<fnv1a> const hdr_hasher;
    auto const hdr_table_size = hdr_table.size();
    auto hdr_idx = hdr_hasher(id_view) % hdr_table_size;
    while (not hdr_table[hdr_idx].empty()) {
      if (hdr_table[hdr_idx] == id_view) {
        fatal("Duplicated sequence identifier: ", id_view);
      }
      hdr_idx = (hdr_idx + 1) % hdr_table_size;
    }
    hdr_table[hdr_idx] = id_view;
  }


  // The Sequence value for one index entry: the packed words viewed
  // with their word count, plus the nucleotide count. seqinfo_s stores
  // the nucleotide count only, so the word count is derived here rather
  // than at each call site -- one place where
  // encoded.size() == nt_wordlength(length) has to hold.
  auto sequence_of(struct seqinfo_s const & entry) -> Sequence {
    return {View<uint64_t>{entry.seq, nt_wordlength(entry.seqlen)}, entry.seqlen};
  }


  // Open-addressed lookup over seqhashtable, used when d > 0
  // (d = 0 is the dereplication mode and accepts duplicates).
  // Returns true if an identical sequence was already inserted;
  // otherwise records a_sequence at the probed slot and returns false.
  auto is_duplicate_sequence(std::vector<struct seqinfo_s *> & seqhashtable,
                             uint64_t const seqhashsize,
                             struct seqinfo_s & a_sequence) -> bool {
    uint64_t seqhashindex = a_sequence.seqhash % seqhashsize;
    struct seqinfo_s const * seqfound {nullptr};

    while ((seqfound = seqhashtable[seqhashindex]) != nullptr) {
        if ((seqfound->seqhash == a_sequence.seqhash) and
            (seqfound->seqlen == a_sequence.seqlen) and
            (sequence_of(*seqfound).encoded == sequence_of(a_sequence).encoded)) {
          return true;
        }
        seqhashindex = (seqhashindex + 1) % seqhashsize;
      }

    seqhashtable[seqhashindex] = &a_sequence;
    return false;
  }


  // Pass 1a: header-side population for every entry. Sets up the
  // header_view and (seq, seqlen) pair from the parser entry, then
  // extracts the abundance annotation. Empty identifiers are caught
  // later, in detect_duplicate_identifiers().
  auto index_headers(struct Parameters const & parameters,
                     std::vector<char> const & header_v,
                     std::vector<uint64_t> const & sequence_v,
                     std::vector<struct Entry> const & entries,
                     struct Seq_stats & seq_stats,
                     std::vector<struct seqinfo_s> & seqindex_v) -> void {
    Progress progress_hdr("Indexing headers:  ", seq_stats.n_sequences, parameters);
    auto entry_it = entries.cbegin();
    for (auto & a_sequence: seqindex_v) {
        populate_views_from_entry(a_sequence, *entry_it, header_v, sequence_v);

        /* get amplicon abundance */
        find_abundance(a_sequence, seq_stats, entry_it->lineno,
                       parameters.opt_usearch_abundance, parameters.opt_append_abundance);

        progress_hdr.increment();
        ++entry_it;
      }
    progress_hdr.done();
  }


  // Pass 1b: detect duplicated identifiers. Walks the populated
  // seqindex_v, computes each identifier subview from the abundance
  // range filled by index_headers(), and inserts it
  // into a local open-addressing dedup table. The table is sized at
  // 2 * n_sequences so the load factor stays <= 0.5: with linear
  // probing this keeps the expected probe length around 1.5 slots,
  // matching the original pre-std::unordered_set implementation. The
  // table is local so its storage is released before the sequence
  // passes allocate their own hashtable. Aborts on a duplicated or
  // empty identifier (compute_identifier_view() catches the latter).
  auto detect_duplicate_identifiers(struct Seq_stats const & seq_stats,
                                    std::vector<struct seqinfo_s> const & seqindex_v,
                                    struct Parameters const & parameters) -> void {
    auto const hdr_table_size = uint64_t{2} * seq_stats.n_sequences;
    std::vector<View<char>> hdr_table(hdr_table_size);

    Progress progress_dup("Checking identifiers:", seq_stats.n_sequences, parameters);
    for (auto const & a_sequence: seqindex_v) {
        register_unique_identifier(hdr_table, compute_identifier_view(a_sequence));
        progress_dup.increment();
      }
    progress_dup.done();
  }


  // Pass 2a: compute the Zobrist hash for every sequence. Always run,
  // including in dereplication mode (d = 0), since downstream code
  // relies on a populated seqhash field.
  auto compute_sequence_hashes(Zobrist const & zobrist,
                               struct Seq_stats const & seq_stats,
                               std::vector<struct seqinfo_s> & seqindex_v,
                               struct Parameters const & parameters) -> void {
    Progress progress_hash("Indexing sequences:", seq_stats.n_sequences, parameters);
    for (auto & a_sequence: seqindex_v) {
        a_sequence.seqhash = zobrist.hash(sequence_of(a_sequence));
        progress_hash.increment();
      }
    progress_hash.done();
  }


  // Pass 2b: detect duplicated sequences via the seqhashtable. Only
  // called when d > 0 (d = 0 is the dereplication mode and accepts
  // duplicates). Stops at the first duplicate; the caller invokes
  // abort_if_duplicated_sequences() afterwards.
  auto detect_duplicate_sequences(struct Seq_stats & seq_stats,
                                  std::vector<struct seqinfo_s> & seqindex_v,
                                  struct Parameters const & parameters) -> void {
    auto const seqhashsize = uint64_t{2} * seq_stats.n_sequences;
    std::vector<struct seqinfo_s *> seqhashtable(seqhashsize);

    Progress progress_dup("Checking duplicates:", seq_stats.n_sequences, parameters);
    for (auto & a_sequence: seqindex_v) {
        if (is_duplicate_sequence(seqhashtable, seqhashsize, a_sequence)) {
            seq_stats.has_duplicates = true;
            break;
          }
        progress_dup.increment();
      }
    // Skip done() on the duplicate-detection break: the caller will
    // abort_if_duplicated_sequences() and printing 100% would be misleading.
    if (not seq_stats.has_duplicates) { progress_dup.done(); }
  }


  auto build_index(struct Parameters const & parameters,
                   Zobrist const & zobrist,
                   std::vector<char> const & header_v,
                   std::vector<uint64_t> const & sequence_v,
                   std::vector<struct Entry> const & entries,
                   struct Seq_stats & seq_stats,
                   std::vector<struct seqinfo_s> & seqindex_v) -> void {
    seqindex_v.resize(seq_stats.n_sequences);

    index_headers(parameters, header_v, sequence_v, entries, seq_stats, seqindex_v);
    detect_duplicate_identifiers(seq_stats, seqindex_v, parameters);
    compute_sequence_hashes(zobrist, seq_stats, seqindex_v, parameters);
    if (parameters.opt_differences > 0) {
      detect_duplicate_sequences(seq_stats, seqindex_v, parameters);
    }

    abort_if_duplicated_sequences(seq_stats);

    abort_if_missing_abundance(seq_stats);
    sort_index_if_need_be(parameters, seqindex_v);
    print_user_report(parameters, seq_stats);
  }

} // end of anonymous namespace


// ----- class Data -----

Data::Data(struct Parameters const & parameters) {
  auto parse_result = parse_fasta(parameters, data_header_, data_sequence_);

  // Construct the Zobrist tables now that parse_fasta has determined
  // the longest header and sequence. The +2 budgets two insertions
  // for the variant enumeration in variants.cpp.
  auto const & stats = parse_result.stats;
  longest_ = stats.longest_sequence;
  auto const zobrist_len = std::max(4 * stats.longestheader, stats.longest_sequence + 2);
  zobrist_p_ = utils::make_unique<Zobrist>(zobrist_len);

  build_index(parameters, *zobrist_p_, data_header_, data_sequence_,
              parse_result.entries, parse_result.stats, seqindex_);
}


auto Data::info(uint64_t const seqno) const -> struct seqinfo_s const & {
  assert(not seqindex_.empty());  // db_read() / Data ctor must run first
  // bound-check is redundant with -D_GLIBCXX_DEBUG (operator[] is
  // already checked under libstdc++ debug mode), kept here so the
  // precondition is enforced in any assert-enabled build
  assert(seqno < seqindex_.size());
  return seqindex_[seqno];
}


auto Data::sequence_view(uint64_t const seqno) const -> Sequence {
  return sequence_of(info(seqno));
}


auto Data::sequence_hash(uint64_t const seqno) const -> uint64_t {
  return info(seqno).seqhash;
}


auto Data::header_view(uint64_t const seqno) const -> View<char> {
  return info(seqno).header_view;
}


auto Data::abundance(uint64_t const seqno) const -> uint64_t {
  return info(seqno).abundance;
}


// Only reached under -w, once per cluster. The quartet table was
// expected to be neutral for that reason and is not: decoding a whole
// packed byte at a time makes a "-d 0 -t 1 -z -w" run of 3.9 M V4 reads
// 10 % faster in user CPU (4.55 -> 4.08 s, twelve alternating runs each,
// ranges not overlapping), because at d = 0 every sequence is written
// and the decode is a sixth of the run. Under -d 1 the same work is a
// fraction of a percent, and unmeasurable.
Sequence_printer::Sequence_printer(unsigned int const longest_sequence)
  // rounded up to a whole 4-character group: print() decodes a packed byte
  // at a time, so the last group of the longest sequence can write up to
  // three characters past its length
  // the group count is multiplied out in the vector's own size_type, so the
  // product cannot wrap in unsigned int before being widened
  : decode_buffer_(std::size_t{nt_per_byte} * ceil_divide(longest_sequence, nt_per_byte), '\0')
{}


auto Sequence_printer::print(std::FILE * const stream, Sequence const & seq) const -> void {
  // decode to nucleotides (A, C, G and T), four at a time. The bytes
  // beyond the sequence's own are not read, and the byte view spans
  // whole 64-bit words, so every byte the first() below keeps exists.
  // The last byte read does contribute a whole group, so up to three
  // padding characters land past the sequence's length --
  // decode_buffer_ is sized for them (see the constructor) and the
  // print below trims them.
  auto const packed = seq.encoded.as_bytes().first(ceil_divide(seq.length, nt_per_byte));
  assert(decode_buffer_.size() >= nt_per_byte * packed.size());
  auto destination = decode_buffer_.begin();
  for (auto const packed_byte : packed) {
    // char may be signed; the table is indexed by the byte's value
    auto const byte_value = static_cast<unsigned char>(packed_byte);
    // the offset is widened before the multiplication, not after: casting
    // the product would let it be formed in unsigned int first
    auto const * const group = std::next(nt_quartets.cbegin(),
                                         static_cast<std::ptrdiff_t>(nt_per_byte) * byte_value);
    destination = std::copy_n(group, nt_per_byte, destination);
  }

  fprint(stream, make_view(decode_buffer_).first(seq.length));
  fprint(stream, '\n');
}


auto fprint_id(std::FILE * const stream, struct seqinfo_s const & seqinfo,
               bool const opt_usearch_abundance,
               int64_t const opt_append_abundance) -> void {
  auto const abundance_value = seqinfo.abundance;

  fprint(stream, seqinfo.header_view);

  // if abundance is missing and if user says that a missing abundance is ok, then...
  if ((opt_append_abundance != 0) and (seqinfo.abundance_start == seqinfo.abundance_end)) {
    if (opt_usearch_abundance) {
      fprint(stream, ";size=");
      fprint_integer(stream, abundance_value);
      fprint(stream, ';');
    }
    else {
      fprint(stream, '_');
      fprint_integer(stream, abundance_value);
    }
  }
}


auto fprint_id_noabundance(std::FILE * const stream, struct seqinfo_s const & seqinfo,
                           bool const opt_usearch_abundance) -> void {
  auto const header = seqinfo.header_view;
  auto const abundance_start = static_cast<std::size_t>(seqinfo.abundance_start);
  auto const abundance_end = static_cast<std::size_t>(seqinfo.abundance_end);

  if (seqinfo.abundance_start < seqinfo.abundance_end) {
      /* print start of header */
      fprint(stream, header.first(abundance_start));

      if (opt_usearch_abundance) {
          /* print semicolon if the abundance is not at either end */
          if ((abundance_start > 0) and (abundance_end < header.size())) {
            fprint(stream, ';');
          }

          /* print remaining part */
          fprint(stream, header.drop(abundance_end));
        }
    }
  else {
    fprint(stream, header);
  }
}


auto fprint_id_with_new_abundance(std::FILE * const stream,
                                  struct seqinfo_s const & seqinfo,
                                  uint64_t const new_abundance,
                                  bool const opt_usearch_abundance) -> void {
  auto const header = seqinfo.header_view;
  auto const abundance_start = static_cast<std::size_t>(seqinfo.abundance_start);

  /* print the part of the header before the old annotation */
  fprint(stream, header.first(abundance_start));

  if (opt_usearch_abundance) {
    if (seqinfo.abundance_start > 0) {
      fprint(stream, ';');
    }
    fprint(stream, "size=");
    fprint_integer(stream, new_abundance);
    fprint(stream, ';');
    /* print what followed the old annotation */
    fprint(stream, header.drop(static_cast<std::size_t>(seqinfo.abundance_end)));
  }
  else {
    fprint(stream, '_');
    fprint_integer(stream, new_abundance);
  }
}

