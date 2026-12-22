# SWARM
#
# Copyright (C) 2012-2026 Torbjorn Rognes and Frederic Mahe
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Affero General Public License as
# published by the Free Software Foundation, either version 3 of the
# License, or (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Affero General Public License for more details.
#
# You should have received a copy of the GNU Affero General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#
# Contact: Torbjorn Rognes <torognes@ifi.uio.no>,
# Department of Informatics, University of Oslo,
# PO Box 1080 Blindern, NO-0316 Oslo, Norway

# Makefile for SWARM

COMMON = -g -fno-exceptions -pthread
LINKOPT =
LIBS =
WARNINGS = -Wall -Wextra -Wpedantic
# Generate header-dependency files alongside each object so that
# editing a header forces a rebuild of the right translation units.
DEPFLAGS = -MMD -MP

# Extra warnings used in DEBUG builds. Split per compiler family
# because GCC and clang each understand a slightly different subset.
DEBUG_WARNINGS_COMMON = -Wcast-align -Wcast-qual -Wconversion \
	-Wdouble-promotion -Wfloat-equal -Wformat=2 -Wmissing-declarations \
	-Wnon-virtual-dtor -Wold-style-cast -Woverloaded-virtual \
	-Wredundant-decls -Wsign-conversion -Wundef -Wuninitialized -Wunused \
	-Wunused-macros -Wvla -Wzero-as-null-pointer-constant
DEBUG_WARNINGS_GCC = -Wlogical-op -Wunsafe-loop-optimizations -Wuseless-cast
DEBUG_WARNINGS_CLANG = -Wassign-enum -Wcomma -Wconditional-uninitialized \
	-Wdate-time -Wdeprecated -Wduplicate-enum -Wextra-semi \
	-Wextra-semi-stmt -Wheader-hygiene -Wimplicit-fallthrough \
	-Wloop-analysis -Wmissing-noreturn -Wmissing-prototypes \
	-Wmissing-variable-declarations -Wnull-dereference -Wover-aligned \
	-Wshadow-all -Wshift-sign-overflow -Wswitch-enum \
	-Wundefined-reinterpret-cast -Wunreachable-code-aggressive \
	-Wunused-member-function -Wunused-template
DEBUG_SANITIZER = -fsanitize=undefined,address -fno-omit-frame-pointer


# Compiler identity and version. Use the preprocessor to detect
# clang via the __clang__ macro: that works regardless of the binary
# name (g++, clang++, ccache wrappers, cross-compilers...).
IS_CLANG := $(shell $(CXX) -x c++ -E -dM - < /dev/null 2>/dev/null | grep -c '__clang__')

# GCC version as a single number: 4.8 -> 408, 11.5 -> 1105. Ask the
# preprocessor of the actual compiler being used, as '-dumpversion' may
# print only the major version, or add a suffix (mingw's '13-win32').
GCC_VERSION := $(shell echo '__GNUC__ __GNUC_MINOR__' | \
	$(CXX) -x c++ -E -P - 2>/dev/null | awk 'NF == 2 {print 100 * $$1 + $$2}')
GCC_VERSION := $(or $(GCC_VERSION),0)

# $(call since_gcc,VERSION,FLAGS): expands to FLAGS if GCC is at least
# VERSION. FLAGS cannot contain commas (make would split them).
since_gcc = $(if $(shell [ $(GCC_VERSION) -ge $(1) ] && echo yes),$(2))

# clang major version: 9, 23. GCC_VERSION is not usable with clang, which
# always claims to be GCC 4.2. Apple clang has its own numbering, close to
# but not the same as LLVM's: at worst, an option is not recognized and
# clang says so with a warning (-Wunknown-warning-option).
CLANG_VERSION := $(shell echo '__clang_major__' | \
	$(CXX) -x c++ -E -P - 2>/dev/null | awk '/^[0-9]+$$/ {print $$1}')
CLANG_VERSION := $(or $(CLANG_VERSION),0)

# $(call since_clang,VERSION,FLAGS): same as since_gcc, for clang.
since_clang = $(if $(shell [ $(CLANG_VERSION) -ge $(1) ] && echo yes),$(2))

# Pick the right extra-warning set for the detected compiler.
ifneq ($(IS_CLANG), 0)
	# Each clang version adds the options it introduced. The options
	# listed in DEBUG_WARNINGS_CLANG are all available in clang 9.
	DEBUG_WARNINGS_CLANG += $(call since_clang,10,-Wformat-type-confusion)
	DEBUG_WARNINGS_CLANG += $(call since_clang,11,-Wsuggest-override)
	DEBUG_WARNINGS_CLANG += $(call since_clang,13,-Wreserved-identifier)
	DEBUG_WARNINGS_CLANG += $(call since_clang,16,-Wcast-function-type)
	DEBUG_WARNINGS_CLANG += $(call since_clang,19,-Wformat-signedness)
	DEBUG_WARNINGS_CLANG += $(call since_clang,21,-Wshift-bool)
	DEBUG_WARNINGS_CLANG += $(call since_clang,23,-Wlifetime-safety-permissive)

	DEBUG_WARNINGS = $(DEBUG_WARNINGS_COMMON) $(DEBUG_WARNINGS_CLANG)
else
	DEBUG_WARNINGS = $(DEBUG_WARNINGS_COMMON) $(DEBUG_WARNINGS_GCC)

	# GCC 4 wrongly reports value-initialisation with '{}' as missing
	# initialisers (GCC bug 61489, fixed in GCC 5).
	WARNINGS += $(if $(call since_gcc,500,yes),,-Wno-missing-field-initializers)

	# Each GCC version adds the options it introduced. '-Wshadow' is
	# older, but GCC 4 also reports parameters named like a member function.
	DEBUG_WARNINGS_GCC += $(call since_gcc,409,-Wdate-time)
	DEBUG_WARNINGS_GCC += $(call since_gcc,500,-Wshadow -Wsuggest-override)
	DEBUG_WARNINGS_GCC += $(call since_gcc,600,-Wduplicated-cond -Wnull-dereference)
	DEBUG_WARNINGS_GCC += $(call since_gcc,700,-Wduplicated-branches -Wformat-overflow)
	DEBUG_WARNINGS_GCC += $(call since_gcc,800,-Wextra-semi)
	DEBUG_WARNINGS_GCC += $(call since_gcc,1000,-Wmismatched-tags)

	DEBUG_SANITIZER = -fsanitize=address -fno-omit-frame-pointer
	DEBUG_SANITIZER += $(call since_gcc,409,-fsanitize=undefined)
endif


# Default to RELEASE when no other build flavour was requested. Doing
# this here lets us write the RELEASE flags exactly once below.
ifeq ($(or $(RELEASE),$(PROFILE),$(DEBUG),$(COVERAGE)),)
	RELEASE := 1
endif

# Run "make RELEASE=1" to compile for release (also the default)
ifdef RELEASE
	COMMON += -O3 -DNDEBUG
	ifneq ($(IS_CLANG), 0)
		# With GNU ld, clang needs a plugin (LLVMgold.so) for LTO, which is
		# often packaged separately. If the link fails because the plugin
		# is missing, install it, or install lld (same version as clang)
		# and run "make LINKOPT=-fuse-ld=lld". Do not simply remove
		# '-flto=full': swarm would be up to six times slower (d > 1).
		COMMON += -flto=full
	else
		# '-flto=auto' parallelises the LTRANS link-time passes (one per
		# CPU) and silences the "using serial compilation of N LTRANS
		# jobs" warning. The parallel passes multiply peak memory by the
		# core count, which crashed compilation on a 1 GB ARM64 board with
		# GCC 10.2, so GCC <= 10 stays on the memory-safe serial '-flto'.
		# GCC 11 handles the parallel passes fine and gets '-flto=auto'.
		COMMON += $(if $(call since_gcc,1100,yes),-flto=auto,-flto)
	endif

# Run "make PROFILE=1" to compile for profiling
else ifdef PROFILE
	COMMON += -pg -O1

# Run "make DEBUG=1" to compile for debugging (GCC 4.8 or more recent).
# With recent versions of glibc, binaries built with GCC 5 to 7 crash at
# startup, unless run with ASAN_OPTIONS=use_sigaltstack=0
else ifdef DEBUG
	COMMON += -O0 -DDEBUG -ggdb3 -D_GLIBCXX_DEBUG $(DEBUG_SANITIZER) $(DEBUG_WARNINGS)

# Run "make COVERAGE=1" to compile for coverage tests
else ifdef COVERAGE
	COMMON += -DCOVERAGE -fprofile-arcs -ftest-coverage -O0
	LINKOPT += --coverage
	LIBS += -lgcov
endif


# Identify the target machine and OS by asking the compiler. This is
# robust to ccache wrappers, absolute paths, version-suffixed binaries
# (e.g. clang++-19), and clang's --target= cross-compilation.
TARGET_TRIPLE := $(shell $(CXX) -dumpmachine 2>/dev/null)
MACHINE := $(firstword $(subst -, ,$(TARGET_TRIPLE)))
ifeq ($(MACHINE),)
	MACHINE := $(shell uname -m)
endif
# normalise the GCC name "powerpc64le" to the short form used below
ifeq ($(MACHINE), powerpc64le)
	MACHINE := ppc64le
endif


# Machine specific
#
# ARCH_DIR points at the per-ISA folder under src/arch/ that supplies the
# vector intrinsics and any other arch-only translation units. Every .cpp
# in that folder gets compiled into the binary (see ARCH_OBJS below).
ifeq ($(MACHINE), x86_64)
	COMMON += -march=x86-64 -mtune=generic -std=c++11
	ARCH_DIR := arch/x86_64
else ifeq ($(MACHINE), aarch64)
	COMMON += -march=armv8-a+simd -mtune=generic \
	          -flax-vector-conversions -std=c++11
	ARCH_DIR := arch/aarch64
else ifeq ($(MACHINE), arm64)
	COMMON += -std=c++11
	ARCH_DIR := arch/aarch64
else ifeq ($(MACHINE), ppc64le)
	COMMON += -mcpu=power8 -maltivec -std=c++11
	ARCH_DIR := arch/ppc
else ifeq ($(MACHINE), riscv64)
	# RVV 1.0 + Zba/Zbb/Zbs (mandatory in RVA23). Run "make
	# SWARM_RISCV_BASELINE=1" for plain rv64gc instead: boards without
	# V, or valgrind (3.28 decodes neither RVV nor Zba/Zbb). Same code,
	# compiled to scalar instructions, much slower.
	ifdef SWARM_RISCV_BASELINE
		COMMON += -march=rv64gc -std=c++11
	else
		COMMON += -march=rv64gcv_zba_zbb_zbs -std=c++11
	endif
	ARCH_DIR := arch/riscv64
	# no hand-written qgram kernel: use the portable one (see below)
	SWARM_PORTABLE_FALLBACK := 1
endif

# Auto-collect every .cpp under the chosen ARCH_DIR. Per-flag overrides
# (e.g. -mssse3 / -msse4.1 / -mpopcnt for the x86_64 dispatch helpers)
# are attached as explicit target rules further down — those win over the
# generic %.o pattern rule.
ARCH_OBJS := $(patsubst %.cpp, %.o, $(wildcard $(ARCH_DIR)/*.cpp))


# Opt-in portable qgram fallback. Replaces the per-ISA qgram_compare.o
# with arch/portable/qgram_compare.o, a scalar __builtin_popcountll
# loop. Intended as a building block when porting swarm to an
# architecture that has no hand-written SIMD path yet — does NOT
# replace the search8/search16 intrinsics, which still need per-ISA
# implementations.
ifdef SWARM_PORTABLE_FALLBACK
	ARCH_OBJS := $(filter-out $(ARCH_DIR)/qgram_compare.o, $(ARCH_OBJS))
	ARCH_OBJS += arch/portable/qgram_compare.o
endif


# Machine OS specific
#
# OS_DIR points at the per-OS folder under src/os/ that supplies the
# implementations of host-OS-specific helpers (e.g. system_memory.cpp).
# The TARGET_TRIPLE substring (linux / mingw / darwin) selects the
# right folder; every .cpp in that folder is compiled into the binary
# (see OS_OBJS below). Mirrors the ARCH_DIR pattern used above.
ifneq (,$(findstring linux, $(TARGET_TRIPLE)))
	OS_DIR := os/linux
	BIN = swarm
else ifneq (,$(findstring mingw, $(TARGET_TRIPLE)))
	OS_DIR := os/windows
	LIBS += -lpsapi
	LINKOPT += -static
	BIN = swarm.exe
else ifneq (,$(findstring darwin, $(TARGET_TRIPLE)))
	OS_DIR := os/macos
	BIN = swarm
else ifneq (,$(findstring freebsd, $(TARGET_TRIPLE)))
	OS_DIR := os/freebsd
	BIN = swarm
else
	BIN = swarm
endif

OS_OBJS := $(patsubst %.cpp, %.o, $(wildcard $(OS_DIR)/*.cpp))


LINKFLAGS = $(COMMON) $(LINKOPT)

CXXFLAGS = $(COMMON) $(WARNINGS)

# Local link target ($(BIN) varies between "swarm" and "swarm.exe")
PROG := $(BIN)
# Final, installed location of the binary, relative to src/
INSTALLED := ../bin/$(BIN)

OBJS = algo.o algod1.o cli.o db.o dereplicate.o \
	search16.o search8.o \
	swarm.o \
	$(patsubst %.cpp, %.o, $(wildcard utils/*.cpp)) $(ARCH_OBJS) $(OS_OBJS)

DEPFILES = $(OBJS:.o=.d)

.PHONY: all clean

all : $(INSTALLED)

$(PROG) : $(OBJS)
	$(CXX) $(LINKFLAGS) -o $@ $(OBJS) $(LIBS)

# Order-only prerequisite on ../bin: don't relink just because the
# directory's mtime changed.
$(INSTALLED) : $(PROG) | ../bin
	cp -a $(PROG) $@

../bin :
	mkdir -p $@

clean :
	rm -f $(PROG) \
	*.o *.d ./utils/*.o ./utils/*.d \
	./arch/*/*.o ./arch/*/*.d \
	./os/*/*.o ./os/*/*.d \
	*~ gmon.out *.gcno *.gcda *.gcov \
	./utils/*.gcno ./utils/*.gcda ./utils/*.gcov \
	./arch/*/*.gcno ./arch/*/*.gcda ./arch/*/*.gcov \
	./os/*/*.gcno ./os/*/*.gcda ./os/*/*.gcov
	rm -rf ../bin/

%.o : %.cpp Makefile
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -c -o $@ $<

arch/x86_64/ssse3.o : arch/x86_64/ssse3.cpp Makefile
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -mssse3 -c -o $@ $<

arch/x86_64/sse41.o : arch/x86_64/sse41.cpp Makefile
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -msse4.1 -c -o $@ $<

arch/x86_64/popcnt.o : arch/x86_64/popcnt.cpp Makefile
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -mpopcnt -c -o $@ $<

# search_dispatch.cpp selects between the SSE2 baseline kernels and the
# SSSE3/SSE4.1 kernels at run time, but the optimized branches are guarded
# by #ifdef __SSE3__ / __SSE4_1__. Those macros are undefined under the
# generic -march=x86-64 baseline, so without these flags the whole runtime
# dispatch is preprocessed away and the binary always uses the SSE2 path.
# The flags only enable the macros (and the calls) in this dispatch TU; the
# fallback kernels live in other TUs and stay at the SSE2 baseline, so the
# binary still runs on any SSE2-only CPU.
arch/x86_64/search_dispatch.o : arch/x86_64/search_dispatch.cpp Makefile
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -mssse3 -msse4.1 -mpopcnt -c -o $@ $<

# GCC 14 crashes (internal compiler error) on the RVV mask intrinsics
# under LTO; this TU holds the native riscv64 kernels.
arch/riscv64/align_rvv.o : arch/riscv64/align_rvv.cpp Makefile
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -fno-lto -c -o $@ $<

# Pull in the auto-generated header-dependency files. The leading "-"
# silences the warning when a .d file does not yet exist.
-include $(DEPFILES)
