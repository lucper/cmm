CXX      := g++
MPICXX   := mpicxx
CC       := gcc
CXXFLAGS := -std=c++17 -Wall -Wextra -fno-omit-frame-pointer -O3 -march=native
CFLAGS   := -O3 -march=native
LDFLAGS  := -fopenmp
DEPFLAGS := -MMD -MP
INCLUDES := -Isrc -Iexternal
# The SKIP_MPICXX macros leave out the C++ bindings of MPI (removed in MPI 3.0), which we do not use.
MPIFLAGS := -DCMM_MPI -DOMPI_SKIP_MPICXX -DMPICH_SKIP_MPICXX

ifdef DEBUG
  CXXFLAGS += -g
else
  CXXFLAGS += -DNDEBUG
endif

# The objects are built in build/, from the sources of src/ and external/.
CORE_OBJS := build/exact_algorithm.o build/motif_pair_searcher.o build/occurrence_matrix.o \
             build/csr.o build/progress_bar.o build/rank_table.o build/esa.o build/data_import.o \
             build/graph.o build/libsais64.o build/libsais.o
OBJS      := build/main.o build/options_parsing.o $(CORE_OBJS)

all: cmm

cmm: $(OBJS)
	$(CXX) $(LDFLAGS) -o $@ $^

cmm_mpi: build/main_mpi.o build/options_parsing.o build/exact_algorithm_mpi.o $(CORE_OBJS)
	$(MPICXX) $(LDFLAGS) -o $@ $^

build/main_mpi.o: src/main.cpp | build
	$(MPICXX) $(CXXFLAGS) $(INCLUDES) $(DEPFLAGS) $(MPIFLAGS) -fopenmp -c -o $@ $<

# The MPI version of the search, in the MPI builds only.
build/exact_algorithm_mpi.o: src/exact_algorithm_mpi.cpp | build
	$(MPICXX) $(CXXFLAGS) $(INCLUDES) $(DEPFLAGS) $(MPIFLAGS) -fopenmp -c -o $@ $<

build/%.o: src/%.cpp | build
	$(CXX) $(CXXFLAGS) $(INCLUDES) $(DEPFLAGS) -fopenmp -c -o $@ $<

build/%.o: external/%.c | build
	$(CC) $(CFLAGS) $(DEPFLAGS) -c -o $@ $<

build:
	mkdir -p $@

# The search as static libraries, for programs outside this repository (the experiments): libcmm.a, the
# core objects, and libcmm_mpi.a, the MPI version of the search (built with mpicxx), linked before
# libcmm.a (-lcmm_mpi -lcmm). Compiled as cmm and cmm_mpi are, with -march=native for this CPU.
.PHONY: lib lib_mpi
lib: build/libcmm.a
lib_mpi: build/libcmm_mpi.a

build/libcmm.a: $(CORE_OBJS)
	rm -f $@
	$(AR) rcs $@ $^

build/libcmm_mpi.a: build/exact_algorithm_mpi.o
	rm -f $@
	$(AR) rcs $@ $^

# Installs a library and the headers its users include into PREFIX (required): the libraries in
# PREFIX/lib, the headers in PREFIX/include. The headers are those of exact_algorithm.hpp,
# data_import.hpp and graph.hpp (and exact_algorithm_mpi.hpp for the MPI version), and those they
# include: a change to one of them changes what the programs outside this repository compile against.
HEADERS     := src/exact_algorithm.hpp src/data_import.hpp src/graph.hpp src/csr.hpp src/motif_pair.hpp
MPI_HEADERS := src/exact_algorithm_mpi.hpp

.PHONY: install install_mpi check_prefix
install: check_prefix lib
	install -d $(PREFIX)/lib $(PREFIX)/include
	install -m 644 build/libcmm.a $(PREFIX)/lib
	install -m 644 $(HEADERS) $(PREFIX)/include

install_mpi: install lib_mpi
	install -m 644 build/libcmm_mpi.a $(PREFIX)/lib
	install -m 644 $(MPI_HEADERS) $(PREFIX)/include

check_prefix:
	@test -n "$(PREFIX)" || { echo "Give the folder to install into: make install PREFIX=<folder>" >&2; exit 1; }

# The headers each object depends on, written by the compiler (-MMD) when it is built.
-include $(OBJS:.o=.d) build/main_mpi.d build/exact_algorithm_mpi.d

# Runs the tests of cmm and of the search (see test/).
.PHONY: test
test:
	$(MAKE) -C test

# Runs the tests of the MPI version (with mpicxx and mpirun; see test/).
.PHONY: test_mpi
test_mpi:
	$(MAKE) -C test check_mpi

clean:
	rm -rf build cmm cmm_mpi
