# VoroLite++ radiative transfer
# Override paths if your HDF5 / chealpix live elsewhere, e.g.
#   make HDF5_INC=/opt/hdf5/include HDF5_LIB=/opt/hdf5/lib
CXX      ?= g++
CXXFLAGS ?= -std=c++20 -O2 -Wall -Wextra

HDF5_INC ?= /usr/include/hdf5/serial
HDF5_LIB ?= /usr/lib/x86_64-linux-gnu/hdf5/serial
HEALPIX_INC ?=
HEALPIX_LIB ?=
# Libraries for HEALPix. Some installations build chealpix with FITS support and also need cfitsio:
#   make HEALPIX_LIBS="-lchealpix -lcfitsio"
# (added automatically when a cfitsio module is loaded: cfitsio appears in LDFLAGS, CFITSIO_HOME or CFITSIO_DIR)
ifneq ($(findstring cfitsio,$(LDFLAGS)$(CFITSIO_HOME)$(CFITSIO_DIR)),)
  HEALPIX_LIBS ?= -lchealpix -lcfitsio
else
  HEALPIX_LIBS ?= -lchealpix
endif

# OpenMP multithreading (set OPENMP=0 to build single-threaded).
# On macOS, Apple clang needs Homebrew's libomp: brew install libomp
OPENMP ?= 1
ifeq ($(OPENMP),1)
  ifeq ($(shell uname -s),Darwin)
    LIBOMP ?= $(shell brew --prefix libomp 2>/dev/null)
    OMP_CFLAGS = -Xpreprocessor -fopenmp -I$(LIBOMP)/include
    OMP_LIBS   = -L$(LIBOMP)/lib -lomp
  else
    OMP_CFLAGS = -fopenmp
    OMP_LIBS   = -fopenmp
  endif
else
  OMP_CFLAGS = -Wno-unknown-pragmas
endif

CPPFLAGS += -I$(HDF5_INC) $(if $(HEALPIX_INC),-I$(HEALPIX_INC))
LDFLAGS  += -L$(HDF5_LIB) $(if $(HEALPIX_LIB),-L$(HEALPIX_LIB))
LDLIBS   += -lhdf5_cpp -lhdf5 $(HEALPIX_LIBS)

SRCS = VoroLite.cpp Mesh.cpp Rays.cpp Parameters.cpp Photochemistry.cpp Source.cpp SourceVariable.cpp Spectrum.cpp
OBJS = $(SRCS:.cpp=.o)
TARGET = vorolite

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS) $(LDLIBS) $(OMP_LIBS)

%.o: %.cpp *.h
	$(CXX) $(CXXFLAGS) $(OMP_CFLAGS) $(CPPFLAGS) -c $< -o $@

clean:
	rm -f $(OBJS) $(TARGET) tests/unit/test_linear2x2 meshcheck

.PHONY: all clean meshcheck

# Mesh-file checker:  ./meshcheck snapshot.hdf5 mesh_indices.dat [cx cy cz radius]
meshcheck: tools_meshcheck.cpp MeshFile.h common_includes.h
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -o $@ tools_meshcheck.cpp $(LDFLAGS) -lhdf5_cpp -lhdf5

# Unit test of the exact helium step
tests/unit/test_linear2x2: tests/unit/test_linear2x2.cpp Photochemistry.o Mesh.o
	$(CXX) $(CXXFLAGS) $(OMP_CFLAGS) $(CPPFLAGS) -I. -o $@ $^ $(LDFLAGS) $(LDLIBS) $(OMP_LIBS)

test: tests/unit/test_linear2x2
	./tests/unit/test_linear2x2

.PHONY: test
