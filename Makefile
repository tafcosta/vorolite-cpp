# VoroLite++ radiative transfer
# Override paths if your HDF5 / chealpix live elsewhere, e.g.
#   make HDF5_INC=/opt/hdf5/include HDF5_LIB=/opt/hdf5/lib
CXX      ?= g++
CXXFLAGS ?= -std=c++20 -O2 -Wall -Wextra

HDF5_INC ?= /usr/include/hdf5/serial
HDF5_LIB ?= /usr/lib/x86_64-linux-gnu/hdf5/serial
HEALPIX_INC ?=
HEALPIX_LIB ?=

CPPFLAGS += -I$(HDF5_INC) $(if $(HEALPIX_INC),-I$(HEALPIX_INC))
LDFLAGS  += -L$(HDF5_LIB) $(if $(HEALPIX_LIB),-L$(HEALPIX_LIB))
LDLIBS   += -lhdf5_cpp -lhdf5 -lchealpix

SRCS = VoroLite.cpp Mesh.cpp Rays.cpp Photochemistry.cpp Source.cpp SourceVariable.cpp
OBJS = $(SRCS:.cpp=.o)
TARGET = vorolite

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS) $(LDLIBS)

%.o: %.cpp *.h
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -c $< -o $@

clean:
	rm -f $(OBJS) $(TARGET)

.PHONY: all clean
