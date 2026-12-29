CXX = g++
NVCC = nvcc
NVCCFLAGS = -O3 -arch=sm_80 -lineinfo
SRC = src/
ARCH := $(shell uname -m)
HAS_NVCC := $(shell command -v nvcc >/dev/null 2>&1 && echo 1 || echo 0)

ifeq ($(ARCH),aarch64)
MAIN_CXXFLAGS = -O3 -ffast-math -fopenmp -mcpu=a64fx -msve-vector-bits=512 -g -fno-omit-frame-pointer
FORCE_CXXFLAGS = -O3 -ffast-math -fopenmp -mcpu=a64fx -msve-vector-bits=512 --param=aarch64-autovec-preference=sve-only -mlow-precision-div -DUSE_NR_REFINE -g -fno-omit-frame-pointer
WA1_CXXFLAGS = -O3 -ffast-math -fopenmp -march=native -g -fno-omit-frame-pointer
else
MAIN_CXXFLAGS = -O3 -ffast-math -fopenmp -march=native -g -fno-omit-frame-pointer
FORCE_CXXFLAGS = -O3 -ffast-math -fopenmp -march=native -g -fno-omit-frame-pointer
WA1_CXXFLAGS = -O3 -ffast-math -fopenmp -march=native -g -fno-omit-frame-pointer
endif

.DEFAULT_GOAL := all
.PHONY: all clean run run-omp run-cuda

ifeq ($(HAS_NVCC),1)
all: md_omp md_wa1 md_cuda
else
all: md_omp md_wa1
endif

md_omp.o: $(SRC)md_omp.cpp
	$(CXX) $(MAIN_CXXFLAGS) -c $(SRC)md_omp.cpp -o md_omp.o

md_omp_force.o: $(SRC)md_omp_force.cpp
	$(CXX) $(FORCE_CXXFLAGS) -c $(SRC)md_omp_force.cpp -o md_omp_force.o

md_omp: md_omp.o md_omp_force.o
	$(CXX) $(MAIN_CXXFLAGS) md_omp.o md_omp_force.o -lm -o md_omp

md_wa1: $(SRC)MD.cpp
	$(CXX) $(WA1_CXXFLAGS) $(SRC)MD.cpp -lm -o md_wa1

md_cuda: $(SRC)md_cuda.cu
	$(NVCC) $(NVCCFLAGS) $(SRC)md_cuda.cu -o md_cuda

run-omp:
	sbatch scripts/run_omp.sh

run-cuda:
	sbatch scripts/run_cuda.sh

run: run-cuda

clean:
	rm -f *.o md_omp md_wa1 md_cuda md
