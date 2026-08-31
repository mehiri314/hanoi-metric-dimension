CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17
OPENMP ?= -fopenmp

all: hanoi_metric

hanoi_metric: hanoi_metric.cpp src/part00.inc src/part01.inc src/part02.inc src/part03.inc
	$(CXX) $(CXXFLAGS) $(OPENMP) hanoi_metric.cpp -o hanoi_metric

serial:
	$(CXX) $(CXXFLAGS) hanoi_metric.cpp -o hanoi_metric

paper: hanoi_metric
	./hanoi_metric --paper-h63

clean:
	rm -f hanoi_metric

.PHONY: all serial paper clean
