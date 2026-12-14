CXX ?= g++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -pedantic -MMD -MP
SRC := $(wildcard src/*.cpp)
DEP := $(SRC:.cpp=.d)

.PHONY: all run plot clean

all: build/detector_sim

build/detector_sim: $(SRC)
	@mkdir -p build
	$(CXX) $(CXXFLAGS) $(SRC) -o $@

-include $(DEP)

run: build/detector_sim
	./build/detector_sim --events 100000 --out data

plot:
	gnuplot scripts/plot_all.gp

clean:
	rm -rf build
