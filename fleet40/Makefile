CXX ?= g++
CADICAL_PREFIX ?= /usr
CADICAL_LIB ?= $(CADICAL_PREFIX)/lib/x86_64-linux-gnu/libcadical.a
L := ../third_party/lacam2/lacam2
DEPS := $(L)/src/graph.cpp $(L)/src/utils.cpp

.PHONY: all verify reference
all: flow route reseed_solver

verify:
	python3 -B replay.py

flow: src/flow.cpp
	$(CXX) -O3 -std=c++17 -I$(CADICAL_PREFIX)/include $< $(CADICAL_LIB) -o $@

route: src/route.cpp ../src/coverage_lacam2_phase4.cpp
	$(CXX) -O2 -std=c++17 -I.. -I$(L)/include $< $(DEPS) -o $@

reseed_solver: src/fleet.cpp ../src/coverage_lacam2_phase4.cpp
	$(CXX) -O2 -std=c++17 -I.. -I$(L)/include $< $(DEPS) -o $@

reference: flow
	python3 -B repeat_reference.py
