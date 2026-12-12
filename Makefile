# Makefile — SWE-Exner 耦合求解器
CXX ?= g++
CXXFLAGS ?= -std=c++17 -O3 -march=native -Wall -Wextra -Wpedantic
ASAN_FLAGS := -std=c++17 -O1 -g -fsanitize=address -fno-omit-frame-pointer
SRC := src
BUILD := build

.PHONY: all clean test asan

all: $(BUILD)/swe1d $(BUILD)/swe2d

$(BUILD):
	mkdir -p $(BUILD)

$(BUILD)/swe1d: $(SRC)/main1d.cpp $(SRC)/solver1d.cpp $(SRC)/solver1d.hpp $(SRC)/weno.hpp $(SRC)/physics.hpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $(SRC)/main1d.cpp $(SRC)/solver1d.cpp -o $@

$(BUILD)/swe2d: $(SRC)/main2d.cpp $(SRC)/solver2d.cpp $(SRC)/solver2d.hpp $(SRC)/weno.hpp $(SRC)/physics.hpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $(SRC)/main2d.cpp $(SRC)/solver2d.cpp -o $@

asan: $(BUILD)/swe2d_asan $(BUILD)/swe1d_asan

$(BUILD)/swe1d_asan: $(SRC)/main1d.cpp $(SRC)/solver1d.cpp $(SRC)/solver1d.hpp $(SRC)/weno.hpp $(SRC)/physics.hpp | $(BUILD)
	$(CXX) $(ASAN_FLAGS) $(SRC)/main1d.cpp $(SRC)/solver1d.cpp -o $@

$(BUILD)/swe2d_asan: $(SRC)/main2d.cpp $(SRC)/solver2d.cpp $(SRC)/solver2d.hpp $(SRC)/weno.hpp $(SRC)/physics.hpp | $(BUILD)
	$(CXX) $(ASAN_FLAGS) $(SRC)/main2d.cpp $(SRC)/solver2d.cpp -o $@

test: all
	./$(BUILD)/swe1d all
	./$(BUILD)/swe2d all

clean:
	rm -rf $(BUILD)
