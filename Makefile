CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -fopenmp -Wall -Wextra

BIN_DIR := bin

.PHONY: all clean

all: $(BIN_DIR)/mre_consensus

$(BIN_DIR):
	mkdir -p $(BIN_DIR)

$(BIN_DIR)/mre_consensus: cpp/mre_consensus.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@

clean:
	rm -rf $(BIN_DIR) build
