CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -fopenmp -Wall -Wextra

BIN_DIR := bin
TARGETS := $(BIN_DIR)/supermre $(BIN_DIR)/superphylo-diag

.PHONY: all clean

all: $(TARGETS)

$(BIN_DIR):
	mkdir -p $(BIN_DIR)

$(BIN_DIR)/supermre: cpp/supermre.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BIN_DIR)/superphylo-diag: cpp/superphylo_diag.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@

clean:
	rm -rf $(BIN_DIR) build
