CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -fopenmp -Wall -Wextra

BIN_DIR := bin

.PHONY: all clean

all: $(BIN_DIR)/supermre

$(BIN_DIR):
	mkdir -p $(BIN_DIR)

$(BIN_DIR)/supermre: cpp/supermre.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@

clean:
	rm -rf $(BIN_DIR) build
