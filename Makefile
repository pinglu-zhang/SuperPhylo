CXX ?= g++
PORTABLE ?= 0
ifeq ($(PORTABLE),1)
ARCH_FLAGS ?= -march=x86-64-v3
else
ARCH_FLAGS ?=
endif
CXXFLAGS ?= -O3 -std=c++17 -fopenmp $(ARCH_FLAGS) -Wall -Wextra

PREFIX ?= /usr/local
BINDIR ?= $(PREFIX)/bin
INSTALL ?= install

BIN_DIR := bin
TARGETS := $(BIN_DIR)/supermre $(BIN_DIR)/superphylo-diag

.PHONY: all install clean help

all: $(TARGETS)

$(BIN_DIR):
	mkdir -p $(BIN_DIR)

$(BIN_DIR)/supermre: cpp/supermre.cpp cpp/checked_io.h | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BIN_DIR)/superphylo-diag: cpp/superphylo_diag.cpp cpp/checked_io.h | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@

install: $(TARGETS)
	$(INSTALL) -d "$(DESTDIR)$(BINDIR)"
	$(INSTALL) -m 0755 $(BIN_DIR)/supermre "$(DESTDIR)$(BINDIR)/supermre"
	$(INSTALL) -m 0755 $(BIN_DIR)/superphylo-diag "$(DESTDIR)$(BINDIR)/superphylo-diag"

clean:
	rm -rf $(BIN_DIR) build

help:
	@echo "SuperPhylo native C++17 build targets:"
	@echo "  all       Build bin/supermre and bin/superphylo-diag"
	@echo "  install   Install binaries to \$$(DESTDIR)\$$(BINDIR) (PREFIX=$(PREFIX))"
	@echo "  clean     Remove bin/ and build/"
	@echo ""
	@echo "Variables:"
	@echo "  PORTABLE=1        Enable -march=x86-64-v3 portable x86_64 build"
	@echo "  PREFIX=/usr/local Installation prefix"
	@echo "  DESTDIR=          Optional packaging staging root"
