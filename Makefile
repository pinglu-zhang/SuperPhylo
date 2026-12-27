CXX ?= g++
PORTABLE ?= 0
OPENMP ?= auto

UNAME_S := $(shell uname -s 2>/dev/null || echo Unknown)
UNAME_M := $(shell uname -m 2>/dev/null || echo Unknown)
IS_WINDOWS := $(if $(or $(filter Windows_NT,$(OS)),$(findstring MINGW,$(UNAME_S)),$(findstring MSYS,$(UNAME_S)),$(findstring CYGWIN,$(UNAME_S))),1,)
EXEEXT := $(if $(IS_WINDOWS),.exe,)

ifeq ($(PORTABLE),1)
  ifneq ($(filter x86_64 amd64 AMD64,$(UNAME_M)),)
    ARCH_FLAGS ?= -march=x86-64-v3
  else
    ARCH_FLAGS ?=
  endif
else
  ARCH_FLAGS ?=
endif

ifeq ($(OPENMP),0)
  OMP_FLAGS ?= -Wno-unknown-pragmas
  OMP_LDFLAGS ?=
else ifeq ($(OPENMP),1)
  OMP_FLAGS ?= -fopenmp
  OMP_LDFLAGS ?=
else ifeq ($(UNAME_S),Darwin)
  ifeq ($(shell echo 'int main(){return 0;}' | $(CXX) -x c++ -fopenmp - -o /dev/null 2>/dev/null && echo ok),ok)
    OMP_FLAGS ?= -fopenmp
    OMP_LDFLAGS ?=
  else ifneq ($(wildcard /opt/homebrew/opt/libomp/include/omp.h),)
    OMP_FLAGS ?= -Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include
    OMP_LDFLAGS ?= -L/opt/homebrew/opt/libomp/lib -lomp
  else ifneq ($(wildcard /usr/local/opt/libomp/include/omp.h),)
    OMP_FLAGS ?= -Xpreprocessor -fopenmp -I/usr/local/opt/libomp/include
    OMP_LDFLAGS ?= -L/usr/local/opt/libomp/lib -lomp
  else
    OMP_FLAGS ?= -Wno-unknown-pragmas
    OMP_LDFLAGS ?=
  endif
else
  OMP_FLAGS ?= -fopenmp
  OMP_LDFLAGS ?=
endif

ifdef IS_WINDOWS
  WIN_STATIC_LDFLAGS ?= -static-libgcc -static-libstdc++ -Wl,-Bstatic -lgomp -lpthread -Wl,-Bdynamic
else
  WIN_STATIC_LDFLAGS ?=
endif

CXXFLAGS ?= -O3 -std=c++17 $(OMP_FLAGS) $(ARCH_FLAGS) -Wall -Wextra
LDFLAGS ?= $(OMP_LDFLAGS) $(WIN_STATIC_LDFLAGS)

PREFIX ?= /usr/local
BINDIR ?= $(PREFIX)/bin
INSTALL ?= install

BIN_DIR := bin
TARGETS := $(BIN_DIR)/supermre$(EXEEXT) $(BIN_DIR)/superphylo-diag$(EXEEXT)

.PHONY: all install clean help

all: $(TARGETS)

$(BIN_DIR):
	mkdir -p $(BIN_DIR)

$(BIN_DIR)/supermre$(EXEEXT): cpp/supermre.cpp cpp/checked_io.h | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

$(BIN_DIR)/superphylo-diag$(EXEEXT): cpp/superphylo_diag.cpp cpp/checked_io.h | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDFLAGS)

install: $(TARGETS)
	$(INSTALL) -d "$(DESTDIR)$(BINDIR)"
	$(INSTALL) -m 0755 $(BIN_DIR)/supermre$(EXEEXT) "$(DESTDIR)$(BINDIR)/supermre$(EXEEXT)"
	$(INSTALL) -m 0755 $(BIN_DIR)/superphylo-diag$(EXEEXT) "$(DESTDIR)$(BINDIR)/superphylo-diag$(EXEEXT)"

clean:
	rm -rf $(BIN_DIR) build

help:
	@echo "SuperPhylo native C++17 build targets:"
	@echo "  all       Build bin/supermre and bin/superphylo-diag"
	@echo "  install   Install binaries to \$$(DESTDIR)\$$(BINDIR) (PREFIX=$(PREFIX))"
	@echo "  clean     Remove bin/ and build/"
	@echo ""
	@echo "Variables:"
	@echo "  PORTABLE=1        Enable -march=x86-64-v3 on x86_64 hosts (no-op on ARM64)"
	@echo "  OPENMP=auto|1|0   Control OpenMP support (auto detects macOS Clang / libomp)"
	@echo "  PREFIX=/usr/local Installation prefix"
	@echo "  DESTDIR=          Optional packaging staging root"
