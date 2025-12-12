# --- compiler & flags ---
CC       := gcc
CSTD     := -std=c11
CWARN    := -Wall -Wextra
OPT      := -O3

CFLAGS_EXTRA := -D_POSIX_C_SOURCE=200809L

PKG_CONFIG ?= pkg-config

TINYSPLINE_CFLAGS := $(shell $(PKG_CONFIG) --cflags tinyspline 2>/dev/null)
TINYSPLINE_LIBS   := $(shell $(PKG_CONFIG) --libs   tinyspline 2>/dev/null)

ifeq ($(strip $(TINYSPLINE_CFLAGS)),)
  TINYSPLINE_CFLAGS := -I/usr/local/include
endif

ifeq ($(strip $(TINYSPLINE_LIBS)),)
  ifneq ("$(wildcard /usr/local/lib64/libtinyspline.so)","")
    TINYSPLINE_LIBS := -L/usr/local/lib64 -Wl,-rpath,/usr/local/lib64 -ltinyspline
  else
    TINYSPLINE_LIBS := -L/usr/local/lib   -Wl,-rpath,/usr/local/lib   -ltinyspline
  endif
endif

CPPFLAGS := -Iinclude $(TINYSPLINE_CFLAGS)
CFLAGS   := $(CSTD) $(CWARN) $(OPT) $(CFLAGS_EXTRA)
LDLIBS   := $(TINYSPLINE_LIBS) -lm

SRC := \
  src/main.c \
  src/utils.c \
  src/data.c \
  src/curves.c \
  src/nurbs.c \
  src/fitness.c \
  src/ga.c \
  src/io.c \
  src/config.c

OBJ := $(SRC:.c=.o)
BIN := hga_nurbs

.PHONY: all clean debug clean-results help

all: $(BIN)

$(BIN): $(OBJ)
	$(CC) $(OBJ) -o $@ $(LDLIBS)

src/%.o: src/%.c
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

debug: CFLAGS := $(CSTD) $(CWARN) -O0 -g $(CFLAGS_EXTRA)
debug: clean $(BIN)

clean:
	rm -f $(OBJ) $(BIN)

clean-results:
	rm -rf results **/generations || true

help:
	@echo "Targets:"
	@echo "  make            - build release binary ($(BIN))"
	@echo "  make debug      - build with -O0 -g"
	@echo "  make clean      - remove objects and binary"
	@echo "  make clean-results - remove generated result images/dat files"
