# --- compiler & flags ---
CC       := gcc
CSTD     := -std=c11
CWARN    := -Wall -Wextra
OPT      := -O3

PKG_CONFIG ?= pkg-config
# Try pkg-config first
TINYSPLINE_CFLAGS := $(shell $(PKG_CONFIG) --cflags tinyspline 2>/dev/null)
TINYSPLINE_LIBS   := $(shell $(PKG_CONFIG) --libs tinyspline 2>/dev/null)

# Fallbacks if pkg-config not found or .pc missing
ifeq ($(strip $(TINYSPLINE_CFLAGS)),)
  TINYSPLINE_CFLAGS := -I/usr/local/include
endif
ifeq ($(strip $(TINYSPLINE_LIBS)),)
  TINYSPLINE_LIBS   := -L/usr/local/lib -Wl,-rpath,/usr/local/lib -ltinyspline
endif

CPPFLAGS := -Iinclude $(TINYSPLINE_CFLAGS)
CFLAGS   := $(CSTD) $(CWARN) $(OPT)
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

.PHONY: all clean

all: $(BIN)

$(BIN): $(OBJ)
	$(CC) $(OBJ) -o $@ $(LDLIBS)

src/%.o: src/%.c
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

clean:
	rm -f $(OBJ) $(BIN) nurbs_hga_results.dat nurbs_hga_results.png
