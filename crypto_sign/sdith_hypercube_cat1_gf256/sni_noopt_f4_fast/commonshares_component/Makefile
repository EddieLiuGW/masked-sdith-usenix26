CC ?= gcc
AR ?= ar

CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -fno-strict-aliasing
CPPFLAGS ?= -Iinclude

LIB := libcommonshares.a
# The direct GF(2^32) gadget only needs the backend (GF(256) mul + helpers) and
# the GF(2^32) gadget implementation.
LIB_SRCS := src/commonshares_backend_x86.c src/commonshares_masking_gf2p32.c

LIB_OBJS := $(LIB_SRCS:.c=.o)

EXE := cs_example
EXE_SRCS := examples/cs_example.c
EXE_OBJS := $(EXE_SRCS:.c=.o)

.PHONY: all clean run

all: $(LIB) $(EXE)

$(LIB): $(LIB_OBJS)
	$(AR) rcs $@ $^

$(EXE): $(EXE_OBJS) $(LIB)
	$(CC) $(CFLAGS) -o $@ $(EXE_OBJS) -L. -lcommonshares

src/%.o: src/%.c
	$(CC) $(CFLAGS) $(CPPFLAGS) -c $< -o $@

examples/%.o: examples/%.c
	$(CC) $(CFLAGS) $(CPPFLAGS) -c $< -o $@

run: $(EXE)
	./$(EXE) 1000

clean:
	rm -f $(LIB) $(LIB_OBJS) $(EXE) $(EXE_OBJS)
