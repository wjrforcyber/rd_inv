# rd_inv — standalone inverter redistribution (no dependencies beyond libc)

CC      ?= cc
CFLAGS  ?= -O2 -std=c99 -Wall
BIN      = rd_inv

SRC = src/main.c src/aig.c src/aiger.c src/cut.c src/rdinv.c src/check.c
OBJ = $(SRC:.c=.o)

all: $(BIN)

$(BIN): $(OBJ)
	$(CC) $(CFLAGS) -o $@ $(OBJ)

%.o: %.c src/rdinv.h
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -f $(OBJ) $(BIN)

.PHONY: all clean
