CC      ?= gcc
CFLAGS  ?= -O3 -march=native -fopenmp
LDFLAGS ?=
pf: src/pf.c src/main.c src/pf.h
	$(CC) $(CFLAGS) -o pf src/pf.c src/main.c $(LDFLAGS) -lm
clean:
	rm -f pf
.PHONY: clean
