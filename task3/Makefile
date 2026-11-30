CC = gcc
CFLAGS = -O2 -Wall -fopenmp
LDFLAGS = -fopenmp -lm

all: dirichlet

dirichlet: dirichlet.c timer.h
	$(CC) $(CFLAGS) dirichlet.c -o dirichlet $(LDFLAGS)

clean:
	rm -f dirichlet

.PHONY: all clean
