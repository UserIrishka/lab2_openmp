CC = gcc
CFLAGS = -O2 -Wall -fopenmp
LDFLAGS = -fopenmp

all: hull

hull: hull.c timer.h
	$(CC) $(CFLAGS) hull.c -o hull $(LDFLAGS)

clean:
	rm -f hull

.PHONY: all clean
