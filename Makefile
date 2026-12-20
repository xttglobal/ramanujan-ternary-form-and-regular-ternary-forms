# Copyright (c) 2026 XTT. Released under Apache 2.0 license as described in the file LICENSE.
CC = gcc
CFLAGS = -O3 -std=c11 -Wall -Wextra -Wpedantic

.PHONY: all primes periods bounds representations lifts clean
all: primes periods bounds representations lifts

primes:
	python3 -B prime.py
periods:
	python3 -B calibrate.py
bounds: libtheta.so libtraces.so
	python3 -B bounds.py
lifts: libtheta.so libtraces.so
	python3 -B lifts.py
representations: check
	./check

check: check.c
	$(CC) $(CFLAGS) $< -o $@ -lm
lib%.so: %.c
	$(CC) $(CFLAGS) -fPIC -shared $< -o $@ -lm

clean:
	$(RM) check libtheta.so libtraces.so
