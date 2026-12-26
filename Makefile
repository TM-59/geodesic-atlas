CC      ?= cc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -Wpedantic -Werror
LDLIBS  += -lm
PYTHON  ?= python3

MODEL   := src/surface.c
HEADERS := src/surface.h

.PHONY: all test check clean
all: test_surface

test_surface: $(MODEL) tests/test_surface.c $(HEADERS) tests/check.h
	$(CC) $(CFLAGS) -o $@ $(MODEL) tests/test_surface.c $(LDLIBS)

# Unit tests of the models against theory.
test: test_surface
	./test_surface

# Build and tests.
check: all test

clean:
	rm -f test_surface theory_figs
