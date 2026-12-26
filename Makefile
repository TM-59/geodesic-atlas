CC      ?= cc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -Wpedantic -Werror
LDLIBS  += -lm
PYTHON  ?= python3

MODEL   := src/surface.c
HEADERS := src/surface.h

.PHONY: all test check clean theory-figs
all: test_surface theory_figs

test_surface: $(MODEL) tests/test_surface.c $(HEADERS) tests/check.h
	$(CC) $(CFLAGS) -o $@ $(MODEL) tests/test_surface.c $(LDLIBS)

# Unit tests of the models against theory.
test: test_surface
	./test_surface

# Regenerates the figures of docs/theory and docs/theory/figures/values.md.
theory_figs: $(MODEL) src/svg.c tests/theory_figs.c $(HEADERS) src/svg.h
	$(CC) $(CFLAGS) -o $@ $(MODEL) src/svg.c tests/theory_figs.c $(LDLIBS)

theory-figs: theory_figs
	mkdir -p docs/theory/figures
	./theory_figs docs/theory/figures

# Build and tests.
check: all test

clean:
	rm -f test_surface theory_figs
