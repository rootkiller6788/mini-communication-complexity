# Makefile for mini-quantum-communication-comp
# Quantum Communication Complexity Module

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g -D_USE_MATH_DEFINES
INCLUDES = -Iinclude
LDFLAGS  = -lm

SRCDIR   = src
TESTDIR  = tests
EXAMPLEDIR = examples
BUILDDIR = build

SRCS = $(SRCDIR)/qcc_core.c \
       $(SRCDIR)/qcc_protocols.c \
       $(SRCDIR)/qcc_fingerprinting.c \
       $(SRCDIR)/qcc_lower_bounds.c

TESTS = $(TESTDIR)/test_core \
        $(TESTDIR)/test_protocols \
        $(TESTDIR)/test_fingerprinting

EXAMPLES = $(EXAMPLEDIR)/example_superdense \
           $(EXAMPLEDIR)/example_quantum_eq \
           $(EXAMPLEDIR)/example_quantum_disj

OBJS = $(patsubst $(SRCDIR)/%.c,$(BUILDDIR)/%.o,$(SRCS))

.PHONY: all clean test examples

all: test examples

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(TESTDIR)/test_core: $(TESTDIR)/test_core.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(TESTDIR)/test_protocols: $(TESTDIR)/test_protocols.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(TESTDIR)/test_fingerprinting: $(TESTDIR)/test_fingerprinting.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_superdense: $(EXAMPLEDIR)/example_superdense.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_quantum_eq: $(EXAMPLEDIR)/example_quantum_eq.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_quantum_disj: $(EXAMPLEDIR)/example_quantum_disj.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

test: $(TESTS)
	@echo "=== Running Tests ==="
	@for t in $(TESTS); do \
		echo "--- $$t ---"; \
		./$$t || exit 1; \
	done
	@echo "=== All Tests Passed ==="

examples: $(EXAMPLES)
	@echo "=== Running Examples ==="
	@for e in $(EXAMPLES); do \
		echo "--- $$e ---"; \
		./$$e || exit 1; \
	done

clean:
	rm -rf $(BUILDDIR)
	rm -f $(TESTS) $(EXAMPLES)
