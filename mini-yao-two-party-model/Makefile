# Makefile for mini-yao-two-party-model
# Yao's Two-Party Communication Complexity Model

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g
INCLUDES = -Iinclude
LDFLAGS  = -lm

SRCDIR   = src
TESTDIR  = tests
EXAMPLEDIR = examples
BUILDDIR = build

# Source files
SRCS = $(SRCDIR)/cc_protocol.c \
       $(SRCDIR)/cc_functions.c \
       $(SRCDIR)/cc_lower_bounds.c \
       $(SRCDIR)/cc_randomized.c \
       $(SRCDIR)/cc_nondeterministic.c

# Test files
TESTS = $(TESTDIR)/test_protocols \
        $(TESTDIR)/test_functions \
        $(TESTDIR)/test_lower_bounds \
        $(TESTDIR)/test_nondeterministic

# Example files
EXAMPLES = $(EXAMPLEDIR)/example_deterministic \
           $(EXAMPLEDIR)/example_randomized \
           $(EXAMPLEDIR)/example_lower_bound

# Object files
OBJS = $(patsubst $(SRCDIR)/%.c,$(BUILDDIR)/%.o,$(SRCS))

.PHONY: all clean test examples

all: test examples

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

# Test binaries
$(TESTDIR)/test_protocols: $(TESTDIR)/test_protocols.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(TESTDIR)/test_functions: $(TESTDIR)/test_functions.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(TESTDIR)/test_lower_bounds: $(TESTDIR)/test_lower_bounds.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(TESTDIR)/test_nondeterministic: $(TESTDIR)/test_nondeterministic.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

# Example binaries
$(EXAMPLEDIR)/example_deterministic: $(EXAMPLEDIR)/example_deterministic.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_randomized: $(EXAMPLEDIR)/example_randomized.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_lower_bound: $(EXAMPLEDIR)/example_lower_bound.c $(OBJS)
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
