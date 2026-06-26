# Makefile for mini-information-complexity

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g
INCLUDES = -Iinclude
LDFLAGS  = -lm

SRCDIR   = src
TESTDIR  = tests
EXAMPLEDIR = examples
BUILDDIR = build

SRCS = $(SRCDIR)/info_complexity.c \
       $(SRCDIR)/info_distributions.c \
       $(SRCDIR)/info_compression.c \
       $(SRCDIR)/info_direct_sum.c \
       $(SRCDIR)/info_protocols.c

OBJS = $(patsubst $(SRCDIR)/%.c,$(BUILDDIR)/%.o,$(SRCS))

TESTS = $(TESTDIR)/test_entropy $(TESTDIR)/test_ic
EXAMPLES = $(EXAMPLEDIR)/example_entropy $(EXAMPLEDIR)/example_ic $(EXAMPLEDIR)/example_protocol

.PHONY: all clean test examples

all: test examples

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(TESTDIR)/test_entropy: $(TESTDIR)/test_entropy.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(TESTDIR)/test_ic: $(TESTDIR)/test_ic.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_entropy: $(EXAMPLEDIR)/example_entropy.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_ic: $(EXAMPLEDIR)/example_ic.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_protocol: $(EXAMPLEDIR)/example_protocol.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

test: $(TESTS)
	@echo "=== Running Tests ==="
	@for t in $(TESTS); do echo "--- $$t ---"; ./$$t || exit 1; done
	@echo "=== All Tests Passed ==="

examples: $(EXAMPLES)
	@echo "=== Running Examples ==="
	@for e in $(EXAMPLES); do echo "--- $$e ---"; ./$$e || exit 1; done

clean:
	rm -rf $(BUILDDIR)
	rm -f $(TESTS) $(EXAMPLES)
