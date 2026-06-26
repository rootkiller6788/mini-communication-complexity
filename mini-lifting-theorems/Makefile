# Makefile for mini-lifting-theorems
# Lifting Theorems in Communication Complexity

CC       = gcc
CFLAGS   = -std=gnu11 -Wall -Wextra -O2 -g -Iinclude
LDFLAGS  = -lm

SRCDIR   = src
TESTDIR  = tests
EXAMPLEDIR = examples
BUILDDIR = build

SRCS = $(SRCDIR)/decision_tree.c \
       $(SRCDIR)/lifting_core.c \
       $(SRCDIR)/gadgets.c \
       $(SRCDIR)/communication_matrix.c \
       $(SRCDIR)/query_complexity.c

TESTS = $(TESTDIR)/test_decision_tree \
        $(TESTDIR)/test_lifting \
        $(TESTDIR)/test_matrix

EXAMPLES = $(EXAMPLEDIR)/example_lifting_parity \
           $(EXAMPLEDIR)/example_lifting_pointer \
           $(EXAMPLEDIR)/example_lifting_sink

OBJS = $(patsubst $(SRCDIR)/%.c,$(BUILDDIR)/%.o,$(SRCS))

.PHONY: all clean test examples

all: test examples

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(TESTDIR)/test_decision_tree: $(TESTDIR)/test_decision_tree.c $(OBJS)
	$(CC) $(CFLAGS) $< $(OBJS) $(LDFLAGS) -o $@

$(TESTDIR)/test_lifting: $(TESTDIR)/test_lifting.c $(OBJS)
	$(CC) $(CFLAGS) $< $(OBJS) $(LDFLAGS) -o $@

$(TESTDIR)/test_matrix: $(TESTDIR)/test_matrix.c $(OBJS)
	$(CC) $(CFLAGS) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_lifting_parity: $(EXAMPLEDIR)/example_lifting_parity.c $(OBJS)
	$(CC) $(CFLAGS) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_lifting_pointer: $(EXAMPLEDIR)/example_lifting_pointer.c $(OBJS)
	$(CC) $(CFLAGS) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_lifting_sink: $(EXAMPLEDIR)/example_lifting_sink.c $(OBJS)
	$(CC) $(CFLAGS) $< $(OBJS) $(LDFLAGS) -o $@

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
	rm -f tests/*.exe examples/*.exe
