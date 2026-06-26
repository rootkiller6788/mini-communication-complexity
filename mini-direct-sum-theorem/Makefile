# Makefile for mini-direct-sum-theorem
# Direct Sum Theorems in Communication Complexity

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g
INCLUDES = -Iinclude
LDFLAGS  = -lm

SRCDIR   = src
TESTDIR  = tests
EXAMPLEDIR = examples
BUILDDIR = build

SRCS = $(SRCDIR)/direct_sum.c \
       $(SRCDIR)/direct_product.c \
       $(SRCDIR)/info_complexity.c \
       $(SRCDIR)/direct_sum_amortization.c \
       $(SRCDIR)/direct_sum_applications.c

TESTS = $(TESTDIR)/test_direct_sum

EXAMPLES = $(EXAMPLEDIR)/example_direct_sum \
           $(EXAMPLEDIR)/example_eq_n \
           $(EXAMPLEDIR)/example_disj_n \
           $(EXAMPLEDIR)/example_amortization

OBJS = $(patsubst $(SRCDIR)/%.c,$(BUILDDIR)/%.o,$(SRCS))

.PHONY: all clean test examples

all: test examples

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(TESTDIR)/test_direct_sum: $(TESTDIR)/test_direct_sum.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_direct_sum: $(EXAMPLEDIR)/example_direct_sum.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_eq_n: $(EXAMPLEDIR)/example_eq_n.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_disj_n: $(EXAMPLEDIR)/example_disj_n.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLEDIR)/example_amortization: $(EXAMPLEDIR)/example_amortization.c $(OBJS)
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
