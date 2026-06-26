CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -g
INCLUDES = -Iinclude
LDFLAGS = -lm
SRCS = src/rank_bounds.c src/matrix_factorization.c src/approx_rank.c \
       src/log_rank_conjecture.c src/protocol_partition.c \
       src/fooling_set.c src/discrepancy_bound.c
OBJS = $(SRCS:.c=.o)
TESTS = tests/test_rank_bounds tests/test_protocol_partition tests/test_fooling_set
EXAMPLES = examples/example_rank_method examples/example_fooling_set

.PHONY: all clean test examples

all: test examples

%.o: %.c
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

tests/test_rank_bounds: tests/test_rank_bounds.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

tests/test_protocol_partition: tests/test_protocol_partition.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

tests/test_fooling_set: tests/test_fooling_set.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

examples/example_rank_method: examples/example_rank_method.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

examples/example_fooling_set: examples/example_fooling_set.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

test: $(TESTS)
	@for t in $(TESTS); do echo "--- $$t ---"; ./$$t || exit 1; done
	@echo "=== All Tests Passed ==="

examples: $(EXAMPLES)
	@for e in $(EXAMPLES); do echo "--- $$e ---"; ./$$e; done

clean:
	rm -f $(OBJS) $(TESTS) $(EXAMPLES)
