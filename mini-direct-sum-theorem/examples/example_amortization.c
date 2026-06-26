/**
 * @file example_amortization.c
 * @brief Example: Amortization Strategies for Batch Processing
 *
 * Demonstrates different batch processing strategies for computing
 * n copies of a function f, comparing their communication costs:
 *   - Naive independent repetition
 *   - Sorted batch processing (for GT-like functions)
 *   - Divide-and-conquer
 *   - Hash-based verification (for EQ-like functions)
 *   - Cost sharing via prefix analysis
 */

#include "direct_sum.h"
#include "direct_sum_amortization.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

static bool func_eq(size_t x, size_t y, void *ctx) {
    (void)ctx;
    return x == y;
}

static bool func_gt(size_t x, size_t y, void *ctx) {
    (void)ctx;
    return x > y;
}

int main(void) {
    printf("=== Amortization Strategies Comparison ===\n\n");

    size_t n = 50;
    size_t bit_width = 12;
    size_t input_size = (size_t)1 << bit_width;

    /* Generate random inputs */
    size_t *xs = (size_t *)malloc(n * sizeof(size_t));
    size_t *ys = (size_t *)malloc(n * sizeof(size_t));
    bool *outputs = (bool *)malloc(n * sizeof(bool));

    ds_generate_random_inputs(n, input_size, xs, ys);

    printf("Testing with n=%zu copies, %zu-bit inputs\n", n, bit_width);
    printf("Function: Equality (x == y)\n\n");

    size_t cost;
    bool ok;

    /* Strategy 1: Naive independent */
    printf("--- Strategy 1: Naive Independent ---\n");
    ok = dsa_batch_sorted(xs, ys, n, func_eq, NULL, outputs, &cost);
    printf("  Cost: %zu bits\n", cost);

    /* Strategy 2: Hash-based verification */
    printf("--- Strategy 2: Hash-Based Verification ---\n");
    ok = dsa_batch_hash_verify(xs, ys, n, input_size, outputs, &cost);
    printf("  Cost: %zu bits\n", cost);

    /* Strategy 3: Divide and Conquer */
    printf("--- Strategy 3: Divide and Conquer ---\n");
    ok = dsa_batch_divide_conquer(xs, ys, n, func_eq, NULL, outputs, &cost);
    printf("  Cost: %zu bits\n", cost);

    /* Strategy 4: Cost Sharing */
    printf("--- Strategy 4: Cost Sharing ---\n");
    ok = dsa_batch_cost_sharing(xs, ys, n, bit_width, func_eq, NULL,
                                 outputs, &cost);
    printf("  Cost: %zu bits\n", cost);

    /* Amortization tracker */
    printf("\n--- Amortization Tracker (over multiple runs) ---\n");
    dsa_tracker_t tracker;
    dsa_tracker_init(&tracker);

    for (size_t run = 0; run < 10; run++) {
        ds_generate_random_inputs(n, input_size, xs, ys);
        dsa_batch_hash_verify(xs, ys, n, input_size, outputs, &cost);
        dsa_tracker_record(&tracker, n, cost);
    }

    printf("  Runs: %zu\n", tracker.total_runs);
    printf("  Total copies computed: %zu\n", tracker.total_copies);
    printf("  Total bits communicated: %zu\n", tracker.total_bits);
    printf("  Average per-copy cost: %.2f bits\n",
           dsa_tracker_average(&tracker));
    printf("  Min per-copy cost: %.2f bits\n", tracker.min_per_copy);
    printf("  Max per-copy cost: %.2f bits\n", tracker.max_per_copy);
    printf("  Estimated asymptotic cost: %.2f bits/copy\n",
           dsa_tracker_asymptotic(&tracker));

    /* Compare with theoretical bounds */
    size_t naive_cost = ds_trivial_upper_bound(bit_width + 1, n);
    printf("\n--- Comparison with Bounds ---\n");
    printf("  Naive upper bound: %zu bits\n", naive_cost);
    printf("  FKN lower bound:   %zu bits\n",
           ds_deterministic_lower_bound_fkn(bit_width + 1, n));
    printf("  Actual (tracker avg): %.0f bits\n",
           dsa_tracker_average(&tracker) * (double)n);

    /* Growth classification */
    printf("\n--- Growth Rate Classification ---\n");
    size_t D_samples[] = {ds_eq_n_deterministic(1, bit_width),
                           ds_eq_n_deterministic(2, bit_width),
                           ds_eq_n_deterministic(4, bit_width),
                           ds_eq_n_deterministic(8, bit_width),
                           ds_eq_n_deterministic(16, bit_width)};
    dsa_growth_class_t gc = dsa_classify_growth(D_samples, 5);

    const char *gc_names[] = {"LINEAR", "N_LOG_N", "N_SQRT_N",
                               "QUADRATIC", "CUBIC", "UNKNOWN"};
    printf("  Growth class: %s\n", gc_names[gc]);

    /* Cleanup */
    free(xs);
    free(ys);
    free(outputs);

    printf("\n=== Done ===\n");
    return 0;
}
