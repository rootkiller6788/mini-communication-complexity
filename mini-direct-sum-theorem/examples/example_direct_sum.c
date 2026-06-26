/**
 * @file example_direct_sum.c
 * @brief Example: Basic Direct Sum Analysis
 *
 * Demonstrates the direct sum framework: creating instances,
 * running protocols, analyzing gaps, and verifying results
 * for a simple XOR function.
 */

#include "direct_sum.h"
#include "direct_sum_amortization.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* Simple XOR base function */
static bool func_xor(size_t x, size_t y, void *ctx) {
    (void)ctx;
    return (x != y);
}

int main(void) {
    printf("=== Direct Sum Theorem: Basic Analysis ===\n\n");

    size_t n = 10;
    size_t input_size = 8;
    size_t D_f = 4;  /* Deterministic complexity of XOR on 3-bit inputs */

    /* 1. Create a direct sum instance */
    ds_instance_t *inst = ds_instance_create(n, input_size, func_xor, NULL);
    printf("Created direct sum instance: n=%zu, |X|=|Y|=%zu\n", n, input_size);

    /* 2. Compute theoretical bounds */
    printf("\n--- Theoretical Bounds ---\n");
    size_t ub = ds_trivial_upper_bound(D_f, n);
    size_t lb = ds_deterministic_lower_bound_fkn(D_f, n);
    printf("Trivial upper bound: D(f^%zu) <= %zu * %zu = %zu\n", n, n, D_f, ub);
    printf("FKN lower bound:    D(f^%zu) >= ceil(%zu*sqrt(%zu)/8) = %zu\n",
           n, n, D_f, lb);

    /* 3. Generate random inputs and run protocols */
    size_t *xs = (size_t *)malloc(n * sizeof(size_t));
    size_t *ys = (size_t *)malloc(n * sizeof(size_t));
    ds_generate_random_inputs(n, input_size, xs, ys);

    printf("\n--- Inputs ---\n");
    for (size_t i = 0; i < n; i++) {
        printf("  (%zu, %zu) -> %s\n", xs[i], ys[i],
               func_xor(xs[i], ys[i], NULL) ? "1" : "0");
    }

    /* 4. Run the naive protocol */
    ds_result_t *res = ds_result_create(n);
    ds_protocol_naive_independent(inst, D_f, res);
    printf("\nNaive protocol: %zu bits communicated\n", res->bits_communicated);

    /* 5. Verify results */
    bool correct = ds_verify_result(inst, xs, ys, res);
    printf("Verification: %s\n", correct ? "PASSED" : "FAILED");

    /* 6. Gap analysis */
    double gap = ds_gap_analysis(res->bits_communicated, D_f, n);
    double savings = ds_savings_ratio(res->bits_communicated, D_f, n);
    printf("\n--- Gap Analysis ---\n");
    printf("Gap:     %.2f (1.0 = strong direct sum)\n", gap);
    printf("Savings: %.2f (0.0 = no savings, positive = amortized)\n", savings);

    /* 7. Amortized per-copy cost */
    double am_per = ds_amortized_per_copy(res->bits_communicated, n);
    printf("Amortized per copy: %.2f bits\n", am_per);

    /* 8. Strong direct sum detection */
    double confidence = ds_detect_strong_direct_sum(func_xor, NULL,
                                                      input_size, 0.1, 4);
    printf("Strong direct sum confidence: %.2f/1.0\n", confidence);

    /* Cleanup */
    ds_result_destroy(res);
    ds_instance_destroy(inst);
    free(xs);
    free(ys);

    printf("\n=== Done ===\n");
    return 0;
}
