/**
 * @file example_eq_n.c
 * @brief Example: Amortized Equality under Direct Sum
 *
 * Demonstrates how batch hashing dramatically reduces the
 * randomized communication cost for n copies of Equality.
 *
 * D(EQ) = bit_width + 1 (deterministic, single copy)
 * D(EQ^n) = Theta(n * bit_width) (deterministic, naive)
 * R(EQ^n) = O(n) (randomized, batch hash -- amortization!)
 */

#include "direct_sum.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

int main(void) {
    printf("=== EQ^n: Amortization via Batch Hashing ===\n\n");

    size_t bit_widths[] = {4, 8, 16, 32};
    size_t ns[] = {1, 10, 100, 1000};

    printf("%-12s %-12s %-20s %-20s %-20s\n",
           "Bit Width", "n", "D(EQ^n) naive", "D(EQ^n) optimal",
           "R(EQ^n) amortized");
    printf("%s\n",
           "------------------------------------------------------------"
           "--------------------------------------");

    for (int b = 0; b < 4; b++) {
        size_t bw = bit_widths[b];
        for (int i = 0; i < 4; i++) {
            size_t n = ns[i];

            size_t det_naive = n * (bw + 1);  /* Naive independent */
            size_t det_opt = ds_eq_n_deterministic(n, bw);
            size_t rand_amort = ds_eq_n_randomized(n, bw);

            printf("%-12zu %-12zu %-20zu %-20zu %-20zu\n",
                   bw, n, det_naive, det_opt, rand_amort);
        }
        printf("\n");
    }

    printf("--- Savings Analysis ---\n");
    printf("For 1000 copies of EQ_32:\n");
    printf("  Deterministic (naive):  %zu bits\n", 1000 * 33);
    printf("  Randomized (amortized): %zu bits\n",
           ds_eq_n_randomized(1000, 32));
    printf("  Savings: %.1f%%\n",
           100.0 * (1.0 - (double)ds_eq_n_randomized(1000, 32) / (1000.0 * 33.0)));

    /* Demonstrate with actual inputs */
    printf("\n--- Actual Protocol Run (n=5, bit_width=4) ---\n");
    size_t xs[] = {3, 7, 12, 7, 3};
    size_t ys[] = {3, 7, 13, 7, 5};

    ds_result_t *res = ds_result_create(5);
    ds_protocol_eq_n_amortized(5, xs, ys, res);

    printf("Inputs:\n");
    for (int i = 0; i < 5; i++) {
        printf("  x[%d]=%zu, y[%d]=%zu -> %s\n",
               i, xs[i], i, ys[i], res->outputs[i] ? "EQ" : "NEQ");
    }
    printf("Total communication: %zu bits\n", res->bits_communicated);
    printf("Verified: %s\n", res->verified ? "YES" : "NO");

    ds_result_destroy(res);

    printf("\n=== Done ===\n");
    return 0;
}
