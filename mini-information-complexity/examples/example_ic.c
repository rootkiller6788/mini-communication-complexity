#include "info_complexity.h"
#include "info_direct_sum.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Example 2: Information Complexity of Canonical Functions ===\n");

    /* Canonical IC values */
    size_t n_vals[] = {4, 16, 64, 256, 1024};
    printf("\n%-12s %8s %8s %8s %8s\n", "n", "EQ", "DISJ", "IP", "GT");
    printf("----------------------------------------------\n");
    for (int i = 0; i < 5; i++) {
        size_t n = n_vals[i];
        printf("%-12zu %8.2f %8.2f %8.2f %8.2f\n",
               n, ic_eq(n), ic_disj(n), ic_ip2(n), ic_gt(n));
    }

    /* Braverman compression bounds */
    printf("\nBraverman compression bounds:\n");
    for (double ic = 1.0; ic <= 100.0; ic *= 10.0) {
        size_t cc = braverman_compression_bound(ic);
        printf("  IC=%.1f -> compressed CC <= %zu bits\n", ic, cc);
    }

    /* Direct sum example */
    printf("\nDirect sum for k copies:\n");
    for (size_t k = 1; k <= 8; k *= 2) {
        double ds = ic_direct_sum_exact(2.5, k);
        double lb = ic_xor_lemma_lower_bound(2.5, k);
        printf("  k=%zu: exact IC=%.1f, XOR lower bound=%.1f\n", k, ds, lb);
    }

    printf("\n=== Done ===\n");
    return 0;
}