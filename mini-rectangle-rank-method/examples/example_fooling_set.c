/**
 * @file example_fooling_set.c
 * @brief Example: Fooling set method for communication lower bounds.
 */
#include "fooling_set.h"
#include "protocol_partition.h"
#include "rank_bounds.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Fooling Set Method -- Examples ===\n\n");

    printf("--- Fooling Sets for Canonical Functions ---\n");
    for (size_t n = 1; n <= 4; n++) {
        fooling_set_t *fs = fooling_set_eq(n);
        size_t bound = fooling_set_bound(fs);
        printf("EQ_%zu: |FS|=%zu, D >= %zu bits\n",
               n, fs->size, bound);
        fooling_set_destroy(fs);
    }

    printf("\n--- DISJ Fooling Set ---\n");
    for (size_t n = 1; n <= 3; n++) {
        fooling_set_t *fs = fooling_set_disj(n);
        size_t bound = fooling_set_bound(fs);
        printf("DISJ_%zu: |FS|=%zu, D >= %zu bits\n",
               n, fs->size, bound);
        fooling_set_destroy(fs);
    }

    printf("\n--- GT Fooling Set ---\n");
    for (size_t n = 1; n <= 4; n++) {
        fooling_set_t *fs = fooling_set_gt(n);
        size_t bound = fooling_set_bound(fs);
        printf("GT_%zu: |FS|=%zu, D >= %zu bits\n",
               n, fs->size, bound);
        fooling_set_destroy(fs);
    }

    printf("\n--- Fooling Set vs Log-Rank Comparison ---\n");
    for (size_t n = 1; n <= 3; n++) {
        size_t fs_size = (size_t)1 << n;
        size_t rank_val = (size_t)1 << n;
        fooling_rank_comparison_t cmp =
            fooling_rank_compare(fs_size, rank_val);
        printf("n=%zu: fooling_bound=%zu, log_rank_bound=%zu, ratio=%.2f\n",
               n, cmp.fooling_bound, cmp.log_rank_bound,
               cmp.fooling_vs_logrank);
    }

    printf("\n--- Greedy Fooling Set on Random Pattern ---\n");
    pm1_matrix_t *mat = pm1_matrix_create(4, 4);
    pm1_matrix_set(mat, 0, 0, 1);
    pm1_matrix_set(mat, 0, 2, 1);
    pm1_matrix_set(mat, 1, 1, 1);
    pm1_matrix_set(mat, 1, 3, 1);
    pm1_matrix_set(mat, 2, 0, 1);
    pm1_matrix_set(mat, 2, 2, 1);
    pm1_matrix_set(mat, 3, 1, 1);
    pm1_matrix_set(mat, 3, 3, 1);
    fooling_set_t *gfs = fooling_set_find_greedy(mat);
    bool is_valid = fooling_set_verify(gfs, mat);
    printf("Greedy 1-fooling set size: %zu, D >= %zu, valid=%s\n",
           gfs->size, fooling_set_bound(gfs),
           is_valid ? "yes" : "no");
    fooling_set_destroy(gfs);
    pm1_matrix_destroy(mat);

    printf("\n=== Key Insights ===\n");
    printf("1. Fooling set: D(f) >= log2(|FS|)\n");
    printf("2. For EQ_n: |FS| = 2^n, tight lower bound D >= n\n");
    printf("3. Fooling sets can be weaker than rank bounds\n");
    printf("4. k-fooling sets generalize to larger k for stronger bounds\n");
    return 0;
}
