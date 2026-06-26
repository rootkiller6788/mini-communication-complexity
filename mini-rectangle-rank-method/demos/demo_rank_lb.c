/**
 * @file demo_rank_lb.c
 * @brief Demonstration: Interactive exploration of rank-based lower bounds.
 *
 * Build with: gcc -I../include demo_rank_lb.c ../src/*.c -lm -o demo_rank_lb
 */
#include "rank_bounds.h"
#include "sign_rank.h"
#include "log_rank_conjecture.h"
#include "matrix_factorization.h"
#include "protocol_partition.h"
#include "fooling_set.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static void demo_rank_comparison(void) {
    printf("=== Rank-Based Lower Bounds Comparison ===\n\n");
    printf("%-12s %-12s %-12s %-12s %-12s\n",
           "Function", "GF(2) Rank", "Log-Rank",
           "Fooling LB", "D(f) Known");
    printf("--------------------------------------------------------------\n");

    for (size_t n = 2; n <= 4; n++) {
        size_t N = (size_t)1 << n;
        /* EQ_n */
        size_t rank_eq_val = rank_eq(n);
        size_t log_r = (size_t)ceil(log2((double)rank_eq_val));
        printf("EQ_%-8zu %-12zu %-12zu %-12zu %-12zu\n",
               n, rank_eq_val, log_r, n, n + 1);

        /* IP_n */
        size_t rank_ip2_val = rank_ip2(n);
        log_r = (size_t)ceil(log2((double)rank_ip2_val));
        printf("IP_%-8zu %-12zu %-12zu %-12s %-12zu\n",
               n, rank_ip2_val, log_r, "N/A", n + 1);
    }
    printf("\n");
}

static void demo_log_rank_gap(void) {
    printf("=== Log-Rank Conjecture Gap Analysis ===\n\n");
    printf("%-10s %-10s %-12s %-12s %-12s\n",
           "Rank", "log(rank)", "Lovett UB", "Gap", "Sqrt(log)");
    printf("-------------------------------------------------------\n");

    size_t ranks[] = {10, 100, 1000, 10000, 100000, 1000000};
    for (size_t i = 0; i < 6; i++) {
        lovett_analysis_t a = lovett_analyze(ranks[i]);
        printf("%-10zu %-10zu %-12zu %-12.1f %-12.1f\n",
               a.rank, a.log_rank_bound, a.lovett_bound,
               a.gap_factor, a.sqrt_rank_over_log);
    }
    printf("\n");
}

int main(void) {
    printf("\n");
    printf("  mini-rectangle-rank-method: Rank-Based Lower Bounds\n");
    printf("  ===================================================\n\n");

    demo_rank_comparison();
    demo_log_rank_gap();

    printf("=== Sign-Rank Lower Bound (Forster) ===\n\n");
    pm1_matrix_t *pm = pm1_matrix_create(4, 4);
    pm1_matrix_set(pm, 0, 0, 1); pm1_matrix_set(pm, 1, 1, 1);
    pm1_matrix_set(pm, 2, 2, 1); pm1_matrix_set(pm, 3, 3, 1);
    pm1_matrix_set(pm, 0, 1, -1); pm1_matrix_set(pm, 1, 0, -1);
    rank_lower_bound_report_t rep = rank_compute_all_bounds(pm);
    rank_report_print(&rep);
    printf("\n");

    printf("=== Discrepancy Bound ===\n\n");
    printf("IP_10 discrepancy: %.6e\n", discrepancy_ip(10));
    printf("DISJ_10 discrepancy: %.6e\n", discrepancy_disj(10));
    printf("EQ_10 discrepancy: %.6e\n", discrepancy_eq(10));

    pm1_matrix_destroy(pm);
    printf("\nDemonstration complete.\n");
    return 0;
}
