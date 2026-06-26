/**
 * @file example_deterministic.c
 * @brief Example: Deterministic Communication Protocol for Small Functions.
 *
 * Demonstrates:
 *   1. Building communication matrices for EQ_3 and DISJ_3
 *   2. Computing lower bounds via fooling set and log-rank methods
 *   3. Constructing trivial upper-bound protocols
 *   4. The fundamental lemma: D(f) ≥ log₂ |fooling set|
 *
 * Reference: Kushilevitz & Nisan (1997), Section 1.3.
 */

#include "cc_protocol.h"
#include "cc_functions.h"
#include "cc_lower_bounds.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* EQ function for a 3-bit domain */
static uint8_t eq3(size_t x, size_t y, void *ctx) {
    (void)ctx;
    return (x == y) ? 1 : 0;
}

/* DISJ function for a 3-bit domain */
static uint8_t disj3(size_t x, size_t y, void *ctx) {
    (void)ctx;
    return ((x & y) == 0) ? 1 : 0;
}

static void analyze_function(const char *name,
                             cc_func_t f, size_t nrows, size_t ncols) {
    printf("\n--- %s (|X|=%zu, |Y|=%zu) ---\n", name, nrows, ncols);

    /* Build communication matrix */
    cc_matrix_t *mat = cc_matrix_create(nrows, ncols);
    cc_matrix_fill(mat, f, NULL);

    /* Print matrix (up to 8×8) */
    printf("Communication matrix:\n");
    for (size_t r = 0; r < nrows && r < 8; r++) {
        printf("  x=%-2zu: ", r);
        for (size_t c = 0; c < ncols && c < 8; c++) {
            printf("%u ", cc_matrix_get(mat, r, c));
        }
        printf("\n");
    }

    /* Compute lower bounds */
    cc_lower_bound_report_t report = cc_compute_lower_bounds(mat);
    cc_lower_bound_report_print(&report);

    /* GF(2) rank */
    size_t rank = cc_matrix_rank_gf2(mat);
    size_t log_rank = cc_log_rank_bound(mat);
    printf("  GF(2) rank:                %zu\n", rank);
    printf("  Log-rank bound:            %zu bits\n", log_rank);

    /* Cover number */
    size_t cover = cc_cover_number_greedy(mat);
    printf("  Greedy cover number:       %zu rectangles\n", cover);
    printf("  Partition lower bound:     ceil(log2(cover)) = %zu bits\n",
           (size_t)ceil(log2((double)cover)));

    /* Monochrome rectangle count */
    size_t mono = cc_matrix_count_monochrome_rects(mat);
    printf("  Monochromatic rectangles:  %zu\n", mono);

    /* One-way complexity */
    size_t d1 = cc_compute_oneway_complexity(f, nrows, ncols, 10, NULL);
    printf("  One-way complexity D¹:     %zu bits\n", d1);

    /* Upper bound (trivial): Alice sends log(nrows) bits */
    size_t upper = 0;
    size_t val = nrows;
    while (val > 0) { upper++; val >>= 1; }
    printf("  Trivial upper bound:       %zu bits (Alice sends x)\n", upper);

    printf("  Conclusion: %zu ≤ D(f) ≤ %zu\n", report.best_bound, upper);

    cc_matrix_destroy(mat);
}

int main(void) {
    printf("=== Deterministic Communication Complexity Examples ===\n");
    printf("Demonstrating: Communication matrices, lower bounds, protocols\n\n");

    /* EQ_3: domain = {0..7} × {0..7} */
    analyze_function("EQ_3 (Equality)", eq3, 8, 8);

    /* DISJ_3: domain = {0..7} × {0..7} */
    analyze_function("DISJ_3 (Disjointness)", disj3, 8, 8);

    /* AND function as a 2×2 matrix */
    printf("\n--- AND (|X|=2, |Y|=2) ---\n");
    cc_matrix_t *and_mat = cc_matrix_create(2, 2);
    cc_matrix_set(and_mat, 0, 0, 0);  /* 0 AND 0 = 0 */
    cc_matrix_set(and_mat, 0, 1, 0);  /* 0 AND 1 = 0 */
    cc_matrix_set(and_mat, 1, 0, 0);  /* 1 AND 0 = 0 */
    cc_matrix_set(and_mat, 1, 1, 1);  /* 1 AND 1 = 1 */
    cc_lower_bound_report_t and_report = cc_compute_lower_bounds(and_mat);
    cc_lower_bound_report_print(&and_report);

    /* AND's fooling set: only {(1,1)} is a 1-fooling set, size=1.
     * The trivial upper bound is 2 bits (Alice sends x, Bob replies).
     * In fact D(AND) = 2. */
    size_t and_rank = cc_matrix_rank_gf2(and_mat);
    printf("  GF(2) rank of AND matrix: %zu\n", and_rank);
    printf("  D(AND) = 2 (exact known value)\n");
    cc_matrix_destroy(and_mat);

    printf("\n=== Key insights ===\n");
    printf("• D(EQ_n) = n+1 (all bits must be communicated)\n");
    printf("• D(DISJ_n) = n+1 (same, trivial upper bound is tight)\n");
    printf("• D(AND) = 2 (Alice sends bit, Bob replies)\n");
    printf("• Lower bounds: fooling set, log-rank, cover number\n");
    printf("• One key open problem: Log-rank conjecture\n");
    printf("  (Is D(f) = polylog(rank(M_f)) for all Boolean f?)\n");

    return 0;
}
