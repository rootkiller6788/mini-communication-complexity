/**
 * @file example_lower_bound.c
 * @brief Example: Computing Lower Bounds for Communication Problems.
 *
 * Systematically computes the three types of lower bounds
 * (fooling set, log-rank, rectangle size) for the canonical
 * communication problems EQ_n, DISJ_n, IP_n, GT_n.
 *
 * Also demonstrates:
 *   - The log-rank conjecture
 *   - Distributional method for randomized lower bounds
 *   - Application: VLSI AT² and streaming lower bounds
 */

#include "cc_lower_bounds.h"
#include "cc_functions.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* Helper: create the communication matrix for a bit-string function */
static cc_matrix_t *build_matrix_for_n(cc_func_t f, size_t N, void *ctx) {
    cc_matrix_t *mat = cc_matrix_create(N, N);
    cc_matrix_fill(mat, f, ctx);
    return mat;
}

/* Bit-string EQ wrapper for cc_func_t */
typedef struct { size_t n; } bits_ctx_t;

static uint8_t eq_bits_wrapper(size_t x, size_t y, void *ctx) {
    bits_ctx_t *bctx = (bits_ctx_t *)ctx;
    cc_bits_t *bx = cc_bits_create(bctx->n);
    cc_bits_t *by = cc_bits_create(bctx->n);
    cc_bits_from_u64(bx, x);
    cc_bits_from_u64(by, y);
    uint8_t result = cc_func_eq(bctx->n, bx, by) ? 1 : 0;
    cc_bits_destroy(bx);
    cc_bits_destroy(by);
    return result;
}

static uint8_t disj_bits_wrapper(size_t x, size_t y, void *ctx) {
    bits_ctx_t *bctx = (bits_ctx_t *)ctx;
    cc_bits_t *bx = cc_bits_create(bctx->n);
    cc_bits_t *by = cc_bits_create(bctx->n);
    cc_bits_from_u64(bx, x);
    cc_bits_from_u64(by, y);
    uint8_t result = cc_func_disj(bx, by) ? 1 : 0;
    cc_bits_destroy(bx);
    cc_bits_destroy(by);
    return result;
}

static uint8_t ip2_bits_wrapper(size_t x, size_t y, void *ctx) {
    bits_ctx_t *bctx = (bits_ctx_t *)ctx;
    cc_bits_t *bx = cc_bits_create(bctx->n);
    cc_bits_t *by = cc_bits_create(bctx->n);
    cc_bits_from_u64(bx, x);
    cc_bits_from_u64(by, y);
    uint8_t result = cc_func_ip2(bx, by) ? 1 : 0;
    cc_bits_destroy(bx);
    cc_bits_destroy(by);
    return result;
}

static uint8_t gt_bits_wrapper(size_t x, size_t y, void *ctx) {
    bits_ctx_t *bctx = (bits_ctx_t *)ctx;
    cc_bits_t *bx = cc_bits_create(bctx->n);
    cc_bits_t *by = cc_bits_create(bctx->n);
    cc_bits_from_u64(bx, x);
    cc_bits_from_u64(by, y);
    uint8_t result = cc_func_gt(bx, by) ? 1 : 0;
    cc_bits_destroy(bx);
    cc_bits_destroy(by);
    return result;
}

static void analyze_n(const char *name, cc_func_t f,
                      size_t n, void *ctx,
                      size_t known_D, const char *known_R) {
    size_t N = (size_t)1 << n;
    printf("\n=== %s_%zu (|X|=|Y|=%zu) ===\n", name, n, N);
    printf("Known: D(f) = %zu, R_pub(f) = %s\n", known_D, known_R);

    cc_matrix_t *mat = build_matrix_for_n(f, N, ctx);

    /* GF(2) rank */
    size_t rank = cc_matrix_rank_gf2(mat);
    size_t log_rank = cc_log_rank_bound(mat);

    /* Fooling set */
    cc_fooling_set_t *fs = cc_fooling_set_build_greedy(mat, 3);
    size_t fs_bound = fs ? cc_fooling_set_bound(fs) : 0;

    /* Rectangle size */
    size_t rect_bound = cc_rectangle_size_bound(mat, 2);

    /* Cover number */
    size_t cover = cc_cover_number_greedy(mat);

    /* Combined report */
    cc_lower_bound_report_t report = cc_compute_lower_bounds(mat);

    printf("  GF(2) rank:        %zu\n", rank);
    printf("  Log-rank bound:    %zu bits\n", log_rank);
    printf("  Fooling set size:  %zu → bound %zu bits\n",
           fs ? fs->size : 0, fs_bound);
    printf("  Rectangle bound:   %zu bits\n", rect_bound);
    printf("  Cover number:      %zu → ceil(log2) = %zu bits\n",
           cover, (size_t)ceil(log2((double)(cover > 0 ? cover : 1))));
    printf("  Best bound:        %zu bits (%s)\n",
           report.best_bound, report.best_method);
    printf("  Gap (D - best):    %zu bits\n",
           known_D > report.best_bound ? known_D - report.best_bound : 0);

    if (fs) cc_fooling_set_destroy(fs);
    cc_matrix_destroy(mat);
}

int main(void) {
    printf("=== Communication Complexity Lower Bounds ===\n");

    /* EQ_3: small enough to compute everything */
    bits_ctx_t ctx3 = { .n = 3 };
    analyze_n("EQ", eq_bits_wrapper, 3, &ctx3, 4, "O(1)");
    analyze_n("DISJ", disj_bits_wrapper, 3, &ctx3, 4, "Θ(2^n)");
    analyze_n("IP", ip2_bits_wrapper, 3, &ctx3, 4, "Θ(2^n)");
    analyze_n("GT", gt_bits_wrapper, 3, &ctx3, 4, "O(log n)");

    /* Applications */
    printf("\n=== Applications of Communication Lower Bounds ===\n");
    printf("\n--- VLSI AT² Lower Bound ---\n");
    printf("For a function with D(f)=16:\n");
    printf("  AT² ≥ D(f)²/4 = %zu²/4 = %.0f\n", (size_t)16,
           cc_vlsi_at2_lower_bound(16));
    printf("This connects chip area and time to communication complexity.\n");

    printf("\n--- Streaming Lower Bounds ---\n");
    printf("DISJ_n has D(f)=Ω(n).  Therefore:\n");
    printf("  Any streaming algorithm for DISTINCT-ELEMENTS\n");
    printf("  requires Ω(n) bits of space.\n");

    printf("\n--- Cell-Probe Lower Bounds ---\n");
    printf("Data structure for a problem with D(f) = 64:\n");
    printf("  With cell size w=32 bits: t ≥ ceil(64/32) = 2 probes\n");
    printf("  With cell size w=8 bits:  t ≥ ceil(64/8)  = 8 probes\n");

    printf("\n--- The Log-Rank Conjecture ---\n");
    printf("Open since 1988 (Lovász & Saks):\n");
    printf("  Is D(f) = poly(log rank(M_f))?\n");
    printf("Best known: D(f) ≤ O(√(rank) · log rank) (Lovett 2014)\n");

    return 0;
}
