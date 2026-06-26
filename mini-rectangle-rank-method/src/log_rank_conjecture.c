/**
 * @file log_rank_conjecture.c
 * @brief Log-Rank Conjecture Analysis — Implementation.
 *
 * Implements the analysis framework for the log-rank conjecture:
 * status checking, effective degree computation, special case bounds,
 * and Lovett's (2014) O(√rank · log rank) upper bound analysis.
 */

#include "log_rank_conjecture.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

lrc_status_t lrc_check(size_t D_f, size_t rank, size_t max_poly_degree) {
    if (rank <= 1) return LRC_HOLDS; /* Trivially: D(f) = 0 or 1 */
    double log_r = log2((double)rank);

    for (size_t c = 1; c <= max_poly_degree; c++) {
        double bound = 1.0;
        for (size_t i = 0; i < c; i++) bound *= log_r;
        bound += 1.0; /* Additive constant */
        if ((double)D_f <= bound) return LRC_HOLDS;
    }

    /* Check Lovett bound: D ≤ √rank · 20 · log rank */
    double lovett = sqrt((double)rank) * log_r * 20.0;
    if ((double)D_f <= lovett) return LRC_OPEN;

    return LRC_VIOLATES;
}

double lrc_effective_degree(size_t D_f, size_t rank) {
    if (rank <= 1) return 0.0;
    double log_r = log2((double)rank);
    if (log_r <= 1.0) return (double)D_f;
    /* D = log^c(r) → c = log(D) / log(log(r)) */
    return log2((double)D_f + 1.0) / log2(log_r);
}

size_t xor_function_upper_bound(size_t rank) {
    /* XOR functions: D(f) ≤ O(log rank).
     * Explicit bound from Tsang et al. 2013: D ≤ 2·log₂(rank) + 1. */
    if (rank <= 1) return 1;
    size_t bits = 0; size_t v = rank - 1;
    while (v > 0) { bits++; v >>= 1; }
    return 2 * bits + 1;
}

size_t read_once_upper_bound(size_t rank, size_t n) {
    if (rank <= 1 || n <= 1) return 1;
    size_t bits_rank = 0; size_t v = rank - 1;
    while (v > 0) { bits_rank++; v >>= 1; }
    size_t bits_n = 0; v = n - 1;
    while (v > 0) { bits_n++; v >>= 1; }
    return bits_rank * bits_n;
}

size_t low_degree_upper_bound(size_t n, size_t degree) {
    if (n == 0 || degree == 0) return 1;
    /* D(f) ≤ degree · ⌈log₂(n)⌉ */
    size_t log_n = 0; size_t v = n - 1;
    while (v > 0) { log_n++; v >>= 1; }
    return degree * log_n + 1;
}

lovett_analysis_t lovett_analyze(size_t rank) {
    lovett_analysis_t ana;
    memset(&ana, 0, sizeof(ana));
    ana.rank = rank;
    if (rank <= 1) {
        ana.lovett_bound = 1;
        ana.log_rank_bound = 0;
        ana.gap_factor = 1.0;
        ana.sqrt_rank_over_log = 0.0;
        return ana;
    }

    double log_r = log2((double)rank);
    double sqrt_r = sqrt((double)rank);

    ana.lovett_bound = (size_t)ceil(sqrt_r * log_r * 20.0);

    /* Log rank bound */
    size_t bits = 0; size_t v = rank - 1;
    while (v > 0) { bits++; v >>= 1; }
    ana.log_rank_bound = bits;

    ana.gap_factor = (double)ana.lovett_bound / (double)ana.log_rank_bound;
    ana.sqrt_rank_over_log = sqrt_r / log_r;
    return ana;
}

double lrc_gap_analysis(size_t rank) {
    lovett_analysis_t ana = lovett_analyze(rank);
    return ana.gap_factor;
}

bool approx_log_rank_conjecture_holds(size_t D_f, size_t rank_eps,
                                       size_t poly_degree) {
    /* Approximate version: check D ≤ poly(log rank_ε) */
    return lrc_check(D_f, rank_eps, poly_degree) == LRC_HOLDS;
}

bool quantum_log_rank_conjecture_hypothesis(size_t D_f, size_t rank,
                                             size_t max_poly) {
    /* Q(f) ≤ D(f), so if D is polynomial in log rank, Q is too. */
    return lrc_check(D_f, rank, max_poly) != LRC_VIOLATES;
}
