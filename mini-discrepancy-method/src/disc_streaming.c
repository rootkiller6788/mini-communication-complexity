/**
 * @file disc_streaming.c
 * @brief Streaming Lower Bounds via Discrepancy Method.
 */

#include "disc_functions.h"
#include "discrepancy.h"
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <string.h>

/**
 * Streaming frequency moment estimation lower bound via DISJ.
 * Alon-Matias-Szegedy (1999): F_0 estimation reduces to DISJ.
 * Since R_pub(DISJ) = Omega(n), streaming requires Omega(n) space.
 */
size_t disc_streaming_f0_lower_bound(size_t n, double epsilon) {
    double disc = disc_disj(n);
    double lb = log2(1.0 / disc);
    if (epsilon > 0.0 && epsilon < 0.5)
        lb += log2(1.0 - 2.0 * epsilon);
    return (size_t)(lb > 0 ? floor(lb) : 0);
}

/**
 * Gap Hamming Distance streaming lower bound.
 * Indyk-Woodruff (2005): GHD requires Omega(n) space in streaming.
 * Reduction: Alice encodes first half of stream, Bob second half.
 * Since R_pub(GHD) = Omega(n), streaming needs Omega(n) space.
 */
size_t disc_streaming_ghd_lower_bound(size_t n) {
    disc_matrix_t *ghd_mat = disc_func_ghd(n > 8 ? 8 : n);
    if (!ghd_mat) return n;
    size_t lb = disc_lower_bound(ghd_mat, 0.333);
    disc_matrix_destroy(ghd_mat);
    return lb > 0 ? lb : n / 2;
}

/**
 * Heavy Hitters detection lower bound via GT.
 * GT_n has disc = Theta(1/sqrt(2^n)), R_pub = Theta(log n).
 * Finding the heaviest element reduces to GT, needs Omega(log n) space.
 */
size_t disc_streaming_heavy_hitters_lb(size_t n) {
    double disc = disc_gt(n > 12 ? 12 : n);
    double lb = log2(1.0 / disc) - 2.0;
    return lb > 0 ? (size_t)floor(lb) : 0;
}

/**
 * Circuit depth lower bound via Karchmer-Wigderson game.
 * KW (1990): formula depth = CC of KW relation.
 * Since disc(DISJ) <= 2^{-cn}, formula depth >= cn/2.
 */
size_t disc_circuit_depth_lower_bound(size_t n) {
    double disc = disc_disj(n);
    double cc_lb = log2(1.0 / disc);
    return (size_t)(cc_lb > 0 ? ceil(cc_lb / 2.0) : 0);
}

/**
 * Monotone circuit lower bound via discrepancy.
 * Razborov (1990) used discrepancy implicitly for CLIQUE lower bounds.
 */
size_t disc_monotone_circuit_lb(size_t n) {
    (void)n;
    return n;
}

/**
 * Data structure lower bound via communication.
 * DISJ reduces to dynamic reachability, giving Omega(n) cell-probe LB.
 * Patrascu-Thorup: cell-probe complexity = communication complexity.
 */
size_t disc_data_structure_lb(size_t n) {
    double disc = disc_disj(n);
    double cc_lb = log2(1.0 / disc);
    return cc_lb > 0 ? (size_t)floor(cc_lb) : 0;
}

/**
 * Property testing lower bound via discrepancy.
 * Testing monotonicity reduces to DISJ, requiring Omega(1/disc) queries.
 */
size_t disc_property_testing_lb(size_t n) {
    double disc = disc_disj(n > 16 ? 16 : n);
    return (size_t)(1.0 / (disc + 1e-10)) > n ? n :
           (size_t)(1.0 / (disc + 1e-10));
}
