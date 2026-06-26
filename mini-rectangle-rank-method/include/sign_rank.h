/**
 * @file sign_rank.h
 * @brief Sign-Rank and Margin Complexity in Communication Complexity
 *
 * Reference: Forster (2002), "A General Lower Bound on the
 *            Randomized Communication Complexity".
 *            Linial & Shraibman (2009), "Learning Complexity vs
 *            Communication Complexity".
 *
 * The sign-rank (or dimension complexity) of a ±1 matrix M is the
 * minimum dimension d such that there exist vectors u_x, v_y ∈ ℝ^d
 * with sign(⟨u_x, v_y⟩) = M[x][y].
 *
 * Forster's Theorem: R_pub(f) ≥ log(sign-rank(M_f)) - O(1).
 * This is one of the most powerful lower bound methods.
 */

#ifndef SIGN_RANK_H
#define SIGN_RANK_H

#include "rank_bounds.h"
#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  Margin Complexity
 *
 *  The margin of a representation (u_x, v_y) is:
 *    margin = min_{x,y} |⟨u_x, v_y⟩| / (||u_x|| · ||v_y||)
 *
 *  Forster's theorem relates margin to sign-rank:
 *    sign-rank(M) ≥ 1 / margin²
 *
 *  Margin complexity mc(M) = 1/margin.
 * ------------------------------------------------------------------ */

/**
 * @brief Compute the optimal margin for a ±1 matrix via SDP.
 *
 * Uses the Burer-Monteiro factorization approach: minimize
 * ||U·V^T - M||² subject to M[x][y] · ⟨u_x, v_y⟩ ≥ 1.
 *
 * @return Estimated margin (larger is better for upper bounds).
 */
double margin_compute(const pm1_matrix_t *mat, size_t dim, size_t max_iters,
                      double learning_rate);

/**
 * @brief Lower bound on sign-rank from margin:
 *        sign-rank ≥ 1/margin².
 */
size_t sign_rank_from_margin(double margin);

/**
 * @brief Greedy algorithm to find a low-dimensional representation
 *        with positive margin via iterative projection.
 */
size_t sign_rank_greedy(const pm1_matrix_t *mat, size_t max_dim,
                        double target_margin);

/**
 * @brief Compute an explicit representation (U,V) achieving a given margin.
 *
 * @param mat     ±1 communication matrix.
 * @param dim     Target dimension.
 * @param U_out   Output: row vectors (nrows × dim).
 * @param V_out   Output: column vectors (ncols × dim).
 * @param margin_out Output: achieved margin.
 * @return        true if a representation was found.
 */
bool sign_rank_representation(const pm1_matrix_t *mat, size_t dim,
                               double **U_out, double **V_out,
                               double *margin_out);

/**
 * @brief Verify that (U,V) is a valid sign-representation.
 */
bool sign_rank_verify(const pm1_matrix_t *mat,
                      const double *U, const double *V, size_t dim);

/**
 * @brief Forster's lower bound: R_pub(f) ≥ log(sign-rank) - 3.
 */
size_t forster_bound(const pm1_matrix_t *mat);

/* ------------------------------------------------------------------ *
 *  Connections to Other Complexity Measures
 * ------------------------------------------------------------------ */

/**
 * @brief Sign-rank ≤ 2^{D(f)} (every protocol gives a sign-representation).
 *
 * This is the trivial direction: if D(f) = k, then sign-rank ≤ 2^k.
 * Each leaf of the protocol tree corresponds to a rank-1 matrix,
 * and the protocol partitions the matrix into 2^k such pieces.
 */
size_t sign_rank_upper_from_protocol(size_t D_f);

/**
 * @brief Randomized CC from sign-rank (Forster + Newman):
 *        R_pri(f) ≤ O(log(sign-rank) · log log(sign-rank)).
 */
size_t randomized_upper_from_sign_rank(size_t sr);

/**
 * @brief Compute all rank-related lower bounds for a matrix.
 */
typedef struct {
    size_t gf2_rank;
    size_t real_rank;
    size_t sign_rank;
    size_t approx_rank;
    size_t nonneg_rank;
    double gamma2_norm;
    double margin;
    size_t best_bound;
    const char *best_method;
} rank_lower_bound_report_t;

rank_lower_bound_report_t rank_compute_all_bounds(const pm1_matrix_t *mat);
void rank_report_print(const rank_lower_bound_report_t *report);

#ifdef __cplusplus
}
#endif

#endif /* SIGN_RANK_H */
