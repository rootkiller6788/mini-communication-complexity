/**
 * @file rank_bounds.h
 * @brief Rank-Based Lower Bounds in Communication Complexity
 *
 * Reference: Mehlhorn & Schmidt (1982), Lovász & Saks (1988),
 *            Lovett (2014), Krause (1996).
 *
 * The rank method is the most fundamental algebraic lower bound in
 * communication complexity. For any Boolean function f: X×Y → {0,1}:
 *   D(f) ≥ log₂ rank_{GF(2)}(M_f)
 *   D(f) ≥ log₂ rank_{ℝ}(M_f)
 *   R_pub(f) ≥ log₂ rank_{ε}(M_f) - O(1)  (approximate rank)
 *
 * The Log-Rank Conjecture (Lovász-Saks 1988) asks whether the converse
 * holds up to polynomial factors: D(f) ≤ poly(log rank(M_f)).
 */

#ifndef RANK_BOUNDS_H
#define RANK_BOUNDS_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  Core Matrix Types for Rank Computations
 * ------------------------------------------------------------------ */

/** A Boolean matrix in ±1 representation (M[x][y] ∈ {-1, +1}). */
typedef struct {
    size_t nrows, ncols;
    int8_t *data;  /* ±1 entries */
} pm1_matrix_t;

pm1_matrix_t *pm1_matrix_create(size_t nrows, size_t ncols);
void pm1_matrix_destroy(pm1_matrix_t *mat);
void pm1_matrix_set(pm1_matrix_t *mat, size_t r, size_t c, int8_t val);
int8_t pm1_matrix_get(const pm1_matrix_t *mat, size_t r, size_t c);

/** A real-valued matrix. */
typedef struct {
    size_t nrows, ncols;
    double *data;
} real_matrix_t;

real_matrix_t *real_matrix_create(size_t nrows, size_t ncols);
void real_matrix_destroy(real_matrix_t *mat);
void real_matrix_fill_identity(real_matrix_t *mat);
void real_matrix_fill_hadamard(real_matrix_t *mat);

/* ------------------------------------------------------------------ *
 *  Rank over Different Fields
 * ------------------------------------------------------------------ */

/**
 * @brief GF(2) rank via Gaussian elimination with 64-bit word parallelism.
 * Complexity: O(min(n,m) · n · m / 64).
 */
size_t rank_gf2(const uint8_t *data, size_t nrows, size_t ncols);

/**
 * @brief Rank over the reals using QR decomposition (Gram-Schmidt).
 * Complexity: O(n·m·min(n,m)).
 */
size_t rank_real(real_matrix_t *mat, double epsilon);

/**
 * @brief Rank over GF(p) for prime p ≤ 2^16.
 *
 * This is useful for analyzing functions like IP over GF(p) and for
 * understanding the structure of the communication matrix under
 * different field characteristics.
 */
size_t rank_gfp(const uint8_t *data, size_t nrows, size_t ncols, uint64_t p);

/* ------------------------------------------------------------------ *
 *  Log-Rank Bound
 * ------------------------------------------------------------------ */

/**
 * @brief Compute the log-rank lower bound for a Boolean matrix.
 * D(f) ≥ ceil(log₂(rank_{GF(2)}(M_f))).
 */
size_t log_rank_bound_gf2(const uint8_t *data, size_t nrows, size_t ncols);

/**
 * @brief Compute the real log-rank bound.
 * D(f) ≥ ceil(log₂(rank_{ℝ}(M_f))).
 */
size_t log_rank_bound_real(real_matrix_t *mat, double epsilon);

/* ------------------------------------------------------------------ *
 *  Approximate Rank (L4)
 *
 *  rank_ε(M) = min{ rank(M') : ||M - M'||_∞ ≤ ε }.
 *
 *  Theorem (Krause 1996): R_pub(f) ≥ log₂(rank_{1/3}(M_f)) - O(1).
 *  Theorem (Sherstov 2008): R_pub(f) ≥ log₂(rank_{ε}(M_f)) / poly(1-ε).
 * ------------------------------------------------------------------ */

/**
 * @brief Estimate the approximate rank by truncated SVD.
 *
 * Computes singular values via power iteration and counts those
 * exceeding ε·σ₁ where σ₁ is the largest singular value.
 */
size_t approx_rank_svd(const real_matrix_t *mat, double epsilon);

/**
 * @brief The sign-rank (dimension complexity): minimum dimension d
 * such that there exist vectors u_x, v_y ∈ ℝ^d with
 * sign(⟨u_x, v_y⟩) = M_f[x][y] for all x,y.
 *
 * Sign-rank lower bounds give randomized CC lower bounds via
 * Forster's transformation (2002):
 *   R_pub(f) ≥ log(sign-rank(M_f)) - O(1).
 */
size_t sign_rank_lower_bound(const pm1_matrix_t *mat);

/**
 * @brief Nonnegative rank: rank₊(M) = min r such that M = U·V^T
 * with U,V having nonnegative entries.
 *
 * Connects to randomized CC: R_pub(f) ≥ log(rank₊(M_f)).
 * Also central to extended formulations in combinatorial optimization.
 */
size_t nonnegative_rank_lower_bound(const real_matrix_t *mat);

/* ------------------------------------------------------------------ *
 *  Factorization Norms (γ₂ norm)
 *
 *  Theorem (Linial-Shraibman 2009): R_pub(f) ≥ log(γ₂(M_f)) - O(1).
 *
 *  γ₂(M) = min_{M = U·V^T} max_i { ||u_i||₂·||v_i||₂ }
 *  This is equivalent to the max-norm up to constant factors.
 * ------------------------------------------------------------------ */

/**
 * @brief Estimate the γ₂ factorization norm via semidefinite programming
 * relaxation (gradient descent on the Burer-Monteiro factorization).
 */
double gamma2_norm_estimate(const real_matrix_t *mat, size_t rank_guess,
                            size_t max_iters);

/**
 * @brief Max-norm (related to γ₂): ||M||_max = min_{M=UV^T}
 *        max_i ||u_i||₂ · max_j ||v_j||₂.
 */
double max_norm_estimate(const real_matrix_t *mat, size_t rank_guess);

/* ------------------------------------------------------------------ *
 *  Log-Rank Conjecture Analysis
 *
 *  The Log-Rank Conjecture (Lovász & Saks 1988):
 *    ∀ Boolean f: D(f) ≤ poly(log rank(M_f)).
 *
 *  Best known: D(f) ≤ O(√rank · log rank)  (Lovett 2014).
 *  For XOR functions: D(f) ≤ O(log rank)  (Tsang et al. 2021).
 *
 *  This module provides tools to empirically explore the conjecture.
 * ------------------------------------------------------------------ */

/**
 * @brief Compute D(f) upper bound from Lovett's (2014) theorem.
 */
size_t lovett_upper_bound(size_t rank);

/**
 * @brief Compute the log-rank conjecture gap: D(f) / log(rank).
 * Values > poly(log rank) would be counterexamples to the conjecture.
 */
double log_rank_gap(size_t D_f, size_t rank);

/**
 * @brief Check if a matrix satisfies the log-rank conjecture for
 * a given polynomial degree (i.e., D(f) ≤ log^d(rank) + c).
 */
bool check_log_rank_conjecture(size_t D_f, size_t rank, size_t poly_degree);

/* ------------------------------------------------------------------ *
 *  Canonical Rank Computations (L6)
 * ------------------------------------------------------------------ */

/**
 * @brief Rank of the EQ_n matrix (identity): rank_{GF(2)} = 2^n.
 */
size_t rank_eq(size_t n);

/**
 * @brief Rank of the IP_n matrix (Hadamard): rank_{ℝ} = 2^n.
 */
size_t rank_ip2(size_t n);

/**
 * @brief Rank of the DISJ_n matrix: rank_{GF(2)} = 2^n.
 */
size_t rank_disj(size_t n);

/**
 * @brief Rank of the GT_n matrix (upper triangular): rank = n+1 over ℝ.
 */
size_t rank_gt(size_t n);

/**
 * @brief Construct and return the rank of the pattern matrix F ∘ g^n.
 * This connects to the dual polynomial method for lifting theorems.
 */
size_t rank_pattern_matrix(size_t n, size_t gadget_size);

#ifdef __cplusplus
}
#endif

#endif /* RANK_BOUNDS_H */
