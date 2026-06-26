/**
 * @file log_rank_conjecture.h
 * @brief The Log-Rank Conjecture and Related Open Problems
 *
 * Reference: Lovász & Saks (1988), "Communication Complexity and
 *            Combinatorial Lattices".
 *            Lovett (2014), "Communication is Bounded by Root of Rank".
 *
 * The log-rank conjecture states: for any Boolean function f,
 *   D(f) ≤ poly(log rank(M_f)).
 *
 * In other words: the deterministic communication complexity is at most
 * polylogarithmic in the rank of the communication matrix.
 *
 * This is one of the most important open problems in communication
 * complexity. Despite decades of work, the best known upper bound is
 * D(f) ≤ O(√rank · log rank) (Lovett 2014).
 *
 * Special cases where the conjecture is known to hold:
 *   - XOR functions (Tsang, Wong, Xie, Zhang 2013)
 *   - Functions with constant approximate rank
 *   - Read-once formulas
 *   - Low-degree polynomials over GF(2)
 */

#ifndef LOG_RANK_CONJECTURE_H
#define LOG_RANK_CONJECTURE_H

#include "rank_bounds.h"
#include <stdint.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  Log-Rank Conjecture Status
 * ------------------------------------------------------------------ */

typedef enum {
    LRC_UNKNOWN = 0,       /**< Not yet analyzed */
    LRC_HOLDS   = 1,       /**< Conjecture holds for this function */
    LRC_OPEN    = 2,       /**< Unknown — within known bounds */
    LRC_VIOLATES = 3,      /**< Would be a counterexample! */
} lrc_status_t;

/**
 * @brief Analyze whether the log-rank conjecture holds for a given
 *        function with communication complexity D and rank r.
 *
 * Checks D ≤ log^c(r) + b for various polynomial degrees c.
 */
lrc_status_t lrc_check(size_t D_f, size_t rank, size_t max_poly_degree);

/**
 * @brief Compute the smallest c such that D ≤ log^c(r).
 */
double lrc_effective_degree(size_t D_f, size_t rank);

/* ------------------------------------------------------------------ *
 *  Known Special Cases
 * ------------------------------------------------------------------ */

/**
 * @brief XOR functions: f(x⊕y). For XOR functions,
 * D(f) ≤ O(log rank) is known (Tsang et al. 2013).
 *
 * The Fourier sparsity of f equals the rank of M_f for XOR functions.
 */
size_t xor_function_upper_bound(size_t rank);

/**
 * @brief Read-once formulas: D(f) ≤ O(log rank · log n).
 */
size_t read_once_upper_bound(size_t rank, size_t n);

/**
 * @brief Low-degree GF(2) polynomials: if f has degree d,
 * then rank ≤ Σ_{i=0}^d C(n,i) and D(f) ≤ O(d · log n).
 */
size_t low_degree_upper_bound(size_t n, size_t degree);

/* ------------------------------------------------------------------ *
 *  Lovett's (2014) Theorem
 *
 *  D(f) ≤ O(√rank · log rank)
 *
 *  This is the best known general upper bound. The proof uses
 *  a combination of the probabilistic method, discrepancy theory,
 *  and iterative protocol construction.
 * ------------------------------------------------------------------ */

typedef struct {
    size_t rank;               /**< Matrix rank */
    size_t lovett_bound;       /**< D(f) upper bound from Lovett 2014 */
    size_t log_rank_bound;     /**< D(f) lower bound = log₂(rank) */
    double gap_factor;         /**< Upper / Lower bound ratio */
    double sqrt_rank_over_log; /**< √rank / log rank — determines the gap */
} lovett_analysis_t;

/**
 * @brief Full Lovett analysis: given rank, compute all derived bounds.
 */
lovett_analysis_t lovett_analyze(size_t rank);

/**
 * @brief Compute the multiplicative gap between known upper and lower bounds.
 * This gap represents our uncertainty about D(f).
 */
double lrc_gap_analysis(size_t rank);

/* ------------------------------------------------------------------ *
 *  Relation to Other Complexity Measures
 * ------------------------------------------------------------------ */

/**
 * @brief Log-rank conjecture for randomized CC:
 *   Is R_pub(f) ≤ poly(log rank_ε(M_f))?
 *
 * This is the approximate log-rank conjecture, equivalent to the
 * original via Newman's theorem.
 */
bool approx_log_rank_conjecture_holds(size_t D_f, size_t rank_eps,
                                       size_t poly_degree);

/**
 * @brief Log-rank for quantum CC:
 *   Is Q(f) ≤ poly(log rank(M_f))?
 *
 * This is a stronger conjecture since Q(f) ≤ R(f) in general.
 */
bool quantum_log_rank_conjecture_hypothesis(size_t D_f, size_t rank,
                                             size_t max_poly);

#ifdef __cplusplus
}
#endif

#endif /* LOG_RANK_CONJECTURE_H */
