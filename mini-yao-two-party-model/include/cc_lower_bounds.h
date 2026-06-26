/**
 * @file cc_lower_bounds.h
 * @brief Lower Bound Methods for Communication Complexity
 *
 * Reference: Kushilevitz & Nisan (1997), Chapters 1–3.
 *            Rao & Yehudayoff (2020), Chapter 3.
 *
 * This module covers the three fundamental lower-bound techniques:
 *
 *   1. Fooling Set Method   — combinatorial: find a large set of inputs
 *      that must lie in distinct monochromatic rectangles.
 *
 *   2. Rectangle Size Method — information-theoretic: under a distribution μ,
 *      if every monochromatic rectangle has small measure, then
 *      communication must be large.
 *
 *   3. Rank Method — algebraic: D(f) ≥ log₂(rank(M_f)).
 *
 *   4. Discrepancy Method — distributional: if discrepancy is small under μ,
 *      then randomized complexity is large (see mini-discrepancy-method).
 *
 * Knowledge Coverage:
 *   L4 (Fundamental Laws): Fooling set lower bound, Rectangle size bound,
 *                           Log-rank bound
 *   L5 (Algorithms/Methods): Fooling set construction, Rank computation
 */

#ifndef CC_LOWER_BOUNDS_H
#define CC_LOWER_BOUNDS_H

#include "cc_protocol.h"
#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  L4: Fooling Set Method
 *
 *  Definition: A set F ⊆ X × Y is a 1-fooling set for f if:
 *    1. For all (x,y) ∈ F: f(x,y) = 1.
 *    2. For all distinct (x₁,y₁), (x₂,y₂) ∈ F:
 *       either f(x₁,y₂) = 0 or f(x₂,y₁) = 0 (or both).
 *
 *  Theorem: D(f) ≥ log₂(|F|) for any 1-fooling set F.
 *
 *  Similarly, a 0-fooling set F' ⊆ X × Y with f(x,y)=0 and the
 *  "mixing" property gives D(f) ≥ log₂(|F'|).
 * ------------------------------------------------------------------ */

/**
 * @brief An input pair (x, y) stored as row and column indices.
 */
typedef struct {
    size_t row;
    size_t col;
} cc_input_pair_t;

/**
 * @brief A fooling set: a collection of input pairs satisfying the
 *        fooling set property for a given function.
 */
typedef struct {
    cc_input_pair_t *pairs;   /**< Array of input pairs */
    size_t size;              /**< Number of pairs */
    size_t capacity;          /**< Allocated capacity */
    uint8_t target_value;     /**< All pairs produce this output value */
} cc_fooling_set_t;

/**
 * @brief Create an empty fooling set.
 */
cc_fooling_set_t *cc_fooling_set_create(uint8_t target_value);

/**
 * @brief Free a fooling set.
 */
void cc_fooling_set_destroy(cc_fooling_set_t *fs);

/**
 * @brief Try to add a pair to the fooling set, maintaining the property.
 *
 * @return true if the pair was added (property holds), false otherwise.
 */
bool cc_fooling_set_add(cc_fooling_set_t *fs, size_t row, size_t col,
                        const cc_matrix_t *mat);

/**
 * @brief Verify that the current set is a valid fooling set for the matrix.
 */
bool cc_fooling_set_verify(const cc_fooling_set_t *fs, const cc_matrix_t *mat);

/**
 * @brief Construct a maximal fooling set for a given function using
 *        greedy search.
 *
 * Complexity: O(|X|·|Y|·|F|) per attempt, exponential in worst case.
 *             Heuristic: uses random restarts and greedy inclusion.
 *
 * @param mat        The communication matrix.
 * @param max_restarts  Number of random restarts for greedy search.
 * @return              Maximal fooling set found.
 */
cc_fooling_set_t *cc_fooling_set_build_greedy(const cc_matrix_t *mat,
                                               size_t max_restarts);

/**
 * @brief Compute the fooling-set lower bound: D(f) ≥ log₂(|F|).
 *
 * @param fs  A valid fooling set.
 * @return    ceil(log₂(|F|))  —  the lower bound on D(f) in bits.
 */
size_t cc_fooling_set_bound(const cc_fooling_set_t *fs);

/* ------------------------------------------------------------------ *
 *  L4: Rectangle Size Lower Bound
 *
 *  Let μ be a distribution over X × Y. If every monochromatic
 *  rectangle has measure at most δ under μ, then:
 *           D_μ(f) ≥ log₂(1/δ)
 *  where D_μ is the μ-distributional communication complexity.
 *
 *  Since D(f) ≥ D_μ(f) for any μ, this gives: D(f) ≥ max_μ log₂(1/δ_μ).
 * ------------------------------------------------------------------ */

/**
 * @brief A probability distribution over X × Y, stored as a matrix.
 */
typedef struct {
    size_t num_rows;
    size_t num_cols;
    double *probs;  /**< Row-major probability masses, non-negative, sum to 1 */
} cc_distribution_t;

cc_distribution_t *cc_distribution_create(size_t nrows, size_t ncols);
void cc_distribution_destroy(cc_distribution_t *dist);
void cc_distribution_uniform(cc_distribution_t *dist);
double cc_distribution_rect_weight(const cc_distribution_t *dist,
                                   const cc_rectangle_t *rect);

/**
 * @brief Compute δ_μ = max weight of any monochromatic rectangle under μ.
 *
 * This is the fundamental quantity for the rectangle-size lower bound.
 * The computation enumerates rectangles greedily (exact computation
 * is NP-hard in general).
 *
 * @param mat   The communication matrix.
 * @param dist  The distribution.
 * @param max_rects  Maximum number of rectangles to examine.
 * @return      δ_μ, the maximum monochromatic rectangle weight.
 */
double cc_rectangle_max_weight(const cc_matrix_t *mat,
                               const cc_distribution_t *dist,
                               size_t max_rects);

/**
 * @brief Rectangle-size lower bound: D(f) ≥ log₂(1/δ_μ) for any distribution μ.
 *
 * Finds the best distribution (from a set of candidates) and returns
 * the corresponding bound.
 */
size_t cc_rectangle_size_bound(const cc_matrix_t *mat, size_t num_candidates);

/* ------------------------------------------------------------------ *
 *  L4: Log-Rank Lower Bound
 *
 *  Theorem (Mehlhorn & Schmidt 1982):
 *    For any Boolean function f: X × Y → {0,1}:
 *        D(f) ≥ log₂(rank_{GF(2)}(M_f))
 *
 *  This is the single most useful algebraic lower bound.
 *
 *  Conjecture (Log-Rank Conjecture, Lovász & Saks 1988):
 *    D(f) = O(log₂(rank(M_f))^{O(1)})
 *  i.e., deterministic communication complexity is polylog in the
 *  rank of the communication matrix.
 *
 *  Best known upper bound: D(f) ≤ O(√rank(M_f) · log rank) (Lovett 2014).
 * ------------------------------------------------------------------ */

/**
 * @brief Compute the GF(2) rank of the communication matrix.
 *
 * Uses Gaussian elimination with bit-level parallelism via 64-bit words.
 *
 * Complexity: O(min(n,m) * n * m / 64).
 */
size_t cc_matrix_rank_gf2(const cc_matrix_t *mat);

/**
 * @brief Compute the real rank of the communication matrix (SVD-based).
 *
 * For the real rank, we use the Gram matrix eigenvalue decomposition.
 * This is useful for randomized complexity bounds (the approximate
 * rank connects to randomized CC via discrepancy).
 *
 * @return Estimated effective rank (number of singular values > epsilon).
 */
size_t cc_matrix_rank_real(const cc_matrix_t *mat, double epsilon);

/**
 * @brief Compute the approximate rank: rank_ε(M) = min{ rank(M') : ||M - M'||_∞ ≤ ε }.
 *
 * The log of approximate rank is a lower bound on randomized complexity
 * (Krause 1996): R_pub(f) ≥ log₂(rank_{1/3}(M_f) - 1).
 */
size_t cc_matrix_approx_rank(const cc_matrix_t *mat, double epsilon,
                             size_t max_rank);

/**
 * @brief Log-rank bound for deterministic communication complexity.
 *
 * @return ceil(log₂(rank_{GF(2)}(M_f) + 1)).
 */
size_t cc_log_rank_bound(const cc_matrix_t *mat);

/**
 * @brief Apply the log-rank bound to the canonical functions.
 *
 * Computes D(f) lower bounds via matrix rank for:
 *   - EQ_n:   rank = 2^n,       D ≥ n
 *   - IP_n:   rank = 2^n - 1,   D ≥ n
 *   - DISJ_n: rank = 2^n,       D ≥ n
 *   - GT_n:   rank = 2,         D ≥ 1
 *
 * Each function is parameterized by n (bit-length of inputs).
 */
size_t cc_log_rank_bound_eq(size_t n);
size_t cc_log_rank_bound_ip2(size_t n);
size_t cc_log_rank_bound_disj(size_t n);
size_t cc_log_rank_bound_gt(size_t n);

/* ------------------------------------------------------------------ *
 *  L4: Tiling Number / Partition Number
 *
 *  The protocol partition number C^P(f) is the minimum number of
 *  monochromatic rectangles needed to partition the communication matrix.
 *  D(f) ≥ log₂(C^P(f)).
 *
 *  The cover number C^D(f) is the minimum number of monochromatic
 *  rectangles needed to cover the matrix.  C^D(f) ≤ C^P(f).
 * ------------------------------------------------------------------ */

/**
 * @brief Greedy algorithm for minimal monochromatic rectangle cover.
 *
 * @return Cover number (upper bound on C^D, lower bound via log).
 */
size_t cc_cover_number_greedy(const cc_matrix_t *mat);

/**
 * @brief Fractional cover number via linear programming relaxation.
 *
 * @return Lower bound on the partition number via LP dual.
 */
double cc_fractional_cover_number(const cc_matrix_t *mat);

/* ------------------------------------------------------------------ *
 *  L5: Combined Lower Bound Computation
 *
 *  Computes all available lower bounds and returns the best (largest).
 * ------------------------------------------------------------------ */

/**
 * @brief Lower bound result combining multiple methods.
 */
typedef struct {
    size_t fooling_set_bound;    /**< From fooling set method */
    size_t log_rank_bound;       /**< From GF(2) log-rank */
    size_t rectangle_size_bound; /**< From rectangle size / distributional */
    size_t best_bound;           /**< max of the above */
    const char *best_method;     /**< Name of the best method */
} cc_lower_bound_report_t;

/**
 * @brief Compute all lower bounds for a function and return the report.
 */
cc_lower_bound_report_t cc_compute_lower_bounds(const cc_matrix_t *mat);

/**
 * @brief Print a human-readable lower bound report.
 */
void cc_lower_bound_report_print(const cc_lower_bound_report_t *report);

#ifdef __cplusplus
}
#endif

#endif /* CC_LOWER_BOUNDS_H */
