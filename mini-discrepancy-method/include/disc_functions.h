/**
 * @file disc_functions.h
 * @brief Canonical Communication Functions and Their Sign Matrices
 *
 * Reference: Kushilevitz & Nisan (1997), Sherstov (2008), Lee & Shraibman (2009).
 *
 * This header defines the communication matrices for major canonical functions
 * studied through the discrepancy method. Each function f: X × Y -> {0,1} is
 * represented as a +/-1 sign matrix where M[x][y] = (-1)^{f(x,y)}.
 *
 * Key canonical functions:
 *   DISJ_n  — Set Disjointness (most studied; Omega(n) via discrepancy)
 *   IP_n    — Inner Product modulo 2 (Hadamard matrix; Omega(n))
 *   GT_n    — Greater-Than (Theta(log n) via discrepancy — tight!)
 *   EQ_n    — Equality (O(log n) protocol; discrepancy gives weak bound)
 *   MAJ_n   — Majority function
 *   TRIBES  — Tribes function (DNF of ANDs)
 *   XOR_n   — Parity / XOR (discrepancy 0 — trivial lower bound!)
 *   GHD     — Gap Hamming Distance
 */

#ifndef DISC_FUNCTIONS_H
#define DISC_FUNCTIONS_H

#include "discrepancy.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================== *
 *  L6: Canonical Communication Functions — Matrix Generators
 * ================================================================== */

/**
 * @brief Generate the sign matrix for Set Disjointness (DISJ_n).
 *
 * Universe [n]. Alice has x ⊆ [n], Bob has y ⊆ [n].
 * DISJ_n(x, y) = 1 iff x ∩ y = ∅.
 *
 * We encode x, y as bit vectors of length n:
 *   x_i = 1 iff i ∈ x (Alice's set)
 *   y_i = 1 iff i ∈ y (Bob's set)
 *
 * DISJ_n(x,y) = AND_{i=1}^n NOT(x_i AND y_i)
 *             = 1 iff for all i, (x_i, y_i) ≠ (1,1).
 *
 * The matrix size is 2^n × 2^n.
 *
 * @param n  Universe size (matrix will be 2^n)
 * @return Sign matrix M for DISJ_n
 */
disc_matrix_t *disc_func_disj(size_t n);

/**
 * @brief Generate the sign matrix for Inner Product modulo 2 (IP_n).
 *
 * IP_n(x, y) = ⊕_{i=1}^n (x_i ∧ y_i)
 *            = sum_i x_i * y_i (mod 2).
 *
 * This is the Hadamard / Walsh matrix H_{2^n}, which is a Sylvester-type
 * Hadamard matrix. Its eigenvalues are all ±2^{n/2}, giving maximal
 * discrepancy decay rate.
 *
 * Key property: disc(IP_n) = 2^{-n/2} exactly.
 *
 * @param n  Bit length
 * @return Sign matrix of size 2^n × 2^n
 */
disc_matrix_t *disc_func_ip(size_t n);

/**
 * @brief Generate the sign matrix for Greater-Than (GT_n).
 *
 * Interpret x, y ∈ {0,1}^n as binary numbers.
 * GT_n(x, y) = 1 iff x > y (as integers).
 *
 * The matrix is of size N × N where N = 2^n.
 * disc(GT_n) = Theta(1/sqrt(N)), giving R_pub(GT_n) = Theta(log n).
 *
 * @param n  Bit length
 * @return Sign matrix M for GT_n
 */
disc_matrix_t *disc_func_gt(size_t n);

/**
 * @brief Generate the sign matrix for Equality (EQ_n).
 *
 * EQ_n(x, y) = 1 iff x == y (as bit strings).
 *
 * The matrix is the identity matrix I_{2^n}: +1 on diagonal, -1 elsewhere.
 * disc(EQ_n) ~ 2^{-n}, so the discrepancy method gives R >= Omega(n).
 * But EQ_n can be solved with O(1) communication using public coins!
 *
 * This is the classic counterexample showing the discrepancy method's
 * limitations: it cannot exploit public randomness.
 *
 * @param n  Bit length
 * @return Identity-type sign matrix for EQ_n
 */
disc_matrix_t *disc_func_eq(size_t n);

/**
 * @brief Generate the sign matrix for XOR/Parity function on n bits.
 *
 * XOR_n(x, y) = ⊕_{i=1}^n x_i ⊕ y_i (bitwise XOR parity).
 *
 * This matrix has discrepancy 0 for symmetric distributions,
 * giving a trivial lower bound. Indeed, PARITY has O(1) randomized CC
 * with public coins (just XOR the hashes).
 *
 * @param n  Bit length
 * @return Sign matrix for XOR_n (2^n × 2^n)
 */
disc_matrix_t *disc_func_xor(size_t n);

/**
 * @brief Generate the sign matrix for the Majority function.
 *
 * MAJ_n(x, y) = 1 iff hamming_weight(x ∧ y) >= n/2.
 *
 * This function is important in threshold circuit complexity.
 * Its discrepancy is O(1/sqrt(n)).
 *
 * @param n  Bit length
 * @return Sign matrix for MAJ_n
 */
disc_matrix_t *disc_func_maj(size_t n);

/**
 * @brief Generate the sign matrix for the Gap Hamming Distance (GHD_n).
 *
 * GHD_n(x, y) = 1 iff |{i : x_i ≠ y_i}| >= n/2 + sqrt(n).
 *
 * This function is crucial for streaming lower bounds.
 * Its randomized CC is Omega(n) despite having large rectangles.
 *
 * @param n  Bit length
 * @return Sign matrix for GHD_n
 */
disc_matrix_t *disc_func_ghd(size_t n);

/* ================================================================== *
 *  L3: Matrix Transformations for Communication Complexity
 * ================================================================== */

/**
 * @brief Convert a Boolean truth table (0/1 array) into a ±1 sign matrix.
 *
 * @param truth_table  Row-major array of 0/1 values
 * @param nrows        Number of rows in truth table
 * @param ncols        Number of columns
 * @return Sign matrix: +1 where truth_table=1, -1 where truth_table=0
 */
disc_matrix_t *disc_from_truth_table(const uint8_t *truth_table,
                                      size_t nrows, size_t ncols);

/**
 * @brief Convert a ±1 sign matrix back to a 0/1 Boolean matrix.
 *
 * @param mat    The sign matrix
 * @return Row-major uint8_t array (caller must free)
 */
uint8_t *disc_to_truth_table(const disc_matrix_t *mat);

/**
 * @brief Create the communication matrix for a composed function F ∘ g^n.
 *
 * F: {0,1}^n -> {0,1} (the outer function)
 * g: X x Y -> {0,1}  (the inner gadget)
 *
 * The composed function is: (F ∘ g^n)((x_1,...,x_n), (y_1,...,y_n))
 *   = F(g(x_1,y_1), g(x_2,y_2), ..., g(x_n,y_n))
 *
 * This is the base construction for lifting theorems. With the pattern
 * matrix method, if g has discrepancy δ < 1, then F ∘ g^n has
 * discrepancy δ^{Omega(n/d)} where d = approxdeg(F).
 *
 * @param outer     Truth table of F (length 2^n)
 * @param n         Number of gadget copies
 * @param gadget    The inner gadget's communication matrix
 * @return Sign matrix for F ∘ g^n (size |X_gadget|^n × |Y_gadget|^n)
 */
disc_matrix_t *disc_func_compose(const uint8_t *outer, size_t n,
                                  const disc_matrix_t *gadget);

/**
 * @brief Create the AND-OR tree communication matrix.
 *
 * AND-OR_tree_n(x, y) = AND_{i in groups} OR_{j in sub-group} (x_{ij} ∧ y_{ij})
 *
 * This is a composed function where the outer function is AND and
 * the inner function is OR composed with AND.
 *
 * @param depth  Depth of the AND-OR tree
 * @return Sign matrix
 */
disc_matrix_t *disc_func_andor_tree(size_t depth);

/* ================================================================== *
 *  L5: Hard Distributions for Canonical Functions
 * ================================================================== */

/**
 * @brief Construct a hard distribution for DISJ_n.
 *
 * The hard distribution for DISJ puts most weight on inputs where
 * x_i = y_i = 1 for roughly n/4 indices, balanced between disjoint
 * and intersecting cases.
 *
 * @param n    Universe size
 * @return Hard distribution (pointer, caller must destroy)
 */
disc_distribution_t *disc_hard_dist_disj(size_t n);

/**
 * @brief Construct a hard distribution for IP_n.
 *
 * The uniform distribution is hard for IP due to the Hadamard property.
 *
 * @param n  Bit length
 * @return Uniform distribution over all 2^{2n} input pairs
 */
disc_distribution_t *disc_hard_dist_ip(size_t n);

/**
 * @brief Construct a hard distribution for GT_n.
 *
 * The hard distribution for GT concentrates on pairs (x,y) near the
 * diagonal where x ≈ y (so the answer is ambiguous).
 *
 * @param n  Bit length
 * @return Hard distribution
 */
disc_distribution_t *disc_hard_dist_gt(size_t n);

#ifdef __cplusplus
}
#endif

#endif /* DISC_FUNCTIONS_H */
