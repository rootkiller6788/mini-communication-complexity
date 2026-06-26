/**
 * @file gadgets.h
 * @brief Communication Complexity - Lifting Theorems: Standard Gadget Functions
 *
 * Reference: Raz & McKenzie (1999), Goos-Pitassi-Watson (2015)
 *
 * A gadget is a small two-party function g: X x Y -> {0,1} used as the
 * inner function in a composed function f o g^n. The choice of gadget
 * fundamentally affects the lifting behavior.
 *
 * Knowledge Coverage: L1 (Definitions), L3 (Math Structures), L6 (Canonical Problems)
 */

#ifndef GADGETS_H
#define GADGETS_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>
#include "lifting_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  L1: Standard Gadget Implementations
 * ------------------------------------------------------------------ */

/**
 * INDEX_n gadget: Alice has index i in [0..n-1], Bob has n-bit string y.
 * g(i, y) = y_i (the i-th bit of y).
 *
 * Communication matrix: n rows x 2^n columns.
 * Deterministic CC: D(INDEX_n) = ceil(log n) + 1.
 * Randomized CC (public coins): R_pub(INDEX_n) = O(1).
 * This is the key gadget for Raz-McKenzie and GPW lifting.
 *
 * Context: pointer to size_t containing n.
 */
uint8_t gadget_index(size_t x, size_t y, void *ctx);

/**
 * INDEX_m gadget evaluator: x in [0..m-1], y encoded as bits in size_t.
 * For testing, y passes as an integer whose bits are the string.
 */
uint8_t gadget_index_int(size_t x, size_t y_int, size_t m);

/**
 * Inner Product mod 2 (IP_k): X = Y = {0,1}^k.
 * g(x, y) = sum_{j=0}^{k-1} x_j * y_j mod 2.
 *
 * Communication complexity: D(IP_k) = k+1.
 * The communication matrix is a Hadamard matrix: rank = 2^k.
 * Discrepancy: disc(IP_k) = 2^{-k/2} under uniform distribution.
 *
 * Context: pointer to size_t containing k.
 */
uint8_t gadget_ip(size_t x, size_t y, void *ctx);

/**
 * NAND gadget: X = Y = {0,1}, g(x,y) = NOT(x AND y).
 *
 * This is the simplest non-trivial gadget. The communication matrix
 * is a 2x2 matrix with monochromatic rectangles for 1-outputs.
 * D(NAND) = 2, R(NAND) = 1 (public coins).
 */
uint8_t gadget_nand(size_t x, size_t y, void *ctx);

/**
 * Equality (EQ_k): X = Y = {0,1}^k. g(x,y) = 1 iff x = y.
 *
 * Communication matrix: 2^k x 2^k identity-like.
 * D(EQ_k) = k+1, R_pub(EQ_k) = O(1).
 * The log-rank of EQ_k is 1 (the matrix is full rank over reals
 * but not over GF(2); over GF(2) it is I, rank = 2^k).
 *
 * Context: pointer to size_t containing k.
 */
uint8_t gadget_eq(size_t x, size_t y, void *ctx);

/**
 * Greater-Than (GT_k): X = Y = {0,1}^k. g(x,y) = 1 iff x > y (as integers).
 *
 * Communication complexity: D(GT_k) = k+1, R_pub(GT_k) = O(k).
 * The communication matrix is upper-triangular.
 *
 * Context: pointer to size_t containing k.
 */
uint8_t gadget_gt(size_t x, size_t y, void *ctx);

/**
 * Disjointness (DISJ_k): X = Y = {0,1}^k (subsets of [k]).
 * g(x,y) = 1 iff x AND y = 0 (sets are disjoint).
 *
 * D(DISJ_k) = k+1, R_pub(DISJ_k) = Theta(k).
 * This is a key problem: Razborov (1990) proved R(DISJ) = Omega(k).
 *
 * Context: pointer to size_t containing k.
 */
uint8_t gadget_disj(size_t x, size_t y, void *ctx);

/**
 * NOR gadget: g(x,y) = NOT(x OR y).
 * Communication matrix: 2x2, symmetric to NAND.
 */
uint8_t gadget_nor(size_t x, size_t y, void *ctx);

/**
 * XOR gadget: g(x,y) = x XOR y. X = Y = {0,1}.
 * D(XOR) = 2, R_pub(XOR) = 1.
 */
uint8_t gadget_xor(size_t x, size_t y, void *ctx);

/* ------------------------------------------------------------------ *
 *  L3: Communication Matrices of Gadgets
 * ------------------------------------------------------------------ */

/**
 * Build the communication matrix of a gadget g: X x Y -> {0,1}.
 */
uint8_t *gadget_build_matrix(const gadget_t *gadget, size_t *rows, size_t *cols);

/**
 * Compute the GF(2) rank of a gadget's communication matrix.
 */
size_t gadget_gf2_rank(const gadget_t *gadget);

/**
 * Compute the real rank of a gadget's communication matrix.
 */
size_t gadget_real_rank(const gadget_t *gadget);

/**
 * Compute log of the chromatic number chi(g): minimum number of
 * monochromatic rectangles to partition M_g.
 *
 * For INDEX_n: log chi(INDEX_n) = Theta(log n).
 * For IP_k:     log chi(IP_k) = Theta(k).
 * For NAND:      log chi(NAND) = 1.
 */
size_t gadget_log_chromatic_number(const gadget_t *gadget);

/* ------------------------------------------------------------------ *
 *  L6: Gadget Communication Complexity
 * ------------------------------------------------------------------ */

/**
 * Deterministic communication complexity of a gadget.
 */
size_t gadget_deterministic_cc(const gadget_t *gadget);

/**
 * Randomized (public coin) communication complexity.
 */
size_t gadget_randomized_cc(const gadget_t *gadget, double error);

/**
 * Quantum communication complexity of a gadget (approximate).
 */
size_t gadget_quantum_cc(const gadget_t *gadget);

/* ------------------------------------------------------------------ *
 *  L2: Gadget Comparison and Properties
 * ------------------------------------------------------------------ */

/**
 * Compare two gadgets: check if they compute the same function.
 */
bool gadget_equal(const gadget_t *g1, const gadget_t *g2);

/**
 * Check if a gadget is symmetric: g(x,y) = g(y,x) for all x,y.
 */
bool gadget_is_symmetric(const gadget_t *gadget);

/**
 * Check if a gadget is monotone: flipping any input bit from 0 to 1
 * only changes g from 0 to 1 (never 1 to 0).
 */
bool gadget_is_monotone(const gadget_t *gadget);

/**
 * Print a gadget's communication matrix to stdout (for small gadgets).
 */
void gadget_print_matrix(const gadget_t *gadget);

/* ------------------------------------------------------------------ *
 *  L7: Gadget Factory - Create gadgets by name
 * ------------------------------------------------------------------ */

/**
 * Create a gadget from its standard name.
 * Supported: "INDEX", "IP", "NAND", "NOR", "XOR", "EQ", "GT", "DISJ".
 */
gadget_t *gadget_from_name(const char *name, size_t param);

#ifdef __cplusplus
}
#endif

#endif /* GADGETS_H */