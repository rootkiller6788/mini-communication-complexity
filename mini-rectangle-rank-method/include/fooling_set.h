/**
 * @file fooling_set.h
 * @brief Fooling Set Method for Communication Complexity Lower Bounds
 *
 * Reference: Yao (1979), Kushilevitz & Nisan (1997), Section 2.4.
 *
 * A fooling set is one of the most elementary lower bound methods
 * in communication complexity. The idea: find a set S of input pairs
 * such that any two distinct pairs in S cannot share the same
 * monochromatic rectangle in any protocol partition.
 *
 * Definition (1-fooling set): A set S subset f^{-1}(1) such that
 * for any distinct (x1,y1), (x2,y2) in S:
 *   f(x1,y2) = 0 or f(x2,y1) = 0.
 *
 * Theorem: D(f) >= log_2(|S|) for any 1-fooling set S.
 *
 * The fooling set method corresponds to finding a large set of
 * 1-inputs where no two share the same row AND same column in the
 * communication matrix. More precisely, no two can be in the same
 * monochromatic rectangle without creating a 0-entry.
 */

#ifndef FOOLING_SET_H
#define FOOLING_SET_H

#include "rank_bounds.h"
#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================== *
 *  Fooling Set Data Structure (L1, L3)
 * ================================================================== */

/**
 * @brief A single element in a fooling set: a pair (x, y) of inputs.
 */
typedef struct {
    size_t x_index;  /* Alice input index */
    size_t y_index;  /* Bob input index */
    int value;        /* f(x,y): 0 or 1 */
} fooling_pair_t;

/**
 * @brief A fooling set: a collection of pairs with the fooling property.
 *
 * For a 1-fooling set (value = 1): for any distinct pairs i,j,
 * M[x_i][y_j] != 1 or M[x_j][y_i] != 1.
 */
typedef struct {
    fooling_pair_t *pairs;
    size_t size;
    size_t capacity;
    int target_value;  /* The constant value of f on all pairs */
} fooling_set_t;

fooling_set_t *fooling_set_create(size_t capacity, int target_value);
void fooling_set_destroy(fooling_set_t *fs);
bool fooling_set_add(fooling_set_t *fs, size_t x, size_t y, int val);

/**
 * @brief Check if a set of pairs forms a valid fooling set.
 *
 * For a b-fooling set (target_value = b): for any distinct i,j,
 * at least one of M[x_i][y_j], M[x_j][y_i] is not b.
 */
bool fooling_set_verify(const fooling_set_t *fs, const pm1_matrix_t *mat);

/**
 * @brief Compute the lower bound on D(f) from a fooling set.
 * D(f) >= ceil(log2(|S|)).
 */
size_t fooling_set_bound(const fooling_set_t *fs);

/* ================================================================== *
 *  Fooling Set Construction Algorithms (L5)
 * ================================================================== */

/**
 * @brief Find a large 1-fooling set by greedy search.
 *
 * Start with empty set. Iteratively add pairs that maintain
 * the fooling property. Use heuristic: prefer pairs with many
 * incompatible existing pairs to maximize set size.
 */
fooling_set_t *fooling_set_find_greedy(const pm1_matrix_t *mat);

/**
 * @brief Construct the known fooling sets for canonical functions.
 *
 * EQ_n: fooling set of size 2^n (all (x,x) pairs).
 * DISJ_n: fooling set of size 2^n (complement pairs).
 * IP_n: fooling set of size 2^n - 1 (non-zero inner product pairs).
 * GT_n: fooling set of size n+1 (diagonal-ish elements).
 */
fooling_set_t *fooling_set_eq(size_t n);
fooling_set_t *fooling_set_disj(size_t n);
fooling_set_t *fooling_set_ip(size_t n);
fooling_set_t *fooling_set_gt(size_t n);

/* ================================================================== *
 *  Generalized Fooling Sets (L4, L8)
 * ================================================================== */

/**
 * @brief A k-fooling set: a set S subset f^{-1}(b) such that
 * for any k+1 distinct pairs, at least one pair has the "cross"
 * property (i.e., M[x_i][y_j] != b for some i != j).
 *
 * k=1 recovers the standard fooling set.
 */
typedef struct {
    fooling_set_t base;
    size_t k;  /* Order of the fooling set */
} k_fooling_set_t;

k_fooling_set_t *k_fooling_set_create(size_t capacity, int target_value,
                                       size_t k);
void k_fooling_set_destroy(k_fooling_set_t *kfs);
size_t k_fooling_set_bound(const k_fooling_set_t *kfs);

/* ================================================================== *
 *  Fooling Set vs Rank: Relationship (L8)
 * ================================================================== */

/**
 * @brief Show that fooling set size <= rank over any field.
 *
 * Theorem (Dietzfelbinger et al. 1994): For any Boolean function f,
 * the size of any 1-fooling set is at most rank_{GF(2)}(M_f) + 1.
 * This connects combinatorial lower bounds to algebraic ones.
 */
size_t fooling_set_rank_relation(size_t fooling_set_size, size_t rank);

/**
 * @brief Compare fooling set bound with log-rank bound for a function.
 */
typedef struct {
    size_t fooling_set_size;
    size_t fooling_bound;
    size_t gf2_rank;
    size_t log_rank_bound;
    double fooling_vs_logrank;
} fooling_rank_comparison_t;

fooling_rank_comparison_t fooling_rank_compare(size_t fooling_size,
                                                size_t gf2_rank);

#ifdef __cplusplus
}
#endif

#endif /* FOOLING_SET_H */
