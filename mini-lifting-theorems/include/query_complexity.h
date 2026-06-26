/**
 * @file query_complexity.h
 * @brief Query Complexity Measures and Their Relationships
 *
 * Reference: Buhrman & de Wolf (2002), "Complexity Measures and Decision
 *            Tree Complexity: A Survey".
 *
 * This module formalizes the relationships between various query complexity
 * measures that are central to lifting theorems. The key inequality chain:
 *
 *   bs(f) <= C(f) <= D^dt(f) <= C(f) * bs(f) <= bs(f)^2 <= D^dt(f)^2
 *
 * And for randomized complexity:
 *   R^dt(f) >= sqrt(D^dt(f))   (for total functions)
 *
 * These relationships are lifted to communication complexity by
 * composing f with a gadget g.
 *
 * Knowledge Coverage: L1 (Definitions), L2 (Core Concepts), L3 (Math Structures)
 */

#ifndef QUERY_COMPLEXITY_H
#define QUERY_COMPLEXITY_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>
#include "decision_tree.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  L1: Query Complexity Measures
 * ------------------------------------------------------------------ */

/**
 * Deterministic decision tree complexity D^dt(f).
 * Minimum depth of a decision tree computing f exactly.
 */
size_t qc_deterministic(const bool_func_t *f);

/**
 * Zero-error randomized complexity R0^dt(f).
 * Minimum expected depth of a randomized DT that is always correct.
 */
double qc_zero_error_randomized(const bool_func_t *f);

/**
 * Bounded-error randomized complexity R2^dt(f).
 * Minimum depth of a randomized DT that errs with prob <= 1/3.
 */
size_t qc_bounded_error_randomized(const bool_func_t *f);

/**
 * Quantum query complexity Q2(f).
 * Minimum number of quantum queries to compute f with error <= 1/3.
 */
size_t qc_quantum(const bool_func_t *f);

/**
 * Certificate complexity C(f) = max_x C_x(f).
 * Maximum over x of the minimum certificate size for x.
 */
size_t qc_certificate(const bool_func_t *f);

/**
 * Decision tree size: total number of nodes in the optimal DT.
 */
size_t qc_decision_tree_size(const bool_func_t *f);

/**
 * Sensitivity s(f) = max_x s(f,x).
 * Maximum number of neighbors of x where f flips.
 */
size_t qc_sensitivity(const bool_func_t *f);

/**
 * Block sensitivity bs(f) = max_x bs(f,x).
 * Maximum number of disjoint blocks whose simultaneous flip changes f(x).
 */
size_t qc_block_sensitivity(const bool_func_t *f);

/**
 * Fractional block sensitivity fbs(f).
 * LP relaxation of block sensitivity.
 */
double qc_fractional_block_sensitivity(const bool_func_t *f);

/**
 * Approximate degree with error epsilon.
 * deg_eps(f) = min{deg(p) : |p(x) - f(x)| <= eps for all x}.
 */
size_t qc_approximate_degree(const bool_func_t *f, double eps);

/**
 * Threshold degree: minimum degree for sign-representation.
 * deg_+(f) = min{deg(p) : sign(p(x)) = (-1)^{f(x)} for all x}.
 */
size_t qc_threshold_degree(const bool_func_t *f);

/**
 * Exact degree deg(f): degree of the unique multilinear real
 * polynomial representing f.
 */
size_t qc_exact_degree(const bool_func_t *f);

/* ------------------------------------------------------------------ *
 *  L2: Relationships Between Measures
 * ------------------------------------------------------------------ */

/**
 * Verify the sensitivity theorem: bs(f) <= s(f)^2 (Huang 2019).
 * Returns true if the inequality holds for given f.
 */
bool qc_verify_sensitivity_conjecture(const bool_func_t *f);

/**
 * Verify: C(f) <= D^dt(f) (certificate is a lower bound).
 */
bool qc_verify_certificate_lower_bound(const bool_func_t *f);

/**
 * Verify: D^dt(f) <= C(f) * bs(f) (the product bound).
 */
bool qc_verify_product_bound(const bool_func_t *f);

/**
 * Verify: D^dt(f) <= bs(f)^2 (the square bound).
 */
bool qc_verify_square_bound(const bool_func_t *f);

/**
 * Verify: s(f) <= bs(f) <= C(f) (standard chain).
 */
bool qc_verify_standard_chain(const bool_func_t *f);

/**
 * Verify: D^dt(f) >= log(rank(M_f)) / log(3) via Nisan-Smolensky rank.
 * Returns the rank-based lower bound.
 */
size_t qc_nisan_smolensky_bound(const bool_func_t *f);

/* ------------------------------------------------------------------ *
 *  L3: Spectral Query Complexity
 * ------------------------------------------------------------------ */

/**
 * Compute the adversary bound ADV(f), which characterizes
 * quantum query complexity: Q2(f) = Theta(ADV(f)).
 *
 * @param f The Boolean function.
 * @return  The adversary lower bound value.
 */
double qc_adversary_bound(const bool_func_t *f);

/**
 * Compute the general adversary bound ADV^{+-}(f).
 * This exactly characterizes quantum query complexity for any function.
 */
double qc_general_adversary_bound(const bool_func_t *f);

/**
 * Compute the weighted adversary bound with a given weight scheme.
 */
double qc_weighted_adversary_bound(const bool_func_t *f,
                                    double (*weight)(size_t, size_t));

/* ------------------------------------------------------------------ *
 *  L4: Fundamental Query Complexity Relations
 * ------------------------------------------------------------------ */

/**
 * Nisan's Theorem (1989): For any Boolean function f,
 * D^dt(f) <= C(f) * bs(f).
 *
 * This function verifies the bound and returns the product C(f)*bs(f).
 */
size_t qc_nisan_bound(const bool_func_t *f);

/**
 * Beals-Buhrman-Cleve-Mosca-de Wolf (1998):
 * D^dt(f) = O(Q2(f)^6) for total Boolean functions.
 *
 * Returns true if the relationship holds for given f.
 */
bool qc_verify_bbcmdw_bound(const bool_func_t *f);

/**
 * The Sensitivity Theorem (Huang 2019):
 * D^dt(f) <= s(f)^4 for total Boolean functions.
 *
 * This verifies the theorem for the given function.
 */
bool qc_verify_huang_bound(const bool_func_t *f);

/* ------------------------------------------------------------------ *
 *  L5: Query Algorithms for Specific Functions
 * ------------------------------------------------------------------ */

/**
 * Optimal decision tree for the OR_n function.
 * D^dt(OR_n) = n (must query all bits in worst case).
 */
decision_tree_t *qc_build_or_tree(size_t n);

/**
 * Optimal decision tree for the AND_n function.
 * D^dt(AND_n) = n (must query all bits in worst case).
 */
decision_tree_t *qc_build_and_tree(size_t n);

/**
 * Optimal decision tree for the PARITY_n function.
 * D^dt(PARITY_n) = n (all bits must be queried).
 */
decision_tree_t *qc_build_parity_tree(size_t n);

/**
 * Optimal decision tree for the MAJORITY_n function.
 * D^dt(MAJORITY_n) = n (by reduction to PARITY).
 */
decision_tree_t *qc_build_majority_tree(size_t n);

/**
 * Build a decision tree for the ADDRESS function:
 * f(a_0..a_{k-1}, d_0..d_{2^k-1}) = d_a where a is a k-bit address.
 * D^dt(ADDRESS) = k + 1.
 */
decision_tree_t *qc_build_address_tree(size_t k);

/**
 * Build a decision tree for the SINK function (connected components
 * of a graph, used in Raz-McKenzie separation).
 *
 * The SINK function on an N-vertex directed graph: given edge queries,
 * determine if the graph has a sink. This is the key function
 * used in monotone vs non-monotone separation proofs.
 */
decision_tree_t *qc_build_sink_tree(size_t n_vertices);

/* ------------------------------------------------------------------ *
 *  L6: Canonical Query Problems
 * ------------------------------------------------------------------ */

/**
 * Compute the query complexity of PARITY o AND_2^n.
 * This is the "tree evaluation" problem: evaluate an AND-OR tree.
 * Known: D^dt(PARITY o AND_2^n) = n (Saks-Wigderson 1986).
 */
size_t qc_parity_and_complexity(size_t n);

/**
 * Compute the query complexity of recursive MAJORITY_3^d.
 * Known: D^dt(MAJ3^d) = Theta(2^d) = Theta(n^{log_3 2}).
 */
size_t qc_recursive_majority_complexity(size_t depth);

/**
 * NAND tree evaluation: NAND^d on 2^d leaves.
 * D^dt(NAND^d) = n^{log_2((1+sqrt{33})/4)} = n^{0.753...}
 * (Saks-Wigderson 1986, improved by Santha 1995).
 */
size_t qc_nand_tree_complexity(size_t depth);

/* ------------------------------------------------------------------ *
 *  L7: Applications of Query Complexity
 * ------------------------------------------------------------------ */

/**
 * Compute the decision list representation of a Boolean function.
 * A decision list is a sequential list of (term, output) pairs.
 * f(x) = output of the first matching term.
 *
 * @param f          The function.
 * @param depth_out  Output: depth of the decision list.
 * @return           The decision list as a string (caller frees).
 */
char *qc_to_decision_list(const bool_func_t *f, size_t *depth_out);

/**
 * Compute the OBDD (Ordered Binary Decision Diagram) size.
 * OBDD size relates to decision tree complexity via:
 * OBDD(f) <= n * 2^{D^dt(f)}.
 */
size_t qc_obdd_size(const bool_func_t *f, const size_t *var_order);

/**
 * Property testing query complexity: minimum queries to distinguish
 * f from functions that are epsilon-far from having property P.
 */
size_t qc_property_testing_queries(const bool_func_t *f, double epsilon);

#ifdef __cplusplus
}
#endif

#endif /* QUERY_COMPLEXITY_H */