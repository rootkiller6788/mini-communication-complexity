/**
 * @file decision_tree.h
 * @brief Communication Complexity — Lifting Theorems: Decision Tree Model
 *
 * Reference: Kushilevitz & Nisan (1997), "Communication Complexity".
 *            Raz & McKenzie (1999), "Separation of the Monotone NC Hierarchy".
 *            Göös, Pitassi & Watson (2015), "Deterministic Communication vs.
 *            Partition Number".
 *
 * This module defines the decision tree model of computation, which forms the
 * "query complexity" side of lifting theorems. A decision tree for a function
 * f: {0,1}^n → {0,1} queries individual bits of the input and branches on the
 * result, terminating at a leaf labeled with the output.
 *
 * Knowledge Coverage: L1 (Definitions), L2 (Core Concepts), L3 (Math Structures)
 *
 * Key measures:
 *   D^dt(f)  — deterministic decision tree complexity
 *   R^dt(f)  — randomized decision tree complexity
 *   C(f)     — certificate complexity
 *   s(f)     — sensitivity
 *   bs(f)    — block sensitivity
 *
 * Lifting theorems relate these query complexity measures to communication
 * complexity measures of the composed function f∘g^n.
 */

#ifndef DECISION_TREE_H
#define DECISION_TREE_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  L1: Boolean Function Representation
 * ------------------------------------------------------------------ */

/**
 * @brief A Boolean function f: {0,1}^n → {0,1} represented as a truth table.
 *
 * The truth table is indexed by the binary representation of the input.
 * tt[i] = f(i_0, i_1, ..., i_{n-1}) where i_k is the k-th bit of i.
 * Length of truth table = 2^n.
 */
typedef struct {
    size_t n;              /**< Number of input bits */
    uint8_t *truth_table;  /**< Truth table of length 2^n, values in {0,1} */
} bool_func_t;

/**
 * @brief Represent a function by its truth table on 2^n entries.
 *
 * @param n          Number of input bits.
 * @param truth_table Array of length 2^n. Ownership transfers to the struct.
 * @return           Newly allocated Boolean function, or NULL on failure.
 *
 * Complexity: O(2^n).
 */
bool_func_t *bool_func_create(size_t n, uint8_t *truth_table);

/**
 * @brief Free a Boolean function.
 */
void bool_func_destroy(bool_func_t *f);

/**
 * @brief Evaluate f on input x (given as a bit array of length n).
 *
 * @param f     The function.
 * @param bits  Array of n bits (most significant first if big-endian).
 * @return      f(bits) ∈ {0,1}, or UINT8_MAX on error.
 */
uint8_t bool_func_eval(const bool_func_t *f, const uint8_t *bits);

/**
 * @brief Evaluate f on an integer input (bits are LSB-first).
 *
 * @param f  The function.
 * @param x  Integer in [0, 2^n - 1].
 * @return   f(x) ∈ {0,1}.
 */
uint8_t bool_func_eval_int(const bool_func_t *f, size_t x);

/**
 * @brief Create a named Boolean function from standard library.
 *
 * Supported names:
 *   "PARITY"   — f(x) = x_0 ⊕ x_1 ⊕ ... ⊕ x_{n-1}
 *   "MAJORITY" — f(x) = 1 iff sum(x_i) ≥ n/2
 *   "AND"      — f(x) = x_0 ∧ x_1 ∧ ... ∧ x_{n-1}
 *   "OR"       — f(x) = x_0 ∨ x_1 ∨ ... ∨ x_{n-1}
 *   "THRESHOLD_k" — f(x) = 1 iff sum(x_i) ≥ k
 *   "ADDRESS"  — f(a, d) = d_a (address function for pointer chasing)
 *   "CONST0"   — f(x) = 0
 *   "CONST1"   — f(x) = 1
 *
 * @param n    Number of input bits.
 * @param name Function name string.
 * @return     Newly allocated function, or NULL if name unknown.
 */
bool_func_t *bool_func_from_name(size_t n, const char *name);

/* ------------------------------------------------------------------ *
 *  L1 / L2: Decision Tree Definition
 * ------------------------------------------------------------------ */

/**
 * @brief A node in a deterministic decision tree.
 *
 * Internal nodes query a specific bit of the input and branch on its value.
 * Leaf nodes contain the output label.
 */
typedef enum {
    DT_NODE_INTERNAL = 0,  /**< Internal node: queries a bit */
    DT_NODE_LEAF     = 1   /**< Leaf node: returns output value */
} dt_node_type_t;

typedef struct dt_node {
    dt_node_type_t type;       /**< Internal or leaf */
    size_t         query_bit;  /**< Which input bit to query (internal only) */
    uint8_t        output;     /**< Output value (leaf only, 0 or 1) */
    struct dt_node *child0;    /**< Subtree when queried bit = 0 */
    struct dt_node *child1;    /**< Subtree when queried bit = 1 */
} dt_node_t;

/**
 * @brief A deterministic decision tree for a Boolean function.
 *
 * A decision tree is a binary tree where each internal node is labeled
 * by a variable x_i to query, and leaves are labeled by 0 or 1.
 * The cost is the maximum depth (number of queries on the longest path).
 */
typedef struct {
    dt_node_t *root;     /**< Root node of the decision tree */
    size_t     n;        /**< Number of input bits */
    size_t     depth;    /**< Maximum depth (query complexity) */
    size_t     size;     /**< Total number of nodes */
} decision_tree_t;

/**
 * @brief Create an empty decision tree for an n-bit function.
 *
 * Initially just a single leaf node with output 0.
 */
decision_tree_t *dt_create(size_t n);

/**
 * @brief Free a decision tree recursively.
 */
void dt_destroy(decision_tree_t *tree);

/**
 * @brief Free a decision tree node recursively.
 */
void dt_node_destroy(dt_node_t *node);

/**
 * @brief Create a leaf node with a given output.
 */
dt_node_t *dt_node_leaf(uint8_t output);

/**
 * @brief Create an internal node querying a given bit.
 */
dt_node_t *dt_node_internal(size_t query_bit, dt_node_t *child0, dt_node_t *child1);

/**
 * @brief Evaluate a decision tree on an input.
 *
 * @param tree  The decision tree.
 * @param input Array of n bits (bit i = input[i]).
 * @return      Output value ∈ {0,1}, or UINT8_MAX on error.
 */
uint8_t dt_evaluate(const decision_tree_t *tree, const uint8_t *input);

/**
 * @brief Evaluate a decision tree on an integer input (bits LSB-first).
 */
uint8_t dt_evaluate_int(const decision_tree_t *tree, size_t x);

/**
 * @brief Check if a decision tree correctly computes function f.
 *
 * @return true if dt(x) = f(x) for all x ∈ {0,1}^n.
 */
bool dt_verify(const decision_tree_t *tree, const bool_func_t *f);

/**
 * @brief Compute the depth (longest root-to-leaf path) of a decision tree.
 */
size_t dt_compute_depth(const decision_tree_t *tree);

/**
 * @brief Count the number of leaves in a decision tree.
 */
size_t dt_count_leaves(const decision_tree_t *tree);

/* ------------------------------------------------------------------ *
 *  L2: Decision Tree Complexity Measures
 * ------------------------------------------------------------------ */

/**
 * @brief Deterministic decision tree complexity D^dt(f).
 *
 * This is the minimum depth of any decision tree computing f.
 * Computed here via exhaustive search over all trees up to max_depth.
 *
 * @param f         The function.
 * @param max_depth Maximum depth to explore.
 * @param tree_out  If non-NULL, receives the optimal decision tree.
 * @return          D^dt(f), or SIZE_MAX if not found within max_depth.
 *
 * Warning: Exhaustive search is doubly exponential. Use for small n only.
 */
size_t dt_compute_complexity(const bool_func_t *f, size_t max_depth,
                              decision_tree_t **tree_out);

/**
 * @brief Build an optimal decision tree via greedy heuristic (ID3-like).
 *
 * At each node, choose the bit that maximizes information gain
 * (splits the remaining inputs most evenly between 0 and 1 outputs).
 *
 * @param f    The function.
 * @return     A decision tree computing f (not necessarily optimal depth).
 */
decision_tree_t *dt_greedy_build(const bool_func_t *f);

/**
 * @brief Compute the certificate complexity C_x(f) for a specific input x.
 *
 * A certificate is a subset of input bits whose values determine f(x)
 * regardless of other bits. C(f) = max_x C_x(f) = max_x (minimum size
 * of a certificate for x).
 *
 * @param f  The function.
 * @param x  Input value (0 ≤ x < 2^n).
 * @return   Certificate complexity C_x(f).
 */
size_t dt_certificate_complexity(const bool_func_t *f, size_t x);

/**
 * @brief Compute the sensitivity s(f,x) = number of bits whose flip changes f(x).
 *
 * @return Sensitivity of f at input x.
 */
size_t dt_sensitivity(const bool_func_t *f, size_t x);

/**
 * @brief Compute the maximum sensitivity s(f) = max_x s(f,x).
 */
size_t dt_max_sensitivity(const bool_func_t *f);

/**
 * @brief Compute the block sensitivity bs(f,x).
 *
 * Block sensitivity is the maximum number of disjoint blocks B such that
 * flipping all bits in B simultaneously changes f(x).
 *
 * @return Block sensitivity of f at input x.
 */
size_t dt_block_sensitivity(const bool_func_t *f, size_t x);

/**
 * @brief Compute the maximum block sensitivity bs(f) = max_x bs(f,x).
 */
size_t dt_max_block_sensitivity(const bool_func_t *f);

/* ------------------------------------------------------------------ *
 *  L2 / L3: Randomized Decision Trees
 * ------------------------------------------------------------------ */

/**
 * @brief A randomized decision tree: a probability distribution
 *        over deterministic decision trees.
 */
typedef struct {
    size_t n_trees;              /**< Number of deterministic trees */
    decision_tree_t **trees;     /**< Array of n_trees trees */
    double  *probabilities;      /**< Probability mass for each tree (sum to 1) */
} random_decision_tree_t;

/**
 * @brief Create a randomized decision tree from a set of trees and weights.
 *
 * @param n_trees  Number of trees in the distribution.
 * @param trees    Array of pointers to decision trees.
 * @param probs    Array of probabilities (will be normalized to sum 1).
 * @return         New randomized decision tree, or NULL on failure.
 *                 Takes ownership of trees array.
 */
random_decision_tree_t *rdt_create(size_t n_trees, decision_tree_t **trees,
                                    double *probs);

/**
 * @brief Free a randomized decision tree.
 */
void rdt_destroy(random_decision_tree_t *rdt);

/**
 * @brief Evaluate a randomized decision tree with a given random seed.
 *
 * @param rdt   The randomized decision tree.
 * @param input Array of n bits.
 * @param seed  Random seed to select which tree to use (0 to 1).
 * @return      Output value.
 */
uint8_t rdt_evaluate(const random_decision_tree_t *rdt,
                     const uint8_t *input, double seed);

/**
 * @brief Two-sided error probability for a randomized decision tree on input x.
 *
 * The error is the probability (over the distribution) that the output ≠ f(x).
 *
 * @param rdt The randomized decision tree.
 * @param f   The target function.
 * @param x   Input value (0 ≤ x < 2^n).
 * @return    Error probability ∈ [0, 1].
 */
double rdt_error_prob(const random_decision_tree_t *rdt,
                      const bool_func_t *f, size_t x);

/**
 * @brief Maximum error over all inputs.
 */
double rdt_max_error(const random_decision_tree_t *rdt, const bool_func_t *f);

/* ------------------------------------------------------------------ *
 *  L2: Polynomial Degree (Relation to Query Complexity)
 * ------------------------------------------------------------------ */

/**
 * @brief Approximate degree deg_ε(f): minimum degree of a real polynomial
 *        p such that |p(x) - f(x)| ≤ ε for all x ∈ {0,1}^n.
 *
 * This function computes the exact degree (ε = 0) via discrete Fourier
 * analysis over GF(2). The Fourier coefficient at subset S has
 * magnitude |f̂(S)|; non-zero coefficients indicate degree ≥ |S|.
 *
 * @param f The Boolean function.
 * @return  The exact degree deg(f) (ε = 0).
 *
 * Complexity: O(n · 2^n) using the fast Walsh-Hadamard transform.
 */
size_t dt_degree_exact(const bool_func_t *f);

/**
 * @brief Compute all Fourier coefficients of f via fast Walsh-Hadamard.
 *
 * f̂(S) = (1/2^n) Σ_x f(x) · (-1)^{S·x}
 *
 * @param f The Boolean function.
 * @return Array of 2^n double values (f̂(0), f̂(1), ...), caller frees.
 */
double *dt_fourier_coefficients(const bool_func_t *f);

/* ------------------------------------------------------------------ *
 *  L3: Subcube and Monochromatic Structures
 * ------------------------------------------------------------------ */

/**
 * @brief A subcube of the Boolean hypercube {0,1}^n.
 *
 * A subcube is defined by fixing some coordinates to 0 or 1
 * and leaving others free (represented by '*').
 */
typedef enum {
    CB_FIXED_0 = 0,  /**< Bit fixed to 0 */
    CB_FIXED_1 = 1,  /**< Bit fixed to 1 */
    CB_FREE    = 2   /**< Free variable (represented by '*') */
} cube_bit_t;

typedef struct {
    size_t      n;       /**< Dimension of the ambient hypercube */
    cube_bit_t *pattern; /**< Array of length n: FIXED_0, FIXED_1, or FREE */
} subcube_t;

/**
 * @brief Create a subcube from a pattern.
 */
subcube_t *subcube_create(size_t n, const cube_bit_t *pattern);

/**
 * @brief Free a subcube.
 */
void subcube_destroy(subcube_t *cube);

/**
 * @brief Check if a point x belongs to a subcube.
 *
 * @param cube  The subcube.
 * @param x     Integer in [0, 2^n-1] (LSB-first bit encoding).
 * @return      true if x ∈ cube.
 */
bool subcube_contains(const subcube_t *cube, size_t x);

/**
 * @brief Count the number of points in a subcube (= 2^{#FREE}).
 */
size_t subcube_size(const subcube_t *cube);

/**
 * @brief Compute the dimension (number of free variables) of a subcube.
 */
size_t subcube_dimension(const subcube_t *cube);

/**
 * @brief Check if a subcube is monochromatic under function f.
 *
 * A subcube is monochromatic if all points in it have the same f-value.
 *
 * @param cube    The subcube.
 * @param f       The Boolean function.
 * @param val_out If non-NULL, receives the constant value.
 * @return        true if monochromatic.
 */
bool subcube_is_monochrome(const subcube_t *cube, const bool_func_t *f,
                           uint8_t *val_out);

/**
 * @brief Find the largest monochromatic subcube containing a given point.
 *
 * Greedy algorithm: start with all bits free, then fix bits one by one,
 * checking if the resulting subcube remains monochromatic.
 *
 * @param f       The function.
 * @param x       The input point.
 * @param max_cube Output: the maximal monochromatic subcube containing x.
 * @return        The size (number of points) of the subcube.
 */
size_t dt_find_maximal_monochrome_subcube(const bool_func_t *f, size_t x,
                                           subcube_t **max_cube);

#ifdef __cplusplus
}
#endif

#endif /* DECISION_TREE_H */
