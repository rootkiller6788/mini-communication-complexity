/**
 * @file lifting_core.h
 * @brief Lifting Theorems: Core Definitions, Composed Functions, and Main Theorems
 *
 * Reference: Raz & McKenzie (1999), "Separation of the Monotone NC Hierarchy".
 *            Goos, Pitassi & Watson (2015), "Deterministic Communication vs.
 *            Partition Number".
 *            Shi & Zhu (2009), "Quantum Communication Complexity of Block-
 *            Composed Functions".
 *
 * A lifting theorem relates the query complexity of a function f to the
 * communication complexity of the composed function f o g^n:
 *
 *   F(x1..xn, y1..yn) = f( g(x1,y1), ..., g(xn,yn) )
 *
 * where f: {0,1}^n -> {0,1} is the outer function and
 *       g: X x Y -> {0,1} is the gadget.
 *
 * Knowledge Coverage: L1 Definitions, L2 Core Concepts, L4 Fundamental Theorems
 */

#ifndef LIFTING_CORE_H
#define LIFTING_CORE_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>
#include "decision_tree.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================== *
 *  L1: Gadget Function
 * ================================================================== */

/**
 * A gadget is a two-party function g: X x Y -> {0,1}.
 * Common gadgets: INDEX (X=[n], Y={0,1}^n), IP (inner product mod 2),
 * NAND (X=Y={0,1}), EQ (X=Y={0,1}^k).
 */
typedef uint8_t (*gadget_func_t)(size_t x, size_t y, void *ctx);

typedef struct {
    gadget_func_t func;
    size_t        alice_domain;
    size_t        bob_domain;
    void         *ctx;
    char          name[64];
} gadget_t;

gadget_t *gadget_create(gadget_func_t func, size_t alice_domain,
                         size_t bob_domain, void *ctx, const char *name);
void gadget_destroy(gadget_t *gadget);
uint8_t gadget_eval(const gadget_t *gadget, size_t x, size_t y);

/* ================================================================== *
 *  L1: Composed Function F = f o g^n
 * ================================================================== */

typedef struct {
    bool_func_t *outer;
    gadget_t    *gadget;
    size_t       n;
    size_t       alice_input_size;
    size_t       bob_input_size;
} composed_func_t;

composed_func_t *composed_func_create(bool_func_t *outer, gadget_t *gadget);
void composed_func_destroy(composed_func_t *cf);
uint8_t composed_func_eval(const composed_func_t *cf,
                           const size_t *alice_inputs,
                           const size_t *bob_inputs);
void composed_func_compute_z(const composed_func_t *cf,
                             const size_t *alice_inputs,
                             const size_t *bob_inputs,
                             uint8_t *z_out);

/* ================================================================== *
 *  L2: Communication Complexity Lower Bounds via Lifting
 * ================================================================== */

/**
 * Lower bound using fooling set lifting:
 * If f has a fooling set of size s, then D^dt(f) >= log2(s).
 * Then D(f o g^n) >= log2(s) * log2(chi(g)) where chi(g) is
 * the chromatic number of g's communication matrix.
 */
size_t lifting_lower_bound_fooling(const composed_func_t *cf);

/**
 * Lower bound using log-rank lifting:
 * D(f o g^n) >= D^dt(f) * (log2 rank(M_g) - O(1)).
 * Uses GF(2) rank of the gadget's communication matrix.
 */
size_t lifting_lower_bound_log_rank(const composed_func_t *cf);

/**
 * Lower bound using discrepancy lifting.
 * For composed functions, discrepancy relates to the
 * approximate degree of the outer function.
 */
size_t lifting_lower_bound_discrepancy(const composed_func_t *cf);

/* ================================================================== *
 *  L2: Decision Tree to Communication Protocol Simulation
 * ================================================================== */

/**
 * Convert a decision tree for f into a communication protocol for F.
 * This is the "easy direction": each DT query of z_i = g(x_i,y_i)
 * is simulated by a CC protocol for g on (x_i, y_i).
 *
 * Cost: d queries * C(g) bits = D^dt(f) * D(g).
 *
 * @param dt       Decision tree computing f.
 * @param gadget   The gadget g.
 * @return         Communication cost of the resulting protocol,
 *                 or SIZE_MAX on error.
 */
size_t dt_to_cc_simulation(const decision_tree_t *dt, const gadget_t *gadget);

/**
 * Upper bound via decision tree: D(f o g^n) <= D^dt(f) * D(g).
 */
size_t lifting_upper_bound_dt(const bool_func_t *f, const gadget_t *gadget);

/* ================================================================== *
 *  L4: Main Lifting Theorems
 * ================================================================== */

/**
 * Deterministic lifting theorem (Goos-Pitassi-Watson 2015):
 * D(f o IND^n) = Theta(D^dt(f) * log n).
 *
 * For general gadget g: D(f o g^n) >= D^dt(f) * (log chi(g) - O(1)).
 *
 * Returns the tightness ratio (upper / lower), or 0.0 on error.
 */
double lifting_theorem_verify(const bool_func_t *f, const gadget_t *gadget,
                               size_t *lower_out, size_t *upper_out);

/**
 * Randomized lifting lower bound.
 * R(f o g^n) >= R^dt(f) * Omega(R(g)).
 */
size_t lifting_randomized_lower_bound(const composed_func_t *cf);

/**
 * Quantum lifting lower bound (Lee-Shraibman 2009):
 * Q(f o g^n) = Omega(deg_eps(f) * log rank(g)).
 */
size_t lifting_quantum_lower_bound(const composed_func_t *cf);

/**
 * Raz-McKenzie Simulation Theorem (1999):
 * For g = INDEX_m: D(f o INDEX_m^n) = Theta(D^dt(f) * log m).
 *
 * This is the foundational lifting result used to separate
 * monotone NC from non-monotone NC.
 */
size_t raz_mckenzie_bound(const bool_func_t *f, size_t m,
                           size_t *lower_out, size_t *upper_out);

/* ================================================================== *
 *  L3/L4: Partition Numbers and Rectangle Covers
 * ================================================================== */

/**
 * Partition number chi(F): minimum number of monochromatic
 * rectangles to partition the communication matrix of F.
 *
 * log chi(f o g^n) = Theta(D^dt(f) * log chi(g))  (GPW 2015)
 */
size_t lifting_partition_number(const composed_func_t *cf);

/**
 * Cover number C^D(F): minimum number of monochromatic
 * rectangles to cover all 1-inputs of F.
 */
size_t lifting_cover_number_ones(const composed_func_t *cf);

/**
 * Fooling set size for a composed function.
 * D(F) >= log2 |S| for any fooling set S.
 */
size_t lifting_fooling_set_size(const composed_func_t *cf);

/* ================================================================== *
 *  L3: Composed Inputs
 * ================================================================== */

typedef struct {
    size_t *alice_inputs;
    size_t *bob_inputs;
    size_t  n;
} composed_input_t;

composed_input_t *composed_input_create(size_t n);
void composed_input_destroy(composed_input_t *input);

/**
 * Check if two composed inputs form a fooling pair for F = f o g^n.
 * (a,b) and (a',b') fool if F(a,b)=F(a',b') but F(a,b')!=F(a,b).
 */
bool composed_input_is_fooling_pair(const composed_func_t *cf,
                                     const composed_input_t *in1,
                                     const composed_input_t *in2);

/**
 * Verify that a set of composed inputs forms a valid fooling set.
 */
bool lifting_verify_fooling_set(const composed_func_t *cf,
                                 composed_input_t **inputs, size_t n_elems);

/* ================================================================== *
 *  L5: Rectangle Decomposition Analysis
 * ================================================================== */

/**
 * A monochromatic rectangle in the composed function space.
 * This is a Cartesian product of Alice's and Bob's input subsets.
 */
typedef struct {
    size_t *alice_set;
    size_t *bob_set;
    size_t  alice_size;
    size_t  bob_size;
    uint8_t output;
    size_t  n;
} composed_rectangle_t;

composed_rectangle_t *composed_rect_create(size_t n);
void composed_rect_destroy(composed_rectangle_t *rect);
bool composed_rect_is_monochrome(const composed_rectangle_t *rect,
                                  const composed_func_t *cf);

/**
 * Decompose a composed function's communication matrix into
 * rectangles induced by outer function's decision tree leaves.
 *
 * Each leaf of a DT for f corresponds to a subcube; lifting this
 * gives a rectangle in the communication matrix of F.
 *
 * @param cf   The composed function.
 * @param dt   Decision tree for f.
 * @param nrects_out Output: number of rectangles.
 * @return     Array of rectangles (caller frees each, then the array).
 */
composed_rectangle_t **lifting_decompose_by_dt(const composed_func_t *cf,
                                                const decision_tree_t *dt,
                                                size_t *nrects_out);

/* ================================================================== *
 *  L7: Application-Level Lifting Functions
 * ================================================================== */

/**
 * Lower bound for PARITY o NAND^n: D >= n.
 */
size_t lifting_parity_nand_lower_bound(size_t n);

/**
 * Lower bound for pointer chasing P_k on domain size m.
 * D(P_k) >= (k+1) * log m.
 */
size_t lifting_pointer_chasing_lower_bound(size_t k, size_t m);

/**
 * Lower bound for AND-OR tree of depth 'depth' with fanin.
 * D(tree o gadget) >= fanin^depth * log chi(g).
 */
size_t lifting_and_or_tree_lower_bound(size_t depth, size_t fanin);

#ifdef __cplusplus
}
#endif

#endif /* LIFTING_CORE_H */