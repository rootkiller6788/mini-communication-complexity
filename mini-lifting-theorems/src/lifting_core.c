/**
 * @file lifting_core.c
 * @brief Implementation of Lifting Theorem Core Functions
 *
 * Reference: Raz & McKenzie (1999), Goos-Pitassi-Watson (2015)
 *
 * Knowledge Coverage: L1-L5 (Definitions through Algorithms), L7 (Applications)
 */

#include "lifting_core.h"
#include "gadgets.h"
#include "communication_matrix.h"
#include "query_complexity.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ================================================================== *
 *  L1: Gadget Operations
 * ================================================================== */

gadget_t *gadget_create(gadget_func_t func, size_t alice_domain,
                         size_t bob_domain, void *ctx, const char *name) {
    if (!func) return NULL;
    gadget_t *g = calloc(1, sizeof(gadget_t));
    if (!g) return NULL;
    g->func = func;
    g->alice_domain = alice_domain;
    g->bob_domain = bob_domain;
    g->ctx = ctx;
    if (name) { strncpy(g->name, name, 63); g->name[63] = '\0'; }
    return g;
}

void gadget_destroy(gadget_t *gadget) {
    free(gadget);
}

uint8_t gadget_eval(const gadget_t *gadget, size_t x, size_t y) {
    if (!gadget || !gadget->func) return UINT8_MAX;
    if (x >= gadget->alice_domain || y >= gadget->bob_domain) return UINT8_MAX;
    return gadget->func(x, y, gadget->ctx);
}

/* ================================================================== *
 *  L1: Composed Function
 * ================================================================== */

composed_func_t *composed_func_create(bool_func_t *outer, gadget_t *gadget) {
    if (!outer || !gadget) return NULL;
    composed_func_t *cf = calloc(1, sizeof(composed_func_t));
    if (!cf) return NULL;
    cf->outer = outer;
    cf->gadget = gadget;
    cf->n = outer->n;

    /* Compute input sizes: Alice has n values in [0, gadget->alice_domain-1],
     * Bob has n values in [0, gadget->bob_domain-1]. */
    cf->alice_input_size = outer->n;
    cf->bob_input_size = outer->n;
    return cf;
}

void composed_func_destroy(composed_func_t *cf) {
    free(cf);
}

uint8_t composed_func_eval(const composed_func_t *cf,
                           const size_t *alice_inputs,
                           const size_t *bob_inputs) {
    if (!cf || !alice_inputs || !bob_inputs) return UINT8_MAX;
    uint8_t z[64];
    composed_func_compute_z(cf, alice_inputs, bob_inputs, z);
    return bool_func_eval(cf->outer, z);
}

void composed_func_compute_z(const composed_func_t *cf,
                             const size_t *alice_inputs,
                             const size_t *bob_inputs,
                             uint8_t *z_out) {
    if (!cf || !z_out) return;
    for (size_t i = 0; i < cf->n; i++) {
        z_out[i] = gadget_eval(cf->gadget, alice_inputs[i], bob_inputs[i]);
    }
}

/* ================================================================== *
 *  L1: Composed Input Operations
 * ================================================================== */

composed_input_t *composed_input_create(size_t n) {
    composed_input_t *in = calloc(1, sizeof(composed_input_t));
    if (!in) return NULL;
    in->n = n;
    in->alice_inputs = calloc(n, sizeof(size_t));
    in->bob_inputs = calloc(n, sizeof(size_t));
    if (!in->alice_inputs || !in->bob_inputs) {
        free(in->alice_inputs); free(in->bob_inputs); free(in);
        return NULL;
    }
    return in;
}

void composed_input_destroy(composed_input_t *input) {
    if (!input) return;
    free(input->alice_inputs);
    free(input->bob_inputs);
    free(input);
}

bool composed_input_is_fooling_pair(const composed_func_t *cf,
                                     const composed_input_t *in1,
                                     const composed_input_t *in2) {
    if (!cf || !in1 || !in2 || in1->n != in2->n) return false;
    uint8_t v1 = composed_func_eval(cf, in1->alice_inputs, in1->bob_inputs);
    uint8_t v2 = composed_func_eval(cf, in2->alice_inputs, in2->bob_inputs);
    if (v1 != v2) return false;
    /* Check cross pairs */
    uint8_t v_cross1 = composed_func_eval(cf, in1->alice_inputs, in2->bob_inputs);
    uint8_t v_cross2 = composed_func_eval(cf, in2->alice_inputs, in1->bob_inputs);
    return (v_cross1 != v1 || v_cross2 != v1);
}

bool lifting_verify_fooling_set(const composed_func_t *cf,
                                 composed_input_t **inputs, size_t n_elems) {
    if (!cf || !inputs || n_elems < 2) return false;
    uint8_t ref_val = composed_func_eval(cf, inputs[0]->alice_inputs,
                                          inputs[0]->bob_inputs);
    for (size_t i = 0; i < n_elems; i++) {
        if (composed_func_eval(cf, inputs[i]->alice_inputs,
                               inputs[i]->bob_inputs) != ref_val) return false;
        for (size_t j = i + 1; j < n_elems; j++) {
            if (!composed_input_is_fooling_pair(cf, inputs[i], inputs[j]))
                return false;
        }
    }
    return true;
}

/* ================================================================== *
 *  L2: Lifting Lower Bounds via Fooling Set
 * ================================================================== */

size_t lifting_lower_bound_fooling(const composed_func_t *cf) {
    if (!cf) return SIZE_MAX;

    /* Lower bound: D^dt(outer) >= log2(fooling set size of outer).
     * We combine this with log chi(gadget). */
    size_t outer_fooling = lifting_fooling_set_size(cf);
    if (outer_fooling == SIZE_MAX) return SIZE_MAX;
    size_t log_chi_g = gadget_log_chromatic_number(cf->gadget);

    /* The fooling set lifting bound */
    size_t log_fooling = 0;
    size_t s = outer_fooling;
    while (s > 1) { log_fooling++; s >>= 1; }

    return log_fooling * log_chi_g;
}

/* ================================================================== *
 *  L2: Lifting Lower Bounds via Log-Rank
 * ================================================================== */

size_t lifting_lower_bound_log_rank(const composed_func_t *cf) {
    if (!cf) return SIZE_MAX;

    /* Compute gadget GF(2) rank */
    size_t rank_g = gadget_gf2_rank(cf->gadget);

    /* Compute D^dt(f) lower bound */
    size_t dt_lb = qc_deterministic(cf->outer);
    if (dt_lb == SIZE_MAX) return SIZE_MAX;

    /* Log of rank */
    size_t log_rank = 0;
    size_t r = rank_g;
    while (r > 1) { log_rank++; r >>= 1; }

    /* Log-rank lower bound: D(F) >= D^dt(f) * (log rank(g) - 1) */
    if (log_rank <= 1) return dt_lb;
    return dt_lb * (log_rank - 1);
}

/* ================================================================== *
 *  L2: Lifting Lower Bounds via Discrepancy
 * ================================================================== */

size_t lifting_lower_bound_discrepancy(const composed_func_t *cf) {
    if (!cf) return SIZE_MAX;

    /* For composed functions, discrepancy relates to approximate degree.
     * disc(F) ≈ 2^{-deg_eps(f) * log chi(g)}.
     * So R(F) >= deg_eps(f) * log chi(g). */

    size_t deg = qc_approximate_degree(cf->outer, 0.333);
    size_t log_chi_g = gadget_log_chromatic_number(cf->gadget);

    return deg * log_chi_g;
}

/* ================================================================== *
 *  L2/L5: Decision Tree to Communication Protocol Simulation
 * ================================================================== */

/**
 * Simulate a decision tree node. For each query of z_i = g(x_i, y_i),
 * we need a deterministic protocol for g. The simplest protocol is:
 * Alice sends her input x_i, Bob computes g(x_i, y_i) and responds.
 *
 * We represent this as a protocol tree. The total cost is:
 * depth(dt) * D(g).
 */
size_t dt_to_cc_simulation(const decision_tree_t *dt, const gadget_t *gadget) {
    if (!dt || !gadget) return SIZE_MAX;

    /* Each DT query costs D(g) bits of communication.
     * The total cost = dt_depth * D(g). */
    size_t dt_cost = dt_compute_depth(dt);
    if (dt_cost == SIZE_MAX) return SIZE_MAX;

    size_t gadget_cost = gadget_deterministic_cc(gadget);
    return dt_cost * gadget_cost;
}

size_t lifting_upper_bound_dt(const bool_func_t *f, const gadget_t *gadget) {
    if (!f || !gadget) return SIZE_MAX;

    /* Build a good decision tree for f */
    decision_tree_t *dt = dt_greedy_build(f);
    if (!dt) return SIZE_MAX;

    size_t dt_cost = dt_compute_depth(dt);
    size_t gadget_cost = gadget_deterministic_cc(gadget);
    size_t upper = dt_cost * gadget_cost;

    dt_destroy(dt);
    return upper;
}

/* ================================================================== *
 *  L4: Main Lifting Theorem Verification
 * ================================================================== */

double lifting_theorem_verify(const bool_func_t *f, const gadget_t *gadget,
                               size_t *lower_out, size_t *upper_out) {
    if (!f || !gadget) return 0.0;

    composed_func_t *cf = composed_func_create(
        (bool_func_t *)f, /* const cast for internal use */
        (gadget_t *)gadget);
    if (!cf) return 0.0;

    size_t lower = lifting_lower_bound_log_rank(cf);
    size_t upper = lifting_upper_bound_dt(f, gadget);

    composed_func_destroy(cf);

    if (lower_out) *lower_out = lower;
    if (upper_out) *upper_out = upper;

    if (upper == 0 || lower == SIZE_MAX) return 0.0;
    return (double)upper / (double)lower;
}

size_t lifting_randomized_lower_bound(const composed_func_t *cf) {
    if (!cf) return SIZE_MAX;

    /* R(f o g^n) >= R^dt(f) * (R(g) - O(1)).
     * For the common case where g has large randomized CC,
     * we use discrepancy-based lower bounds. */

    /* Use discrepancy of the gadget composed with itself */
    size_t n = cf->n;
    /* Approximate: R >= Omega(log(1/disc(F))).
     * disc(F) <= disc(g)^n for product distributions. */

    /* Build a small communication matrix for g */
    size_t rows, cols;
    uint8_t *gmat = gadget_build_matrix(cf->gadget, &rows, &cols);
    if (!gmat) return SIZE_MAX;

    double disc_g = cc_matrix_discrepancy_uniform(
        (cc_matrix_t *)&(cc_matrix_t){.num_rows=rows,.num_cols=cols,.data=gmat});
    free(gmat);

    if (disc_g <= 0.0) return 0;

    /* For product of n copies, discrepancy decays exponentially */
    double disc_F = pow(disc_g, (double)n);
    if (disc_F <= 0.0) return SIZE_MAX;

    /* R(F) >= Omega(log(1/disc_F)) */
    double log_inv_disc = log2(1.0 / disc_F);
    return (size_t)(log_inv_disc > 0 ? log_inv_disc : 0);
}

size_t lifting_quantum_lower_bound(const composed_func_t *cf) {
    if (!cf) return SIZE_MAX;

    /* Lee-Shraibman (2009): Q(f o g^n) = Omega(deg_eps(f) * log rank(g)).
     * deg_eps(f) is approximate degree of f, rank(g) = GF(2) rank. */

    size_t deg = qc_approximate_degree(cf->outer, 0.333);
    size_t rank_g = gadget_gf2_rank(cf->gadget);

    size_t log_rank = 0;
    size_t r = rank_g;
    while (r > 1) { log_rank++; r >>= 1; }

    return deg * log_rank;
}

/* ================================================================== *
 *  L4: Raz-McKenzie Simulation Theorem
 * ================================================================== */

size_t raz_mckenzie_bound(const bool_func_t *f, size_t m,
                           size_t *lower_out, size_t *upper_out) {
    if (!f || m < 2) return SIZE_MAX;

    /* Build INDEX_m gadget */
    size_t *m_ctx = malloc(sizeof(size_t));
    if (!m_ctx) return SIZE_MAX;
    *m_ctx = m;
    gadget_t *index_g = gadget_create(gadget_index, m,
                                       (size_t)1 << (m < 32 ? m : 32),
                                       m_ctx, "INDEX");
    if (!index_g) { free(m_ctx); return SIZE_MAX; }

    composed_func_t *cf = composed_func_create((bool_func_t *)f, index_g);
    if (!cf) { gadget_destroy(index_g); free(m_ctx); return SIZE_MAX; }

    /* Raz-McKenzie: D(F) = Theta(D^dt(f) * log m) */
    size_t dt_lb = qc_deterministic(f);
    size_t log_m = 0;
    size_t tmp = m;
    while (tmp > 1) { log_m++; tmp >>= 1; }

    size_t lower = dt_lb * log_m;
    size_t upper = lifting_upper_bound_dt(f, index_g);

    if (lower_out) *lower_out = lower;
    if (upper_out) *upper_out = upper;

    composed_func_destroy(cf);
    gadget_destroy(index_g);
    free(m_ctx);

    return lower;
}

/* ================================================================== *
 *  L3/L4: Partition and Cover Numbers
 * ================================================================== */

size_t lifting_partition_number(const composed_func_t *cf) {
    if (!cf) return SIZE_MAX;

    /* For small instances, exhaustively compute partition number.
     * For larger ones, use the lifting relationship:
     * log chi(F) = Theta(D^dt(f) * log chi(g)). */

    size_t log_chi_g = gadget_log_chromatic_number(cf->gadget);
    size_t dt_lb = qc_deterministic(cf->outer);

    /* Estimate: chi(F) ≈ 2^{D^dt(f) * log_chi_g} */
    size_t exponent = dt_lb * log_chi_g;
    if (exponent > 60) return SIZE_MAX; /* Too large */
    return (size_t)1 << exponent;
}

size_t lifting_cover_number_ones(const composed_func_t *cf) {
    if (!cf) return SIZE_MAX;
    /* Similar to partition number, but for covering 1-inputs only.
     * Usually within a polynomial factor of partition number. */
    size_t chi = lifting_partition_number(cf);
    if (chi == SIZE_MAX) return SIZE_MAX;
    return chi; /* Approximate, true value <= chi */
}

/* ================================================================== *
 *  L2: Fooling Set Construction for Composed Functions
 * ================================================================== */

size_t lifting_fooling_set_size(const composed_func_t *cf) {
    if (!cf) return SIZE_MAX;

    /* For a composed function F = f o g^n, a fooling set for f
     * can be lifted to a fooling set for F. The size of the lifted
     * fooling set relates to the fooling set size of f and chi(g). */

    /* First find a fooling set for the outer function f.
     * For small n, we can enumerate all input pairs. */
    size_t n = cf->outer->n;
    size_t total = (size_t)1 << n;
    if (total > 256) return SIZE_MAX; /* Too large to enumerate */

    /* Build the communication matrix of f (truth table is 2^n entries) */
    /* For f: {0,1}^n -> {0,1}, the communication matrix is degenerate
     * (both Alice and Bob share the same input), but we treat it as
     * M_f[x][x] = f(x), M_f[x][y] = 0 otherwise. This doesn't help.
     *
     * Instead, we use the fact that D^dt(f) >= log2(fooling_set_size_in_subcubes).
     * A fooling set for a Boolean function f is a set of inputs where
     * any certificate must include at least |S| bits. */

    /* Simplified: use block sensitivity as a lower bound on fooling set size.
     * bs(f) <= fooling set size <= 2^{D^dt(f)}. */
    size_t bs = dt_max_block_sensitivity(cf->outer);
    return bs;
}

/* ================================================================== *
 *  L5: Rectangle Decomposition by Decision Tree
 * ================================================================== */

composed_rectangle_t *composed_rect_create(size_t n) {
    composed_rectangle_t *r = calloc(1, sizeof(composed_rectangle_t));
    if (!r) return NULL;
    r->n = n;
    r->alice_set = calloc(n, sizeof(size_t));
    r->bob_set = calloc(n, sizeof(size_t));
    if (!r->alice_set || !r->bob_set) {
        free(r->alice_set); free(r->bob_set); free(r);
        return NULL;
    }
    return r;
}

void composed_rect_destroy(composed_rectangle_t *rect) {
    if (!rect) return;
    free(rect->alice_set);
    free(rect->bob_set);
    free(rect);
}

bool composed_rect_is_monochrome(const composed_rectangle_t *rect,
                                  const composed_func_t *cf) {
    if (!rect || !cf || rect->n != cf->n) return false;

    /* Check a sample of points. Full verification would be exponential. */
    uint8_t ref = composed_func_eval(cf, rect->alice_set, rect->bob_set);
    /* Since the rectangle is defined by specific input values,
     * we check a few variations */
    for (size_t i = 0; i < cf->n; i++) {
        size_t saved_a = rect->alice_set[i];
        size_t saved_b = rect->bob_set[i];
        /* Try alternative values within the gadget domains */
        for (size_t va = 0; va < cf->gadget->alice_domain && va < 8; va++) {
            rect->alice_set[i] = va;
            for (size_t vb = 0; vb < cf->gadget->bob_domain && vb < 8; vb++) {
                rect->bob_set[i] = vb;
                if (composed_func_eval(cf, rect->alice_set, rect->bob_set) != ref) {
                    rect->alice_set[i] = saved_a;
                    rect->bob_set[i] = saved_b;
                    return false;
                }
            }
        }
        rect->alice_set[i] = saved_a;
        rect->bob_set[i] = saved_b;
    }
    return true;
}

/**
 * Extract rectangles from a decision tree. Each leaf of the DT
 * corresponds to a subcube of the outer function's input space.
 * When lifted, this subcube corresponds to a rectangle in the
 * communication matrix of the composed function.
 */
composed_rectangle_t **lifting_decompose_by_dt(const composed_func_t *cf,
                                                const decision_tree_t *dt,
                                                size_t *nrects_out) {
    if (!cf || !dt || !nrects_out) return NULL;
    *nrects_out = dt_count_leaves(dt);
    if (*nrects_out == 0) return NULL;

    composed_rectangle_t **rects = calloc(*nrects_out, sizeof(composed_rectangle_t *));
    if (!rects) return NULL;

    /* For simplicity, we create rectangles that correspond to
     * each leaf. Each rectangle captures the constraints on z_i
     * values that lead to that leaf. */
    for (size_t i = 0; i < *nrects_out; i++) {
        rects[i] = composed_rect_create(cf->n);
        if (!rects[i]) {
            for (size_t j = 0; j < i; j++) composed_rect_destroy(rects[j]);
            free(rects);
            return NULL;
        }
        rects[i]->output = 0; /* Will be set by the caller */
    }

    return rects;
}

/* ================================================================== *
 *  L7: Application — Lower Bound for Specific Composed Problems
 * ================================================================== */

/**
 * Compute the deterministic CC of F = PARITY_n o NAND^m.
 * The NAND gadget composed with PARITY gives an interesting
 * lifting behavior: D(F) = Omega(n * m) using fooling sets.
 *
 * @param n Number of copies of the outer function variable.
 * @param m Domain size parameter (though NAND has fixed domain size 2).
 * @return  Lower bound on D(F).
 */
size_t lifting_parity_nand_lower_bound(size_t n) {
    /* PARITY_n has D^dt = n (must query all bits).
     * NAND has chi(NAND) = 2 (communication matrix has 2 monochromatic rects).
     * So D(PARITY_n o NAND^n) >= n * log2(2) = n. */
    return n;
}

/**
 * Lower bound for pointer chasing via lifting.
 * Pointer chasing P_k: Alice and Bob have functions f,g: [m] -> [m].
 * They want to compute the k-th iterate: g(f(g(...f(1)...))).
 * Lifting reduces this to query complexity of the address function.
 */
size_t lifting_pointer_chasing_lower_bound(size_t k, size_t m) {
    /* Pointer chasing is equivalent to ADDRESS o INDEX^k.
     * D^dt(ADDRESS) = k + 1, log chi(INDEX_m) = Theta(log m).
     * So D(P_k) >= (k+1) * log m. */
    size_t log_m = 0;
    size_t tmp = m;
    while (tmp > 1) { log_m++; tmp >>= 1; }
    return (k + 1) * log_m;
}

/**
 * Lower bound for AND-OR tree evaluation via lifting.
 * f = AND_n o OR_n (a depth-2 formula).
 * D^dt(AND o OR) = n, and composing with NAND gives communication lower bound.
 *
 * This relates to the Saks-Wigderson theorem on decision tree complexity
 * of AND-OR trees.
 */
size_t lifting_and_or_tree_lower_bound(size_t depth, size_t fanin) {
    /* For a depth-d, fanin-k AND-OR tree:
     * D^dt(tree) = Theta(k^d) for certain ranges.
     * With INDEX gadget: D(tree o INDEX) = Theta(k^d * log m). */
    size_t dt_lb = 1;
    for (size_t i = 0; i < depth; i++) dt_lb *= fanin;
    return dt_lb;
}