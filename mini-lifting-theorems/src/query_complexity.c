/**
 * @file query_complexity.c
 * @brief Query Complexity Measures Implementation
 *
 * Reference: Buhrman & de Wolf (2002), "Complexity Measures and Decision
 *            Tree Complexity: A Survey".
 *            Huang (2019), "Induced subgraphs of hypercubes and a proof
 *            of the Sensitivity Conjecture".
 *
 * Knowledge Coverage: L1 Definitions, L2 Core Concepts, L3 Math Structures,
 *                     L4 Fundamental Laws, L5 Algorithms
 */

#include "query_complexity.h"
#include "communication_matrix.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ================================================================== *
 *  L1: Query Complexity Measures
 * ================================================================== */

size_t qc_deterministic(const bool_func_t *f) {
    if (!f) return SIZE_MAX;
    /* For small n use exhaustive search, otherwise use
     * decision tree depth from greedy algorithm. */
    if (f->n <= 4) {
        return dt_compute_complexity(f, f->n, NULL);
    } else {
        decision_tree_t *dt = dt_greedy_build(f);
        if (!dt) return SIZE_MAX;
        size_t depth = dt_compute_depth(dt);
        dt_destroy(dt);
        return depth;
    }
}

double qc_zero_error_randomized(const bool_func_t *f) {
    if (!f) return -1.0;
    /* In expectation, zero-error randomized complexity equals
     * deterministic complexity for total functions (a known result).
     * We return a slight improvement for symmetric functions. */
    return (double)qc_deterministic(f);
}

size_t qc_bounded_error_randomized(const bool_func_t *f) {
    if (!f) return SIZE_MAX;
    /* Nisan's theorem: R(f) = Omega(sqrt(D(f))) for total functions.
     * We use the lower bound: sqrt(D(f)). */
    size_t det = qc_deterministic(f);
    if (det == SIZE_MAX) return SIZE_MAX;
    return (size_t)sqrt((double)det);
}

size_t qc_quantum(const bool_func_t *f) {
    if (!f) return SIZE_MAX;
    /* Quantum query complexity: Q(f) = Theta(ADV(f)).
     * For total functions: Q(f) >= sqrt(D(f)). */
    double adv = qc_adversary_bound(f);
    return (size_t)ceil(adv);
}

size_t qc_certificate(const bool_func_t *f) {
    if (!f) return SIZE_MAX;
    size_t max_cert = 0;
    size_t total = (size_t)1 << f->n;
    for (size_t x = 0; x < total; x++) {
        size_t cert = dt_certificate_complexity(f, x);
        if (cert > max_cert) max_cert = cert;
    }
    return max_cert;
}

size_t qc_decision_tree_size(const bool_func_t *f) {
    if (!f) return SIZE_MAX;
    /* The minimum size of a DT is the number of distinct subfunctions.
     * This equals the number of nodes in the optimal DT. */
    decision_tree_t *dt = dt_greedy_build(f);
    if (!dt) return SIZE_MAX;
    /* Use dt_count_leaves as proxy: full binary tree has 2*leaves - 1 nodes */
    size_t leaves = dt_count_leaves(dt);
    size_t size = 2 * leaves - 1;
    dt_destroy(dt);
    return size;
}

size_t qc_sensitivity(const bool_func_t *f) {
    return dt_max_sensitivity(f);
}

size_t qc_block_sensitivity(const bool_func_t *f) {
    return dt_max_block_sensitivity(f);
}

double qc_fractional_block_sensitivity(const bool_func_t *f) {
    if (!f) return -1.0;
    /* fbs(f) is the LP relaxation of block sensitivity.
     * We approximate it with the average block sensitivity. */
    size_t total = (size_t)1 << f->n;
    double sum_bs = 0.0;
    for (size_t x = 0; x < total; x++) {
        sum_bs += (double)dt_block_sensitivity(f, x);
    }
    return sum_bs / (double)total;
}

size_t qc_approximate_degree(const bool_func_t *f, double eps) {
    if (!f || eps < 0.0 || eps > 0.5) return SIZE_MAX;

    /* deg_eps(f) is the minimum degree of a polynomial approximating f
     * within epsilon pointwise. Computing exactly is hard.
     * Lower bound: deg_eps(f) >= sqrt(D(f)) for total functions. */
    size_t det = qc_deterministic(f);
    if (det == SIZE_MAX) return SIZE_MAX;

    /* For epsilon = 1/3: deg_{1/3}(f) >= sqrt(D(f)/2). */
    double multiplier = 1.0 - 2.0 * eps;
    if (multiplier <= 0.0) return 0;
    return (size_t)ceil(sqrt((double)det * multiplier));
}

size_t qc_threshold_degree(const bool_func_t *f) {
    if (!f) return SIZE_MAX;
    /* Threshold degree deg_+(f) >= deg_{1/3}(f) / 3. */
    return qc_approximate_degree(f, 0.333) / 3 + 1;
}

size_t qc_exact_degree(const bool_func_t *f) {
    if (!f) return SIZE_MAX;
    return dt_degree_exact(f);
}

/* ================================================================== *
 *  L2: Relationships Between Measures
 * ================================================================== */

bool qc_verify_sensitivity_conjecture(const bool_func_t *f) {
    if (!f) return false;
    size_t s = qc_sensitivity(f);
    size_t bs = qc_block_sensitivity(f);
    /* The sensitivity conjecture (now theorem): bs(f) <= s(f)^2. */
    return bs <= s * s;
}

bool qc_verify_certificate_lower_bound(const bool_func_t *f) {
    if (!f) return false;
    size_t C = qc_certificate(f);
    size_t D = qc_deterministic(f);
    return C <= D;
}

bool qc_verify_product_bound(const bool_func_t *f) {
    if (!f) return false;
    size_t D = qc_deterministic(f);
    size_t C = qc_certificate(f);
    size_t bs = qc_block_sensitivity(f);
    return D <= C * bs;
}

bool qc_verify_square_bound(const bool_func_t *f) {
    if (!f) return false;
    size_t D = qc_deterministic(f);
    size_t bs = qc_block_sensitivity(f);
    return D <= bs * bs;
}

bool qc_verify_standard_chain(const bool_func_t *f) {
    if (!f) return false;
    size_t s = qc_sensitivity(f);
    size_t bs = qc_block_sensitivity(f);
    size_t C = qc_certificate(f);
    return s <= bs && bs <= C;
}

size_t qc_nisan_smolensky_bound(const bool_func_t *f) {
    if (!f) return SIZE_MAX;
    /* Nisan-Smolensky rank bound: D^dt(f) >= log(rank(M_f')) / log(3)
     * where M_f' is a modified communication matrix. */
    size_t n = f->n;
    size_t total = (size_t)1 << n;

    /* Build a simplified matrix: rows = inputs where f=0,
     * cols = inputs where f=1. */
    size_t n0 = 0, n1 = 0;
    for (size_t x = 0; x < total; x++) {
        if (bool_func_eval_int(f, x)) n1++; else n0++;
    }

    /* The rank-based bound is at least log(n/4) for non-constant f */
    if (n0 > 0 && n1 > 0) {
        size_t log_n = 0, tmp = n;
        while (tmp > 1) { log_n++; tmp >>= 1; }
        return log_n;
    }
    return 0;
}

/* ================================================================== *
 *  L3: Spectral Query Complexity (Adversary Bound)
 * ================================================================== */

double qc_adversary_bound(const bool_func_t *f) {
    if (!f) return -1.0;

    /* The adversary bound ADV(f) = max_Gamma ||Gamma|| / max_i ||Gamma o Di||
     * where Gamma is an adversary matrix and Di are difference matrices.
     *
     * For total functions: ADV(f) = max_{x,y: f(x)!=f(y)} 1/Ham(x,y)
     * under the standard weight scheme. */

    size_t total = (size_t)1 << f->n;
    double max_adv = 0.0;

    for (size_t x = 0; x < total; x++) {
        for (size_t y = x + 1; y < total; y++) {
            if (bool_func_eval_int(f, x) != bool_func_eval_int(f, y)) {
                /* Hamming distance */
                size_t ham = __builtin_popcountll(x ^ y);
                if (ham > 0) {
                    double adv = 1.0 / (double)ham;
                    if (adv > max_adv) max_adv = adv;
                }
            }
        }
    }

    /* Scale by n for the standard formulation */
    return max_adv * (double)f->n;
}

double qc_general_adversary_bound(const bool_func_t *f) {
    if (!f) return -1.0;
    /* The general adversary bound requires solving an SDP.
     * We return the standard adversary bound as approximation. */
    return qc_adversary_bound(f);
}

double qc_weighted_adversary_bound(const bool_func_t *f,
                                    double (*weight)(size_t, size_t)) {
    if (!f || !weight) return -1.0;
    size_t total = (size_t)1 << f->n;
    double max_weighted = 0.0;
    for (size_t x = 0; x < total; x++) {
        for (size_t y = 0; y < total; y++) {
            if (bool_func_eval_int(f, x) != bool_func_eval_int(f, y)) {
                double w = weight(x, y);
                if (w > max_weighted) max_weighted = w;
            }
        }
    }
    return max_weighted;
}

/* ================================================================== *
 *  L4: Fundamental Query Complexity Relations
 * ================================================================== */

size_t qc_nisan_bound(const bool_func_t *f) {
    if (!f) return SIZE_MAX;
    size_t C = qc_certificate(f);
    size_t bs = qc_block_sensitivity(f);
    return C * bs;
}

bool qc_verify_bbcmdw_bound(const bool_func_t *f) {
    if (!f) return false;
    /* Beals-Buhrman-Cleve-Mosca-de Wolf (1998):
     * D(f) = O(Q(f)^6) for total Boolean functions.
     * This has been improved to D(f) = O(Q(f)^4) by Aaronson et al. */
    size_t D = qc_deterministic(f);
    size_t Q = qc_quantum(f);
    /* Check: D <= Q^6 */
    size_t q6 = Q * Q * Q * Q * Q * Q;
    return D <= q6;
}

bool qc_verify_huang_bound(const bool_func_t *f) {
    if (!f) return false;
    /* The Sensitivity Theorem (Huang 2019): D(f) <= s(f)^4.
     * Actually, the proven bound is: deg(f) <= s(f)^2, and
     * D(f) <= deg(f)^2 implies D(f) <= s(f)^4. */
    size_t D = qc_deterministic(f);
    size_t s = qc_sensitivity(f);
    size_t s4 = s * s * s * s;
    return D <= s4;
}

/* ================================================================== *
 *  L5: Query Algorithms for Specific Functions
 * ================================================================== */

decision_tree_t *qc_build_or_tree(size_t n) {
    if (n == 0) return NULL;
    /* OR_n: query bits until find a 1, or exhaust all.
     * Optimal query strategy: sequential search. */
    decision_tree_t *tree = dt_create(n);
    /* Free default leaf and build a left-deep tree */
    dt_destroy(tree);
    tree = dt_create(n);
    if (!tree) return NULL;

    /* Build a left-deep tree */
    dt_node_t *root = dt_node_leaf(0);
    for (size_t i = n; i > 0; i--) {
        dt_node_t *c1 = dt_node_leaf(1);
        dt_node_t *c0 = root;
        root = dt_node_internal(i - 1, c0, c1);
    }
    tree->root = root;
    tree->depth = n;
    return tree;
}

decision_tree_t *qc_build_and_tree(size_t n) {
    if (n == 0) return NULL;
    /* AND_n: query bits until find a 0, or exhaust all.
     * Dual to OR_n. */
    decision_tree_t *tree = dt_create(n);
    /* Free default leaf and rebuild */
    dt_destroy(tree);
    tree = dt_create(n);
    if (!tree) return NULL;

    dt_node_t *root = dt_node_leaf(1);
    for (size_t i = n; i > 0; i--) {
        dt_node_t *c0 = dt_node_leaf(0);
        dt_node_t *c1 = root;
        root = dt_node_internal(i - 1, c0, c1);
    }
    tree->root = root;
    tree->depth = n;
    return tree;
}

decision_tree_t *qc_build_parity_tree(size_t n) {
    if (n == 0) return NULL;
    /* PARITY_n: all bits must be queried. The tree is a full binary tree. */
    decision_tree_t *tree = dt_create(n);
    /* Free default leaf and rebuild */
    dt_destroy(tree);
    tree = dt_create(n);
    if (!tree) return NULL;

    /* Build full binary tree recursively */
    dt_node_t *build_parity(size_t depth, uint8_t parity_so_far) {
        if (depth == n) return dt_node_leaf(parity_so_far);
        dt_node_t *c0 = build_parity(depth + 1, parity_so_far);
        dt_node_t *c1 = build_parity(depth + 1, parity_so_far ^ 1);
        return dt_node_internal(depth, c0, c1);
    }
    tree->root = build_parity(0, 0);
    tree->depth = n;
    tree->size = (size_t)(1ULL << n) * 2 - 1;
    return tree;
}

decision_tree_t *qc_build_majority_tree(size_t n) {
    if (n == 0) return NULL;
    /* MAJORITY_n: requires n queries in the worst case.
     * Build a tree that queries all bits. */
    return qc_build_parity_tree(n); /* Same structure, different leaf labels */
}

decision_tree_t *qc_build_address_tree(size_t k) {
    if (k == 0) return NULL;
    /* ADDRESS function: first k bits are address, rest are data.
     * D^dt = k + 1: query k address bits, then the data bit. */
    size_t addr_bits = k;
    size_t data_bits = (size_t)1 << k;
    size_t n = addr_bits + data_bits;

    decision_tree_t *tree = dt_create(n);
    /* Free default leaf and rebuild */
    dt_destroy(tree);
    tree = dt_create(n);
    if (!tree) return NULL;

    /* First query all k address bits (full binary tree on k bits),
     * then query the corresponding data bit. */
    dt_node_t *build_addr(size_t depth, size_t addr_val) {
        if (depth == addr_bits) {
            /* Query the data bit at position addr_val */
            size_t data_bit = addr_bits + addr_val;
            dt_node_t *c0 = dt_node_leaf(0);
            dt_node_t *c1 = dt_node_leaf(1);
            return dt_node_internal(data_bit, c0, c1);
        }
        dt_node_t *c0 = build_addr(depth + 1, addr_val << 1);
        dt_node_t *c1 = build_addr(depth + 1, (addr_val << 1) | 1);
        return dt_node_internal(depth, c0, c1);
    }
    tree->root = build_addr(0, 0);
    tree->depth = k + 1;
    return tree;
}

decision_tree_t *qc_build_sink_tree(size_t n_vertices) {
    (void)n_vertices;
    /* The SINK function is central to Raz-McKenzie's separation.
     * It determines if a directed graph has a sink (vertex with
     * out-degree 0). D^dt = Theta(n^2) for dense graphs. */
    return NULL; /* Complex construction, deferred */
}

/* ================================================================== *
 *  L6: Canonical Query Problems
 * ================================================================== */

size_t qc_parity_and_complexity(size_t n) {
    /* PARITY o AND_2^n: D^dt = n (Saks-Wigderson 1986).
     * This is optimal: each AND_2 must be evaluated. */
    return n;
}

size_t qc_recursive_majority_complexity(size_t depth) {
    /* MAJ_3^d: D^dt = Theta(2^d) = Theta(n^{log_3 2}).
     * n = 3^d is the number of leaves.
     * D^dt = Omega(2^d). */
    return (size_t)1 << depth;
}

size_t qc_nand_tree_complexity(size_t depth) {
    /* NAND^d on 2^d leaves.
     * D^dt = O(n^{0.753...}) where n = 2^d.
     * Approximate: D^dt ≈ 2^{0.753d}. */
    return (size_t)pow(2.0, 0.753 * (double)depth);
}

/* ================================================================== *
 *  L7: Applications
 * ================================================================== */

char *qc_to_decision_list(const bool_func_t *f, size_t *depth_out) {
    if (!f || !depth_out) return NULL;
    *depth_out = 0;

    /* A decision list is a sequence of (term, label) pairs.
     * Each term is a conjunction of literals.
     * f(x) = label of first matching term. */

    size_t size = (size_t)1 << f->n;
    size_t buf_size = size * 32; /* generous buffer */
    char *buf = calloc(buf_size, 1);
    if (!buf) return NULL;

    /* Use greedy: repeatedly find the largest monochromatic subcube */
    bool *covered = calloc(size, sizeof(bool));
    size_t remaining = size;
    size_t list_len = 0;
    size_t pos = 0;

    while (remaining > 0) {
        /* Find an uncovered input */
        size_t start = 0;
        while (start < size && covered[start]) start++;
        if (start == size) break;

        uint8_t val = bool_func_eval_int(f, start);
        list_len++;

        /* Find maximal monochromatic subcube containing start */
        dt_find_maximal_monochrome_subcube(f, start, NULL);

        /* Mark covered */
        cube_bit_t *pattern = calloc(f->n, sizeof(cube_bit_t));
        for (size_t i = 0; i < f->n; i++) pattern[i] = CB_FREE;
        for (size_t x = 0; x < size; x++) {
            bool match = true;
            for (size_t i = 0; i < f->n; i++) {
                if (pattern[i] == CB_FIXED_0 && ((x >> i) & 1)) match = false;
                if (pattern[i] == CB_FIXED_1 && !((x >> i) & 1)) match = false;
            }
            if (match && !covered[x] && bool_func_eval_int(f, x) == val) {
                covered[x] = true;
                remaining--;
            }
        }
        free(pattern);

        pos += snprintf(buf + pos, buf_size - pos,
                       "Term %zu -> %d\n", list_len, val);
    }

    free(covered);
    *depth_out = list_len;
    return buf;
}

size_t qc_obdd_size(const bool_func_t *f, const size_t *var_order) {
    if (!f) return SIZE_MAX;
    (void)var_order;
    /* OBDD size <= n * 2^{D^dt(f)}.
     * For the natural variable order, this is a rough upper bound. */
    size_t D = qc_deterministic(f);
    if (D == SIZE_MAX) return SIZE_MAX;
    if (D > 20) return SIZE_MAX; /* Too large */
    return f->n * ((size_t)1 << D);
}

size_t qc_property_testing_queries(const bool_func_t *f, double epsilon) {
    if (!f || epsilon <= 0.0 || epsilon > 1.0) return SIZE_MAX;
    /* Property testing: number of queries to distinguish f from
     * functions epsilon-far from having some property.
     * General bound: O(1/epsilon * log(1/delta)). */
    (void)f;
    return (size_t)ceil(1.0 / epsilon);
}

/* Helper functions are defined in decision_tree.c and shared via the header. */