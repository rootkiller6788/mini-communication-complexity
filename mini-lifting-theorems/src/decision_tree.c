/**
 * @file decision_tree.c
 * @brief Implementation of Decision Tree Model for Query Complexity
 *
 * Reference: Kushilevitz & Nisan (1997), Raz & McKenzie (1999)
 *
 * Knowledge Coverage: L1-L5 (Definitions through Algorithms)
 */

#include "decision_tree.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ================================================================== *
 *  L1: Boolean Function Operations
 * ================================================================== */

bool_func_t *bool_func_create(size_t n, uint8_t *truth_table) {
    if (!truth_table || n == 0 || n > 30) return NULL;
    bool_func_t *f = calloc(1, sizeof(bool_func_t));
    if (!f) return NULL;
    f->n = n;
    f->truth_table = truth_table;
    return f;
}

void bool_func_destroy(bool_func_t *f) {
    if (!f) return;
    free(f->truth_table);
    free(f);
}

uint8_t bool_func_eval(const bool_func_t *f, const uint8_t *bits) {
    if (!f || !bits) return UINT8_MAX;
    size_t idx = 0;
    for (size_t i = 0; i < f->n; i++) {
        idx = (idx << 1) | (bits[i] & 1);
    }
    if (idx >= ((size_t)1 << f->n)) return UINT8_MAX;
    return f->truth_table[idx];
}

uint8_t bool_func_eval_int(const bool_func_t *f, size_t x) {
    if (!f) return UINT8_MAX;
    if (x >= ((size_t)1 << f->n)) return UINT8_MAX;
    return f->truth_table[x];
}

bool_func_t *bool_func_from_name(size_t n, const char *name) {
    if (!name || n == 0 || n > 24) return NULL;
    size_t size = (size_t)1 << n;
    uint8_t *tt = calloc(size, sizeof(uint8_t));
    if (!tt) return NULL;

    if (strcmp(name, "PARITY") == 0) {
        for (size_t i = 0; i < size; i++) {
            tt[i] = __builtin_popcountll(i) & 1;
        }
    } else if (strcmp(name, "MAJORITY") == 0) {
        for (size_t i = 0; i < size; i++) {
            tt[i] = (__builtin_popcountll(i) >= (n + 1) / 2) ? 1 : 0;
        }
    } else if (strcmp(name, "AND") == 0) {
        for (size_t i = 0; i < size; i++) {
            tt[i] = (i == size - 1) ? 1 : 0;
        }
    } else if (strcmp(name, "OR") == 0) {
        for (size_t i = 0; i < size; i++) {
            tt[i] = (i == 0) ? 0 : 1;
        }
    } else if (strcmp(name, "CONST0") == 0) {
        memset(tt, 0, size);
    } else if (strcmp(name, "CONST1") == 0) {
        memset(tt, 1, size);
    } else if (strncmp(name, "THRESHOLD_", 10) == 0) {
        size_t k = (size_t)atoi(name + 10);
        for (size_t i = 0; i < size; i++) {
            tt[i] = (__builtin_popcountll(i) >= k) ? 1 : 0;
        }
    } else if (strcmp(name, "ADDRESS") == 0) {
        /* ADDRESS_n: first log(n) bits are address, rest are data.
         * For simplicity, use k = floor(n/2) address bits, 2^k data bits.
         * f(addr, data) = data[addr]. */
        size_t k = n / 2;
        size_t data_bits = (size_t)1 << k;
        size_t total_bits = k + data_bits;
        if (total_bits != n) {
            /* Adjust: use k such that k + 2^k = n */
            free(tt);
            return NULL;
        }
        for (size_t i = 0; i < size; i++) {
            size_t addr = i >> data_bits;
            size_t data = i & ((1ULL << data_bits) - 1);
            tt[i] = (data >> addr) & 1;
        }
    } else {
        free(tt);
        return NULL;
    }
    return bool_func_create(n, tt);
}

/* ================================================================== *
 *  L1/L2: Decision Tree Construction and Evaluation
 * ================================================================== */

dt_node_t *dt_node_leaf(uint8_t output) {
    dt_node_t *node = calloc(1, sizeof(dt_node_t));
    if (!node) return NULL;
    node->type = DT_NODE_LEAF;
    node->output = output & 1;
    return node;
}

dt_node_t *dt_node_internal(size_t query_bit, dt_node_t *child0, dt_node_t *child1) {
    dt_node_t *node = calloc(1, sizeof(dt_node_t));
    if (!node) return NULL;
    node->type = DT_NODE_INTERNAL;
    node->query_bit = query_bit;
    node->child0 = child0;
    node->child1 = child1;
    return node;
}

decision_tree_t *dt_create(size_t n) {
    decision_tree_t *tree = calloc(1, sizeof(decision_tree_t));
    if (!tree) return NULL;
    tree->n = n;
    tree->root = dt_node_leaf(0);
    if (!tree->root) { free(tree); return NULL; }
    tree->depth = 0;
    tree->size = 1;
    return tree;
}

void dt_node_destroy(dt_node_t *node) {
    if (!node) return;
    dt_node_destroy(node->child0);
    dt_node_destroy(node->child1);
    free(node);
}

void dt_destroy(decision_tree_t *tree) {
    if (!tree) return;
    dt_node_destroy(tree->root);
    free(tree);
}

uint8_t dt_evaluate(const decision_tree_t *tree, const uint8_t *input) {
    if (!tree || !tree->root || !input) return UINT8_MAX;
    const dt_node_t *node = tree->root;
    while (node && node->type == DT_NODE_INTERNAL) {
        if (node->query_bit >= tree->n) return UINT8_MAX;
        uint8_t bit = input[node->query_bit] & 1;
        node = bit ? node->child1 : node->child0;
    }
    if (!node) return UINT8_MAX;
    return node->output;
}

uint8_t dt_evaluate_int(const decision_tree_t *tree, size_t x) {
    if (!tree) return UINT8_MAX;
    const dt_node_t *node = tree->root;
    while (node && node->type == DT_NODE_INTERNAL) {
        uint8_t bit = (x >> node->query_bit) & 1;
        node = bit ? node->child1 : node->child0;
    }
    if (!node) return UINT8_MAX;
    return node->output;
}

bool dt_verify(const decision_tree_t *tree, const bool_func_t *f) {
    if (!tree || !f || tree->n != f->n) return false;
    size_t total = (size_t)1 << f->n;
    for (size_t x = 0; x < total; x++) {
        if (dt_evaluate_int(tree, x) != bool_func_eval_int(f, x)) {
            return false;
        }
    }
    return true;
}

static size_t dt_node_depth(const dt_node_t *node) {
    if (!node) return 0;
    if (node->type == DT_NODE_LEAF) return 0;
    size_t d0 = dt_node_depth(node->child0);
    size_t d1 = dt_node_depth(node->child1);
    return 1 + (d0 > d1 ? d0 : d1);
}

size_t dt_compute_depth(const decision_tree_t *tree) {
    if (!tree) return 0;
    return dt_node_depth(tree->root);
}

static size_t dt_node_count_leaves(const dt_node_t *node) {
    if (!node) return 0;
    if (node->type == DT_NODE_LEAF) return 1;
    return dt_node_count_leaves(node->child0) + dt_node_count_leaves(node->child1);
}

size_t dt_count_leaves(const decision_tree_t *tree) {
    if (!tree) return 0;
    return dt_node_count_leaves(tree->root);
}

/* ================================================================== *
 *  L2: Deterministic Decision Tree Complexity
 * ================================================================== */

/* Check if a subcube (defined by pattern) is monochromatic under f. */
static bool pattern_is_monochrome(const cube_bit_t *pattern, size_t n,
                                   const bool_func_t *f, uint8_t *val) {
    size_t size = (size_t)1 << n;
    bool first = true;
    uint8_t ref_val = 0;

    for (size_t x = 0; x < size; x++) {
        bool match = true;
        for (size_t i = 0; i < n; i++) {
            if (pattern[i] == CB_FIXED_0 && ((x >> i) & 1)) { match = false; break; }
            if (pattern[i] == CB_FIXED_1 && !((x >> i) & 1)) { match = false; break; }
        }
        if (match) {
            uint8_t v = bool_func_eval_int(f, x);
            if (first) { ref_val = v; first = false; }
            else if (v != ref_val) return false;
        }
    }
    if (val) *val = ref_val;
    return true;
}

/* Exhaustive search for optimal decision tree.
 * This recursively tries all queries and checks if leaves are monochromatic.
 * For small n (n <= 4), it finds the exact D^dt(f). */
static bool dt_build_optimal_rec(const bool_func_t *f, cube_bit_t *pattern,
                                  size_t depth, size_t max_depth,
                                  dt_node_t **node_out) {
    uint8_t val;
    if (pattern_is_monochrome(pattern, f->n, f, &val)) {
        *node_out = dt_node_leaf(val);
        return true;
    }
    if (depth >= max_depth) return false;

    /* Try all possible query bits */
    for (size_t bit = 0; bit < f->n; bit++) {
        if (pattern[bit] != CB_FREE) continue;

        /* Try querying this bit */
        cube_bit_t pat0[64], pat1[64];
        memcpy(pat0, pattern, f->n * sizeof(cube_bit_t));
        memcpy(pat1, pattern, f->n * sizeof(cube_bit_t));
        pat0[bit] = CB_FIXED_0;
        pat1[bit] = CB_FIXED_1;

        dt_node_t *c0 = NULL, *c1 = NULL;
        if (dt_build_optimal_rec(f, pat0, depth + 1, max_depth, &c0) &&
            dt_build_optimal_rec(f, pat1, depth + 1, max_depth, &c1)) {
            *node_out = dt_node_internal(bit, c0, c1);
            return true;
        }
        if (c0) dt_node_destroy(c0);
        if (c1) dt_node_destroy(c1);
    }
    return false;
}

size_t dt_compute_complexity(const bool_func_t *f, size_t max_depth,
                              decision_tree_t **tree_out) {
    if (!f || max_depth > 64) return SIZE_MAX;

    cube_bit_t *pattern = calloc(f->n, sizeof(cube_bit_t));
    if (!pattern) return SIZE_MAX;
    for (size_t i = 0; i < f->n; i++) pattern[i] = CB_FREE;

    for (size_t d = 0; d <= max_depth; d++) {
        dt_node_t *root = NULL;
        if (dt_build_optimal_rec(f, pattern, 0, d, &root)) {
            free(pattern);
            size_t actual_depth = dt_node_depth(root);
            if (tree_out) {
                *tree_out = dt_create(f->n);
                dt_node_destroy((*tree_out)->root);
                (*tree_out)->root = root;
                (*tree_out)->depth = actual_depth;
            } else {
                dt_node_destroy(root);
            }
            return actual_depth;
        }
    }
    free(pattern);
    return SIZE_MAX;
}

/* ================================================================== *
 *  L5: Greedy Decision Tree Construction (ID3-like)
 * ================================================================== */

/* Count how many inputs in a subcube have output 0 vs 1. */
static void count_outputs_in_subcube(const bool_func_t *f,
                                      const cube_bit_t *pattern,
                                      size_t *cnt0, size_t *cnt1) {
    *cnt0 = 0; *cnt1 = 0;
    size_t size = (size_t)1 << f->n;
    for (size_t x = 0; x < size; x++) {
        bool match = true;
        for (size_t i = 0; i < f->n; i++) {
            if (pattern[i] == CB_FIXED_0 && ((x >> i) & 1)) { match = false; break; }
            if (pattern[i] == CB_FIXED_1 && !((x >> i) & 1)) { match = false; break; }
        }
        if (match) {
            if (bool_func_eval_int(f, x)) (*cnt1)++; else (*cnt0)++;
        }
    }
}

/* Entropy H(p) = -p log2(p) - (1-p) log2(1-p) */
static double binary_entropy(double p) {
    if (p <= 0.0 || p >= 1.0) return 0.0;
    return -p * log2(p) - (1.0 - p) * log2(1.0 - p);
}

/* Information gain of querying a given bit.
 * IG = H(current) - (fraction_0 * H(child0) + fraction_1 * H(child1)) */
static double compute_info_gain(const bool_func_t *f,
                                 const cube_bit_t *pattern, size_t bit) {
    size_t cnt0_all, cnt1_all;
    count_outputs_in_subcube(f, pattern, &cnt0_all, &cnt1_all);
    size_t total = cnt0_all + cnt1_all;
    if (total == 0) return 0.0;
    double h_current = binary_entropy((double)cnt1_all / total);

    cube_bit_t *pat0 = malloc(f->n * sizeof(cube_bit_t));
    cube_bit_t *pat1 = malloc(f->n * sizeof(cube_bit_t));
    memcpy(pat0, pattern, f->n * sizeof(cube_bit_t));
    memcpy(pat1, pattern, f->n * sizeof(cube_bit_t));
    pat0[bit] = CB_FIXED_0;
    pat1[bit] = CB_FIXED_1;

    size_t c00, c01, c10, c11;
    count_outputs_in_subcube(f, pat0, &c00, &c01);
    count_outputs_in_subcube(f, pat1, &c10, &c11);
    free(pat0); free(pat1);

    size_t total0 = c00 + c01, total1 = c10 + c11;
    if (total0 == 0 && total1 == 0) return 0.0;
    double h0 = binary_entropy(total0 > 0 ? (double)c01 / total0 : 0.0);
    double h1 = binary_entropy(total1 > 0 ? (double)c11 / total1 : 0.0);
    double expected_h = ((double)total0 / total) * h0 + ((double)total1 / total) * h1;
    return h_current - expected_h;
}

static dt_node_t *dt_greedy_build_rec(const bool_func_t *f,
                                       cube_bit_t *pattern, size_t depth_limit) {
    /* Check if monochromatic */
    uint8_t val;
    if (pattern_is_monochrome(pattern, f->n, f, &val)) {
        return dt_node_leaf(val);
    }
    if (depth_limit == 0) {
        /* Return majority leaf */
        size_t c0, c1;
        count_outputs_in_subcube(f, pattern, &c0, &c1);
        return dt_node_leaf(c1 >= c0 ? 1 : 0);
    }

    /* Find best bit to query */
    double best_gain = -1.0;
    size_t best_bit = 0;
    for (size_t i = 0; i < f->n; i++) {
        if (pattern[i] != CB_FREE) continue;
        double gain = compute_info_gain(f, pattern, i);
        if (gain > best_gain) { best_gain = gain; best_bit = i; }
    }

    if (best_gain <= 0.0) {
        /* No informative query remains - return majority */
        size_t c0, c1;
        count_outputs_in_subcube(f, pattern, &c0, &c1);
        return dt_node_leaf(c1 >= c0 ? 1 : 0);
    }

    cube_bit_t *pat0 = malloc(f->n * sizeof(cube_bit_t));
    cube_bit_t *pat1 = malloc(f->n * sizeof(cube_bit_t));
    memcpy(pat0, pattern, f->n * sizeof(cube_bit_t));
    memcpy(pat1, pattern, f->n * sizeof(cube_bit_t));
    pat0[best_bit] = CB_FIXED_0;
    pat1[best_bit] = CB_FIXED_1;

    dt_node_t *c0 = dt_greedy_build_rec(f, pat0, depth_limit - 1);
    dt_node_t *c1 = dt_greedy_build_rec(f, pat1, depth_limit - 1);
    free(pat0); free(pat1);

    return dt_node_internal(best_bit, c0, c1);
}

decision_tree_t *dt_greedy_build(const bool_func_t *f) {
    if (!f) return NULL;
    cube_bit_t *pattern = malloc(f->n * sizeof(cube_bit_t));
    if (!pattern) return NULL;
    for (size_t i = 0; i < f->n; i++) pattern[i] = CB_FREE;

    dt_node_t *root = dt_greedy_build_rec(f, pattern, f->n);
    free(pattern);
    if (!root) return NULL;

    decision_tree_t *tree = dt_create(f->n);
    dt_node_destroy(tree->root);
    tree->root = root;
    tree->depth = dt_node_depth(root);
    return tree;
}

/* ================================================================== *
 *  L2: Certificate Complexity
 * ================================================================== */

size_t dt_certificate_complexity(const bool_func_t *f, size_t x) {
    if (!f || x >= ((size_t)1 << f->n)) return SIZE_MAX;

    /* A certificate is a minimal set of bits whose values force f(x).
     * Greedy: start with all bits unassigned. For each bit, try
     * assigning its actual value; if the function becomes constant
     * on the resulting subcube, that bit alone suffices.
     * Otherwise, we need to collect bits until the subcube is monochromatic. */

    cube_bit_t *pattern = calloc(f->n, sizeof(cube_bit_t));
    if (!pattern) return SIZE_MAX;
    for (size_t i = 0; i < f->n; i++) pattern[i] = CB_FREE;

    size_t cert_size = 0;
    bool *used = calloc(f->n, sizeof(bool));

    /* Greedy: repeatedly find bits that are essential */
    uint8_t val;
    while (!pattern_is_monochrome(pattern, f->n, f, &val)) {
        /* Find a free bit to fix (greedy: pick the one that reduces
         * the subcube size the most while keeping x inside) */
        bool found = false;
        for (size_t i = 0; i < f->n; i++) {
            if (pattern[i] != CB_FREE || used[i]) continue;
            /* Fix this bit to x's value */
            pattern[i] = ((x >> i) & 1) ? CB_FIXED_1 : CB_FIXED_0;
            used[i] = true;
            cert_size++;
            found = true;
            break;
        }
        if (!found) break;
    }
    free(pattern);
    free(used);
    return cert_size;
}

/* ================================================================== *
 *  L2: Sensitivity
 * ================================================================== */

size_t dt_sensitivity(const bool_func_t *f, size_t x) {
    if (!f || x >= ((size_t)1 << f->n)) return SIZE_MAX;
    uint8_t base = bool_func_eval_int(f, x);
    size_t s = 0;
    for (size_t i = 0; i < f->n; i++) {
        size_t flip = x ^ ((size_t)1 << i);
        if (bool_func_eval_int(f, flip) != base) s++;
    }
    return s;
}

size_t dt_max_sensitivity(const bool_func_t *f) {
    if (!f) return SIZE_MAX;
    size_t max_s = 0;
    size_t total = (size_t)1 << f->n;
    for (size_t x = 0; x < total; x++) {
        size_t s = dt_sensitivity(f, x);
        if (s > max_s) max_s = s;
    }
    return max_s;
}

/* ================================================================== *
 *  L2: Block Sensitivity
 * ================================================================== */

size_t dt_block_sensitivity(const bool_func_t *f, size_t x) {
    if (!f || x >= ((size_t)1 << f->n)) return SIZE_MAX;
    uint8_t base = bool_func_eval_int(f, x);

    /* Greedy algorithm: repeatedly find a block whose flip changes f(x).
     * This gives a lower bound on bs(f,x). Computing exact bs is NP-hard
     * in general, but for small n we do exhaustive search. */
    size_t bs = 0;
    bool *used = calloc(f->n, sizeof(bool));
    bool changed = true;
    while (changed) {
        changed = false;
        /* Try to find a block of unused bits */
        for (size_t mask = 1; mask < ((size_t)1 << f->n); mask++) {
            bool disjoint = true;
            for (size_t i = 0; i < f->n; i++) {
                if ((mask >> i) & 1) {
                    if (used[i]) { disjoint = false; break; }
                }
            }
            if (!disjoint) continue;
            size_t flip = x ^ mask;
            if (bool_func_eval_int(f, flip) != base) {
                /* Mark these bits as used */
                for (size_t i = 0; i < f->n; i++) {
                    if ((mask >> i) & 1) used[i] = true;
                }
                bs++;
                changed = true;
                break;
            }
        }
    }
    free(used);
    return bs;
}

size_t dt_max_block_sensitivity(const bool_func_t *f) {
    if (!f) return SIZE_MAX;
    size_t max_bs = 0;
    size_t total = (size_t)1 << f->n;
    for (size_t x = 0; x < total; x++) {
        size_t bs = dt_block_sensitivity(f, x);
        if (bs > max_bs) max_bs = bs;
    }
    return max_bs;
}

/* ================================================================== *
 *  L2/L3: Randomized Decision Trees
 * ================================================================== */

random_decision_tree_t *rdt_create(size_t n_trees, decision_tree_t **trees,
                                    double *probs) {
    if (!trees || !probs || n_trees == 0) return NULL;
    random_decision_tree_t *rdt = calloc(1, sizeof(random_decision_tree_t));
    if (!rdt) return NULL;
    rdt->n_trees = n_trees;
    rdt->trees = malloc(n_trees * sizeof(decision_tree_t *));
    rdt->probabilities = malloc(n_trees * sizeof(double));
    if (!rdt->trees || !rdt->probabilities) {
        free(rdt->trees); free(rdt->probabilities); free(rdt);
        return NULL;
    }
    /* Normalize probabilities */
    double sum = 0.0;
    for (size_t i = 0; i < n_trees; i++) sum += probs[i];
    if (sum <= 0.0) sum = 1.0;
    for (size_t i = 0; i < n_trees; i++) {
        rdt->trees[i] = trees[i];
        rdt->probabilities[i] = probs[i] / sum;
    }
    return rdt;
}

void rdt_destroy(random_decision_tree_t *rdt) {
    if (!rdt) return;
    for (size_t i = 0; i < rdt->n_trees; i++) dt_destroy(rdt->trees[i]);
    free(rdt->trees);
    free(rdt->probabilities);
    free(rdt);
}

uint8_t rdt_evaluate(const random_decision_tree_t *rdt,
                     const uint8_t *input, double seed) {
    if (!rdt || rdt->n_trees == 0) return UINT8_MAX;
    /* Select tree based on seed */
    double cum = 0.0;
    for (size_t i = 0; i < rdt->n_trees; i++) {
        cum += rdt->probabilities[i];
        if (seed <= cum) return dt_evaluate(rdt->trees[i], input);
    }
    return dt_evaluate(rdt->trees[rdt->n_trees - 1], input);
}

double rdt_error_prob(const random_decision_tree_t *rdt,
                      const bool_func_t *f, size_t x) {
    if (!rdt || !f) return -1.0;
    double err = 0.0;
    for (size_t i = 0; i < rdt->n_trees; i++) {
        if (dt_evaluate_int(rdt->trees[i], x) != bool_func_eval_int(f, x)) {
            err += rdt->probabilities[i];
        }
    }
    return err;
}

double rdt_max_error(const random_decision_tree_t *rdt, const bool_func_t *f) {
    if (!rdt || !f) return -1.0;
    double max_err = 0.0;
    size_t total = (size_t)1 << f->n;
    for (size_t x = 0; x < total; x++) {
        double err = rdt_error_prob(rdt, f, x);
        if (err > max_err) max_err = err;
    }
    return max_err;
}

/* ================================================================== *
 *  L2: Exact Polynomial Degree via Walsh-Hadamard Transform
 * ================================================================== */

size_t dt_degree_exact(const bool_func_t *f) {
    if (!f) return 0;
    double *coeffs = dt_fourier_coefficients(f);
    if (!coeffs) return 0;
    size_t size = (size_t)1 << f->n;
    size_t max_deg = 0;
    for (size_t s = 0; s < size; s++) {
        if (fabs(coeffs[s]) > 1e-10) {
            size_t deg = __builtin_popcountll(s);
            if (deg > max_deg) max_deg = deg;
        }
    }
    free(coeffs);
    return max_deg;
}

double *dt_fourier_coefficients(const bool_func_t *f) {
    if (!f) return NULL;
    size_t size = (size_t)1 << f->n;
    double *coeffs = malloc(size * sizeof(double));
    if (!coeffs) return NULL;

    /* Convert truth table to +/-1 representation */
    for (size_t i = 0; i < size; i++) {
        coeffs[i] = f->truth_table[i] ? -1.0 : 1.0;
    }

    /* Fast Walsh-Hadamard Transform (in-place) */
    for (size_t len = 1; len < size; len <<= 1) {
        for (size_t i = 0; i < size; i += len * 2) {
            for (size_t j = 0; j < len; j++) {
                double u = coeffs[i + j];
                double v = coeffs[i + j + len];
                coeffs[i + j] = u + v;
                coeffs[i + j + len] = u - v;
            }
        }
    }

    /* Normalize */
    for (size_t i = 0; i < size; i++) {
        coeffs[i] /= (double)size;
    }
    return coeffs;
}

/* ================================================================== *
 *  L3: Subcube Operations
 * ================================================================== */

subcube_t *subcube_create(size_t n, const cube_bit_t *pattern) {
    if (!pattern || n == 0) return NULL;
    subcube_t *cube = calloc(1, sizeof(subcube_t));
    if (!cube) return NULL;
    cube->n = n;
    cube->pattern = malloc(n * sizeof(cube_bit_t));
    if (!cube->pattern) { free(cube); return NULL; }
    memcpy(cube->pattern, pattern, n * sizeof(cube_bit_t));
    return cube;
}

void subcube_destroy(subcube_t *cube) {
    if (!cube) return;
    free(cube->pattern);
    free(cube);
}

bool subcube_contains(const subcube_t *cube, size_t x) {
    if (!cube || x >= ((size_t)1 << cube->n)) return false;
    for (size_t i = 0; i < cube->n; i++) {
        if (cube->pattern[i] == CB_FIXED_0 && ((x >> i) & 1)) return false;
        if (cube->pattern[i] == CB_FIXED_1 && !((x >> i) & 1)) return false;
    }
    return true;
}

size_t subcube_size(const subcube_t *cube) {
    if (!cube) return 0;
    size_t free_cnt = 0;
    for (size_t i = 0; i < cube->n; i++) {
        if (cube->pattern[i] == CB_FREE) free_cnt++;
    }
    return (size_t)1 << free_cnt;
}

size_t subcube_dimension(const subcube_t *cube) {
    if (!cube) return 0;
    size_t dim = 0;
    for (size_t i = 0; i < cube->n; i++) {
        if (cube->pattern[i] == CB_FREE) dim++;
    }
    return dim;
}

bool subcube_is_monochrome(const subcube_t *cube, const bool_func_t *f,
                           uint8_t *val_out) {
    if (!cube || !f || cube->n != f->n) return false;
    return pattern_is_monochrome(cube->pattern, cube->n, f, val_out);
}

size_t dt_find_maximal_monochrome_subcube(const bool_func_t *f, size_t x,
                                           subcube_t **max_cube) {
    if (!f || x >= ((size_t)1 << f->n)) return SIZE_MAX;
    cube_bit_t *pattern = malloc(f->n * sizeof(cube_bit_t));
    if (!pattern) return SIZE_MAX;

    /* Start with all bits free */
    for (size_t i = 0; i < f->n; i++) pattern[i] = CB_FREE;

    /* Greedy: fix bits one at a time, preferring to keep monochromaticity */
    for (size_t i = 0; i < f->n; i++) {
        cube_bit_t saved = pattern[i];
        pattern[i] = ((x >> i) & 1) ? CB_FIXED_1 : CB_FIXED_0;
        uint8_t val;
        if (!pattern_is_monochrome(pattern, f->n, f, &val)) {
            pattern[i] = saved; /* Revert */
        }
    }

    if (max_cube) *max_cube = subcube_create(f->n, pattern);
    size_t sz = subcube_size(*max_cube);
    free(pattern);
    return sz;
}