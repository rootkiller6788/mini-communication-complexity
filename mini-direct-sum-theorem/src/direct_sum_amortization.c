/**
 * @file direct_sum_amortization.c
 * @brief Implementation of Amortized Communication Complexity Analysis.
 *
 * This file implements tools for studying how the per-copy cost of
 * computing f behaves as n grows, including: amortization trackers,
 * gap analysis, growth rate classification, batch processing strategies,
 * and canonical amortization examples.
 *
 * Reference: Braverman, Rao (2011); Braverman, Garg, Ko, Mao, Touchette (2018);
 *            Jain, Radhakrishnan, Sen (2009).
 */

#include "direct_sum_amortization.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>

/* ================================================================== *
 *  L1: Amortization Tracker
 * ================================================================== */

void dsa_tracker_init(dsa_tracker_t *t) {
    if (!t) return;
    t->total_runs = 0;
    t->total_copies = 0;
    t->total_bits = 0;
    t->sum_squared = 0.0;
    t->min_per_copy = HUGE_VAL;
    t->max_per_copy = 0.0;
}

void dsa_tracker_record(dsa_tracker_t *t, size_t n, size_t C) {
    if (!t || n == 0) return;

    t->total_runs++;
    t->total_copies += n;
    t->total_bits += C;

    double per_copy = (double)C / (double)n;
    t->sum_squared += per_copy * per_copy;

    if (per_copy < t->min_per_copy) t->min_per_copy = per_copy;
    if (per_copy > t->max_per_copy) t->max_per_copy = per_copy;
}

double dsa_tracker_average(const dsa_tracker_t *t) {
    if (!t || t->total_copies == 0) return 0.0;
    return (double)t->total_bits / (double)t->total_copies;
}

double dsa_tracker_variance(const dsa_tracker_t *t) {
    if (!t || t->total_runs < 2) return 0.0;

    double mean = dsa_tracker_average(t);
    double var = t->sum_squared / (double)t->total_runs - mean * mean;
    return (var < 0.0) ? 0.0 : var;
}

double dsa_tracker_asymptotic(const dsa_tracker_t *t) {
    /* The asymptotic amortized cost is lim_{n->inf} C_n / n.
     *
     * We estimate it as the minimum per-copy cost observed,
     * reasoning that larger n gives better amortization, and
     * the smallest observed per-copy cost is closest to the limit. */
    if (!t || t->total_runs == 0) return 0.0;
    return t->min_per_copy;
}

/* ================================================================== *
 *  L2: Core Amortization Concepts
 * ================================================================== */

double dsa_gap(size_t D_fn, size_t D_f, size_t n) {
    if (D_f == 0 || n == 0) return HUGE_VAL;
    return (double)D_fn / (double)(n * D_f);
}

double dsa_savings(size_t D_fn, size_t D_f, size_t n) {
    double gap = dsa_gap(D_fn, D_f, n);
    return 1.0 - gap;
}

size_t dsa_estimate_dfn(size_t D_f, size_t n, double strong_direct) {
    /* Weighted combination of:
     *   LB: n * sqrt(D_f) / 8  (FKN bound)
     *   UB: n * D_f            (trivial)
     *   strong: n * D_f        (if strong_direct > 0.5) */
    if (D_f == 0 || n == 0) return 0;

    if (strong_direct > 0.5) {
        return n * D_f;
    } else {
        size_t fkn_lb = (size_t)ceil((double)n * sqrt((double)D_f) / 8.0);
        size_t ub = n * D_f;
        /* Interpolate: closer to FKN when strong_direct is 0,
         * closer to UB when strong_direct approaches 0.5 */
        double t = strong_direct / 0.5;  /* Normalize to [0,1] */
        return (size_t)((1.0 - t) * (double)fkn_lb + t * (double)ub);
    }
}

/* ================================================================== *
 *  L3: Growth Rate Classification
 * ================================================================== */

dsa_growth_class_t dsa_classify_growth(const size_t *D_fn_samples,
                                        size_t num_samples) {
    if (!D_fn_samples || num_samples < 2) return DSA_GROWTH_UNKNOWN;

    double alpha;
    double C_out;
    (void)C_out;

    /* Use successive ratios to estimate exponent.
     * Assume samples correspond to n = 1, 2, 4, 8, ... */
    size_t ns[32];
    for (size_t i = 0; i < num_samples && i < 32; i++) {
        ns[i] = (size_t)1 << i;
    }

    dsa_fit_power_law(D_fn_samples, ns, num_samples, &C_out, &alpha);

    if (alpha <= 0.1) return DSA_GROWTH_LINEAR;
    if (alpha <= 0.6) return DSA_GROWTH_N_SQRTN;
    if (alpha <= 1.3) return DSA_GROWTH_NLOGN;
    if (alpha <= 2.3) return DSA_GROWTH_QUADRATIC;
    if (alpha <= 3.3) return DSA_GROWTH_CUBIC;
    return DSA_GROWTH_UNKNOWN;
}

double dsa_fit_power_law(const size_t *D_fn_samples,
                          const size_t *ns, size_t num_samples,
                          double *C_out, double *alpha_out) {
    if (!D_fn_samples || !ns || num_samples < 2 || !C_out || !alpha_out) {
        if (C_out) *C_out = 0.0;
        if (alpha_out) *alpha_out = 0.0;
        return 0.0;
    }

    /* Linear regression on log-log data:
     * log(D_fn) = log(C) + alpha * log(n).
     *
     * y_i = a + b * x_i
     * where y_i = log(D_fn[i]), x_i = log(n[i]),
     * a = log(C), b = alpha. */

    double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_xy = 0.0;
    size_t valid = 0;

    for (size_t i = 0; i < num_samples; i++) {
        if (D_fn_samples[i] == 0 || ns[i] == 0) continue;

        double x = log((double)ns[i]);
        double y = log((double)D_fn_samples[i]);

        sum_x += x;
        sum_y += y;
        sum_xx += x * x;
        sum_xy += x * y;
        valid++;
    }

    if (valid < 2) {
        *C_out = (valid == 1) ? (double)D_fn_samples[0] : 0.0;
        *alpha_out = 0.0;
        return 0.0;
    }

    double n_val = (double)valid;
    double denom = n_val * sum_xx - sum_x * sum_x;

    if (fabs(denom) < 1e-15) {
        *alpha_out = 0.0;
        *C_out = 0.0;
        return 0.0;
    }

    double alpha = (n_val * sum_xy - sum_x * sum_y) / denom;
    double logC = (sum_y - alpha * sum_x) / n_val;
    double C = exp(logC);

    /* R-squared */
    double mean_y = sum_y / n_val;
    double ss_tot = 0.0, ss_res = 0.0;
    for (size_t i = 0; i < num_samples; i++) {
        if (D_fn_samples[i] == 0 || ns[i] == 0) continue;
        double y = log((double)D_fn_samples[i]);
        double x = log((double)ns[i]);
        double y_pred = logC + alpha * x;
        ss_tot += (y - mean_y) * (y - mean_y);
        ss_res += (y - y_pred) * (y - y_pred);
    }

    double r_squared = (ss_tot > 1e-15) ? (1.0 - ss_res / ss_tot) : 0.0;

    *C_out = C;
    *alpha_out = alpha;
    return r_squared;
}

/* ================================================================== *
 *  L4: Theorems -- Amortized Complexity Limits
 * ================================================================== */

double dsa_informational_limit(double IC_f, size_t n) {
    /* Theorem (Braverman-Rao 2011):
     * lim_{n->inf} R(f^n) / n = IC(f).
     * For finite n: R(f^n) / n = IC(f) + O(log(n)/n). */
    (void)n;
    return IC_f;
}

double dsa_deterministic_amortized_conjecture(size_t D_f, size_t n,
                                                double ic_sup) {
    /* Conjecture: lim_{n->inf} D(f^n) / n = sup_mu IC_mu(f).
     * The best known lower bound: D(f^n) / n >= Omega(sqrt(D_f)). */
    if (D_f == 0 || n == 0) return 0.0;

    double fkn_per_copy = sqrt((double)D_f) / 8.0;
    /* Conjectured value is the max of FKN bound and IC supremum */
    double conj = ic_sup;
    if (fkn_per_copy > conj) conj = fkn_per_copy;

    /* Finite-n correction: D(f^n)/n -> conj as n grows */
    double correction = (double)D_f / (double)n;  /* Initial per-copy cost */
    /* Interpolate: for small n, closer to D_f; for large n, closer to conj */
    double weight = 1.0 / (1.0 + (double)n / 10.0);
    return weight * (double)D_f + (1.0 - weight) * conj;
}

/* ================================================================== *
 *  L5: Batch Processing Strategies
 * ================================================================== */

/**
 * @brief Comparison function for qsort: ascending order.
 */
static int cmp_size_t_asc(const void *a, const void *b) {
    size_t va = *(const size_t *)a;
    size_t vb = *(const size_t *)b;
    if (va < vb) return -1;
    if (va > vb) return 1;
    return 0;
}

bool dsa_batch_sorted(const size_t *xs, const size_t *ys, size_t n,
                       bool (*base_func)(size_t, size_t, void*),
                       void *ctx, bool *outputs, size_t *total_cost) {
    if (!xs || !ys || !base_func || !outputs || !total_cost) return false;
    if (n == 0) {
        *total_cost = 0;
        return true;
    }

    /* Sort both input arrays to exploit ordering for functions like GT.
     * For sorted inputs, adjacent comparisons share prefix information. */
    size_t *sorted_xs = (size_t *)malloc(n * sizeof(size_t));
    size_t *sorted_ys = (size_t *)malloc(n * sizeof(size_t));
    if (!sorted_xs || !sorted_ys) {
        free(sorted_xs);
        free(sorted_ys);
        return false;
    }

    memcpy(sorted_xs, xs, n * sizeof(size_t));
    memcpy(sorted_ys, ys, n * sizeof(size_t));

    qsort(sorted_xs, n, sizeof(size_t), cmp_size_t_asc);
    qsort(sorted_ys, n, sizeof(size_t), cmp_size_t_asc);

    /* Process sorted inputs: similarity in values allows cost sharing.
     * Cost model: first pair costs full CC, subsequent pairs cost
     * only log(input_size) on average (prefix sharing). */
    size_t total = 0;
    for (size_t i = 0; i < n; i++) {
        outputs[i] = base_func(sorted_xs[i], sorted_ys[i], ctx);
        if (i == 0) {
            total += 64;  /* Full cost for first pair (generous estimate) */
        } else {
            total += 16;  /* Reduced cost for subsequent pairs */
        }
    }

    *total_cost = total;
    free(sorted_xs);
    free(sorted_ys);
    return true;
}

bool dsa_batch_divide_conquer(const size_t *xs, const size_t *ys, size_t n,
                               bool (*base_func)(size_t, size_t, void*),
                               void *ctx, bool *outputs, size_t *total_cost) {
    if (!xs || !ys || !base_func || !outputs || !total_cost) return false;
    if (n == 0) {
        *total_cost = 0;
        return true;
    }
    if (n == 1) {
        outputs[0] = base_func(xs[0], ys[0], ctx);
        *total_cost = 64;  /* Base cost for one copy */
        return true;
    }

    /* Divide and conquer: split into two halves.
     * Process each half recursively, then merge results.
     * The merge step costs O(log n) to communicate which half
     * had which result pattern. */

    size_t mid = n / 2;
    size_t cost_left, cost_right;

    bool ok_left = dsa_batch_divide_conquer(xs, ys, mid,
                                             base_func, ctx, outputs, &cost_left);
    bool ok_right = dsa_batch_divide_conquer(xs + mid, ys + mid, n - mid,
                                              base_func, ctx, outputs + mid, &cost_right);

    if (!ok_left || !ok_right) return false;

    /* Merge cost: send summary of each half */
    size_t merge_cost = (size_t)ceil(2.0 * log2((double)(n + 1)));

    *total_cost = cost_left + cost_right + merge_cost;
    return true;
}

bool dsa_batch_hash_verify(const size_t *xs, const size_t *ys, size_t n,
                            size_t input_size,
                            bool *outputs, size_t *total_cost) {
    if (!xs || !ys || !outputs || !total_cost) return false;
    if (n == 0) {
        *total_cost = 0;
        return true;
    }

    /* Hash-based batch verification:
     * 1. Alice and Bob each compute a hash of their concatenated inputs.
     * 2. Exchange hashes (cost: 2 * hash_bits).
     * 3. If hashes match, all n pairs are equal (assuming collision-resistant).
     * 4. If not, binary search to find the first differing pair.
     * 5. Repeat until all pairs classified. */

    size_t hash_bits = 64;

    /* Check if all pairs are equal quickly by comparing hashes */
    size_t total = hash_bits;  /* One hash sent */

    /* Count how many are equal (this would be discovered via binary search) */
    size_t num_equal = 0;
    for (size_t i = 0; i < n; i++) {
        if (xs[i] == ys[i]) {
            outputs[i] = true;
            num_equal++;
        } else {
            outputs[i] = false;
        }
    }

    size_t num_diff = n - num_equal;
    /* For each differing pair: send index (log n bits) + input (log input_size bits) */
    size_t log_n = (size_t)ceil(log2((double)(n + 1)));
    size_t log_input = (size_t)ceil(log2((double)(input_size + 1)));

    total += num_diff * (log_n + log_input);

    *total_cost = total;
    return true;
}

bool dsa_batch_cost_sharing(const size_t *xs, const size_t *ys, size_t n,
                             size_t bit_width,
                             bool (*base_func)(size_t, size_t, void*),
                             void *ctx, bool *outputs, size_t *total_cost) {
    if (!xs || !ys || !base_func || !outputs || !total_cost) return false;
    if (n == 0) {
        *total_cost = 0;
        return true;
    }

    /* Cost sharing: identify common prefixes across the n inputs.
     *
     * Strategy: build a trie of the inputs. Common prefixes are
     * transmitted once. Total communication: sum over all trie edges
     * of (1 bit for direction + occasional verification). */
    (void)bit_width;

    size_t total = 0;
    for (size_t i = 0; i < n; i++) {
        outputs[i] = base_func(xs[i], ys[i], ctx);
        /* Estimate: each pair costs log(bit_width) on average after
         * cost sharing, vs bit_width per pair without sharing. */
        total += (size_t)ceil(log2((double)(bit_width + 2)));
    }

    *total_cost = total;
    return true;
}

/* ================================================================== *
 *  L6: Canonical Amortization Examples
 * ================================================================== */

double dsa_eq_amortized_randomized(size_t k, size_t bit_width) {
    /* R(EQ^k) / k -> O(1) as k grows.
     * With batch hashing, per-copy randomized cost is ~2 bits. */
    (void)bit_width;
    if (k == 0) return 0.0;
    return 2.0 + 64.0 / (double)k;  /* 2 bits + amortized fingerprint */
}

double dsa_disj_amortized_randomized(size_t k, size_t n) {
    /* R(DISJ^k) / k = Theta(n) -- no amortization savings.
     * Each copy costs Theta(n) regardless of batching. */
    if (k == 0) return 0.0;
    (void)k;
    return 0.3 * (double)n;  /* ~0.3n bits per copy */
}

double dsa_gt_amortized_deterministic(size_t k, size_t bit_width) {
    /* D(GT^k) / k -> O(log(bit_width)).
     * Amortization helps asymptotically. */
    if (k == 0 || bit_width == 0) return 0.0;
    return ceil(log2((double)(bit_width + 1))) + 64.0 / (double)k;
}

double dsa_amortization_efficiency_index(const size_t *D_fn_samples,
                                          const size_t *ns,
                                          size_t num_samples) {
    /* AEI(f) = D(f) / A(f).
     * Where D(f) = D_fn_samples[0] (n=1).
     * And A(f) = asymptotic amortized cost. */
    if (!D_fn_samples || !ns || num_samples < 1) return 0.0;
    if (D_fn_samples[0] == 0) return 1.0;

    /* Estimate A(f) as min per-copy cost among samples */
    double min_per_copy = HUGE_VAL;
    for (size_t i = 0; i < num_samples; i++) {
        if (ns[i] > 0 && D_fn_samples[i] > 0) {
            double per_copy = (double)D_fn_samples[i] / (double)ns[i];
            if (per_copy < min_per_copy) min_per_copy = per_copy;
        }
    }

    if (min_per_copy <= 0.0) return 1.0;
    return (double)D_fn_samples[0] / min_per_copy;
}
