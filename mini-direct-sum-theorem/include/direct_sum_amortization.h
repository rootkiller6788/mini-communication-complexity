/**
 * @file direct_sum_amortization.h
 * @brief Amortized Communication Complexity and Direct Sum Savings
 *
 * Reference: Braverman, Rao (2011); Braverman, Garg, Ko, Mao, Touchette (2018);
 *            Jain, Radhakrishnan, Sen (2009); Harsha, Jain, McAllester,
 *            Radhakrishnan (2007).
 *
 * Amortized communication complexity studies how the per-copy cost of
 * computing f behaves as the number of copies n grows:
 *
 *   A(f) = lim_{n->inf} D(f^n) / n        (deterministic)
 *   A_R(f) = lim_{n->inf} R(f^n) / n      (randomized)
 *
 * The Braverman-Rao theorem implies A_R(f) = IC(f) for any f.
 * This module provides tools for computing amortized costs,
 * analyzing savings from batch processing, and characterizing
 * direct sum gaps.
 */

#ifndef DIRECT_SUM_AMORTIZATION_H
#define DIRECT_SUM_AMORTIZATION_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  L1: Amortization Definitions
 * ------------------------------------------------------------------ */

/**
 * @brief Amortized complexity tracker: accumulates communication
 *        costs over multiple runs to estimate per-copy cost.
 */
typedef struct {
    size_t   total_runs;
    size_t   total_copies;
    size_t   total_bits;
    double   sum_squared;
    double   min_per_copy;
    double   max_per_copy;
} dsa_tracker_t;

void dsa_tracker_init(dsa_tracker_t *t);

/**
 * @brief Record a protocol run: computed n copies using C bits.
 */
void dsa_tracker_record(dsa_tracker_t *t, size_t n, size_t C);

/**
 * @brief Get the average per-copy cost so far.
 */
double dsa_tracker_average(const dsa_tracker_t *t);

/**
 * @brief Get the variance of per-copy costs.
 */
double dsa_tracker_variance(const dsa_tracker_t *t);

/**
 * @brief Estimate the asymptotic amortized cost.
 */
double dsa_tracker_asymptotic(const dsa_tracker_t *t);

/* ------------------------------------------------------------------ *
 *  L2: Core Amortization Concepts
 * ------------------------------------------------------------------ */

/**
 * @brief Compute the direct sum gap for a given function.
 *
 * Gap(n) = D(f^n) / (n * D(f)).
 * Gap(n) > 1: f^n harder than n independent copies.
 * Gap(n) = 1: strong direct sum holds.
 * Gap(n) < 1 for large n: amortization provides savings.
 */
double dsa_gap(size_t D_fn, size_t D_f, size_t n);

/**
 * @brief Compute the per-copy savings from amortization.
 *
 * Savings(n) = 1 - D(f^n) / (n * D(f)).
 */
double dsa_savings(size_t D_fn, size_t D_f, size_t n);

/**
 * @brief Estimate D(f^n) from known D(f) using theoretical bounds.
 *
 * Combines the FKN lower bound with the trivial upper bound.
 */
size_t dsa_estimate_dfn(size_t D_f, size_t n, double strong_direct);

/* ------------------------------------------------------------------ *
 *  L3: Mathematical Structures -- Cost Functions
 * ------------------------------------------------------------------ */

/**
 * @brief Cost function growth classes.
 */
typedef enum {
    DSA_GROWTH_LINEAR = 0,
    DSA_GROWTH_NLOGN = 1,
    DSA_GROWTH_N_SQRTN = 2,
    DSA_GROWTH_QUADRATIC = 3,
    DSA_GROWTH_CUBIC = 4,
    DSA_GROWTH_UNKNOWN = 5
} dsa_growth_class_t;

/**
 * @brief Classify the growth rate of D(f^n) from sample data.
 */
dsa_growth_class_t dsa_classify_growth(const size_t *D_fn_samples,
                                        size_t num_samples);

/**
 * @brief Fit a cost model D(f^n) = C * n^alpha.
 */
double dsa_fit_power_law(const size_t *D_fn_samples,
                          const size_t *ns, size_t num_samples,
                          double *C_out, double *alpha_out);

/* ------------------------------------------------------------------ *
 *  L4: Theorems -- Amortized Complexity Limits
 * ------------------------------------------------------------------ */

/**
 * @brief Compute the informational limit of amortization.
 *
 * Theorem (Braverman-Rao 2011):
 *   lim_{n->inf} R(f^n) / n = IC(f).
 */
double dsa_informational_limit(double IC_f, size_t n);

/**
 * @brief The deterministic amortized complexity conjecture.
 */
double dsa_deterministic_amortized_conjecture(size_t D_f, size_t n,
                                                double ic_sup);

/* ------------------------------------------------------------------ *
 *  L5: Algorithms -- Batch Processing Strategies
 * ------------------------------------------------------------------ */

/**
 * @brief Batch processing: sort inputs to identify easy copies.
 */
bool dsa_batch_sorted(const size_t *xs, const size_t *ys, size_t n,
                       bool (*base_func)(size_t, size_t, void*),
                       void *ctx, bool *outputs, size_t *total_cost);

/**
 * @brief Divide-and-conquer batch processing.
 */
bool dsa_batch_divide_conquer(const size_t *xs, const size_t *ys, size_t n,
                               bool (*base_func)(size_t, size_t, void*),
                               void *ctx, bool *outputs, size_t *total_cost);

/**
 * @brief Hash-based batch verification.
 */
bool dsa_batch_hash_verify(const size_t *xs, const size_t *ys, size_t n,
                            size_t input_size,
                            bool *outputs, size_t *total_cost);

/**
 * @brief Cost sharing: exploit shared substructure across copies.
 */
bool dsa_batch_cost_sharing(const size_t *xs, const size_t *ys, size_t n,
                             size_t bit_width,
                             bool (*base_func)(size_t, size_t, void*),
                             void *ctx, bool *outputs, size_t *total_cost);

/* ------------------------------------------------------------------ *
 *  L6: Canonical Amortization Examples
 * ------------------------------------------------------------------ */

/**
 * @brief Amortized complexity of Equality.
 */
double dsa_eq_amortized_randomized(size_t k, size_t bit_width);

/**
 * @brief Amortized complexity of Disjointness.
 */
double dsa_disj_amortized_randomized(size_t k, size_t n);

/**
 * @brief Amortized complexity of Greater-Than.
 */
double dsa_gt_amortized_deterministic(size_t k, size_t bit_width);

/**
 * @brief Compute the amortization efficiency index (AEI).
 */
double dsa_amortization_efficiency_index(const size_t *D_fn_samples,
                                          const size_t *ns,
                                          size_t num_samples);

#ifdef __cplusplus
}
#endif

#endif /* DIRECT_SUM_AMORTIZATION_H */
