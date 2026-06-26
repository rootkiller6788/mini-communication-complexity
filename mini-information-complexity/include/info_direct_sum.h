/**
 * @file info_direct_sum.h
 * @brief Direct Sum Theorems for Information Complexity
 *
 * Reference: Bar-Yossef, Jayram, Kumar, Sivakumar (2004).
 *            "An Information Statistics Approach to Data Stream and
 *             Communication Complexity." J. Comput. Syst. Sci.
 *            Braverman & Rao (2011). "Information Equals Amortized
 *             Communication." STOC 2011.
 *            Jain, Pereszlenyi, Yao (2012). "A Direct Product Theorem
 *             for Two-Party Bounded-Round Public-Coin Communication."
 *
 * Direct sum theorems relate the complexity of solving k independent
 * copies of a problem f to k times the complexity of solving one copy:
 *   IC(f^k, eps) ~ k * IC(f, eps/k)
 *
 * The information complexity approach gives tighter direct sum results
 * than the traditional communication complexity approach.
 *
 * Knowledge Coverage: L4 (Theorems), L5 (Algorithms), L8 (Advanced)
 */

#ifndef INFO_DIRECT_SUM_H
#define INFO_DIRECT_SUM_H

#include "info_complexity.h"
#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================== *
 *  L4: Direct Sum for Information Complexity -- Theorems
 * ================================================================== */

/**
 * @brief Direct sum theorem for information complexity:
 * IC(f^k, mu^k) = k * IC(f, mu)  (exact additivity for product distributions).
 *
 * This holds because mutual information is additive for independent
 * random variables: I(Pi_k; X_k | Y_k) = k * I(Pi; X | Y).
 *
 * @param ic_single  IC of a single copy.
 * @param k          Number of copies.
 * @return           k * ic_single.
 */
double ic_direct_sum_exact(double ic_single, size_t k);

/**
 * @brief Direct sum with error: when computing k copies each with error eps/k,
 * the total information cost satisfies:
 *   IC(f^k, eps) <= k * IC(f, eps/k).
 *
 * This is a consequence of the chain rule and data processing inequality.
 *
 * @param ic_single  IC of one copy at error eps/k.
 * @param k          Number of copies.
 * @param eps        Total error budget.
 * @return           Upper bound on IC(f^k, eps).
 */
double ic_direct_sum_error_bound(double ic_single, size_t k, double eps);

/**
 * @brief Direct product theorem: the probability of correctly computing
 * all k copies drops exponentially if communication is below k * IC(f).
 *
 * Pr[all correct] <= 2^{-Omega(k)} when CC << k * IC(f).
 *
 * @param ic_per_copy  Information cost per copy.
 * @param cc_per_copy  Actual communication per copy used.
 * @param k            Number of copies.
 * @return             Upper bound on success probability.
 */
double ic_direct_product_bound(double ic_per_copy, double cc_per_copy, size_t k);

/**
 * @brief Anti-concentration bound for direct sum:
 * The worst-case input distribution for f^k may not be the product
 * of worst-case distributions for f. This function computes the
 * "gap" -- the maximum possible deviation from exact additivity.
 *
 * @param n               Input size parameter.
 * @param k               Number of copies.
 * @return                Maximum possible gap between IC(f^k) and k*IC(f).
 */
double ic_direct_sum_gap(size_t n, size_t k);

/* ================================================================== *
 *  L5: Amortized Information Complexity
 * ================================================================== */

/**
 * @brief Compute amortized information cost by simulating k independent
 * copies and measuring the average IC per copy.
 *
 * The amortized IC is:
 *   AIC(f, eps) = lim_{k->inf} IC(f^k, eps) / k.
 *
 * Braverman & Rao (2011) showed: AIC(f) = IC(f) for all f.
 * This is the "Information = Amortized Communication" theorem.
 */
double ic_amortized_estimate(cc_input_sampler_t sampler,
                             cc_protocol_sim_t protocol,
                             size_t k, size_t n_samples, void *ctx);

/**
 * @brief Verify the amortized collapse property:
 * For large k, IC(f^k)/k should converge to IC(f).
 *
 * @return The ratio IC(f^k,mu^k) / (k * IC(f,mu)).
 */
double ic_amortized_ratio(cc_input_sampler_t sampler,
                          cc_protocol_sim_t protocol,
                          size_t k, size_t n_samples, void *ctx);

/**
 * @brief Compute the copy problem IC: for k copies of f with
 * possibly correlated inputs, compute the exact IC from the
 * joint distribution of all k input pairs.
 *
 * @param joint_k  Joint distribution over k input pairs.
 * @param k        Number of copies.
 * @return         IC for k copies.
 */
double ic_copy_problem_exact(const joint_distribution_t *joint_k, size_t k);

/* ================================================================== *
 *  L8: XOR Lemmas and Hardness Amplification
 * ================================================================== */

/**
 * @brief XOR lemma for information complexity:
 * If f has IC(f, mu) = c, then the XOR of k independent copies
 * has IC(XOR^k(f), mu^k) >= k*c - O(1).
 *
 * This amplifies the hardness of communication problems.
 *
 * @param ic_single  IC of one copy.
 * @param k          Number of XOR'd copies.
 * @return           Lower bound on IC(XOR^k(f)).
 */
double ic_xor_lemma_lower_bound(double ic_single, size_t k);

/**
 * @brief XOR lemma upper bound:
 * IC(XOR^k(f)) <= IC(f^k) <= k * IC(f).
 *
 * @return k * ic_single.
 */
double ic_xor_lemma_upper_bound(double ic_single, size_t k);

/**
 * @brief Composition theorem for information complexity:
 * For composed functions f \circ g^n (where g is a "gadget"), the
 * information complexity satisfies:
 *   IC(f \circ g^n) ~ IC_dt(f) * O(IC(g))
 * where IC_dt(f) is the decision tree IC of f.
 *
 * @param ic_dt        Decision tree IC of outer function f.
 * @param ic_gadget    IC of gadget function g.
 * @param n            Number of gadgets.
 * @return             Approximate IC of composed function.
 */
double ic_composition_bound(double ic_dt, double ic_gadget, size_t n);

/* ================================================================== *
 *  L5: Direct Sum Protocol Construction
 * ================================================================== */

/**
 * @brief Construct a direct-sum protocol for k copies by running
 * k independent instances of the base protocol sequentially.
 *
 * The total IC is at most the sum of individual ICs.
 *
 * @param base_protocol  Protocol for one copy.
 * @param k              Number of copies.
 * @param sampler        Input sampler for independent draws.
 * @param n_samples      Monte Carlo samples.
 */
double ic_sequential_composition(cc_protocol_sim_t base_protocol,
                                 size_t k,
                                 cc_input_sampler_t sampler,
                                 size_t n_samples, void *ctx);

/**
 * @brief Interleaved protocol: instead of sequential composition,
 * interleave rounds of the k protocols. Can sometimes reduce the
 * information cost compared to naive sequential composition.
 *
 * Reference: Braverman & Rao (2011), section 5: Interleaved Simulation.
 */
double ic_interleaved_composition(cc_protocol_sim_t base_protocol,
                                  size_t k, size_t rounds_per_copy,
                                  cc_input_sampler_t sampler,
                                  size_t n_samples, void *ctx);

#ifdef __cplusplus
}
#endif

#endif /* INFO_DIRECT_SUM_H */
