/**
 * @file info_complexity.h
 * @brief Information Complexity — The Information-Theoretic Approach
 *
 * Reference: Chakrabarti, Shi, Wirth, Yao (2001); Bar-Yossef, Jayram,
 *            Kumar, Sivakumar (2004); Braverman (2012).
 *
 * Information complexity quantifies the amount of information that must
 * be revealed about the inputs during a communication protocol.
 *
 * For a distribution μ over X × Y, the information cost of protocol Π is:
 *   IC_μ(Π) = I(Π; X | Y) + I(Π; Y | X)
 * where I denotes mutual information and Π is the transcript.
 *
 * Theorem: D_μ(f) ≥ IC_μ(f) (information cost lower bounds distributional CC).
 * Theorem (Braverman 2012): R_pub(f) = Θ(IC(f)) up to log factors.
 *
 * This module implements information cost computation, mutual information
 * estimation, and the information-theoretic approach to direct sum theorems.
 *
 * Knowledge Coverage: L1 (Definitions), L2 (Core Concepts), L3 (Structures)
 *   L4 (Theorems: Information Cost Lower Bound, Braverman Compression)
 */

#ifndef INFO_COMPLEXITY_H
#define INFO_COMPLEXITY_H

#include "info_distributions.h"
#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================== *
 *  L1: Information-Theoretic Quantities — Definitions
 * ================================================================== */

/**
 * @brief Binary entropy: H(p) = -p log₂ p - (1-p) log₂(1-p).
 * Maximum is 1 bit at p=0.5. Returns 0 for p=0 or p=1.
 *
 * Reference: Cover & Thomas (2006), §2.1.
 */
double entropy_binary(double p);

/**
 * @brief Discrete entropy: H(P) = -Σ p_i log₂ p_i.
 * Measures the uncertainty in a discrete distribution.
 *
 * Reference: Cover & Thomas (2006), §2.1, Definition 2.1.
 */
double entropy_discrete(const double *probs, size_t n);

/**
 * @brief Joint entropy: H(X,Y) = -Σ p(x,y) log₂ p(x,y).
 * The entropy of the joint distribution of (X,Y).
 */
double entropy_joint(const double *joint, size_t nrows, size_t ncols);

/**
 * @brief Conditional entropy: H(X|Y) or H(Y|X).
 * H(X|Y) = Σ_y p(y) H(X|Y=y) = H(X,Y) - H(Y).
 *
 * Reference: Cover & Thomas (2006), §2.2.
 */
double conditional_entropy(const double *joint, size_t nrows, size_t ncols,
                           int conditioned_on);

/**
 * @brief Mutual information: I(X;Y) = H(X) + H(Y) - H(X,Y).
 * Measures the shared information between X and Y.
 * I(X;Y) = D_KL(p(x,y) || p(x)p(y)).
 *
 * Reference: Cover & Thomas (2006), §2.3.
 */
double mutual_information(const double *joint, size_t nrows, size_t ncols);

/**
 * @brief Kullback-Leibler divergence: D_KL(P||Q) = Σ p_i log₂(p_i/q_i).
 * Always non-negative (Gibbs' inequality). Returns -1.0 if q_i=0 while p_i>0.
 *
 * Reference: Cover & Thomas (2006), §2.3, Definition 2.5.
 */
double kl_divergence(const double *p, const double *q, size_t n);

/**
 * @brief Conditional mutual information: I(X;Y|Z) = H(X|Z) - H(X|Y,Z).
 * For a 3D joint distribution (nrows × ncols × nslabs).
 */
double conditional_mutual_info(const double *joint3d,
                               size_t nx, size_t ny, size_t nz);

/**
 * @brief Total correlation (multi-information): C(X₁,...,Xₙ) = Σ H(Xᵢ) - H(X₁,...,Xₙ).
 * Measures total redundancy in a multivariate distribution.
 */
double total_correlation(const double **marginals, size_t n_vars,
                         const size_t *domain_sizes,
                         const double *joint_probs, size_t joint_size);

/**
 * @brief Jensen-Shannon divergence: JSD(P||Q) = 0.5*D_KL(P||M) + 0.5*D_KL(Q||M),
 * where M = (P+Q)/2. Symmetric, bounded in [0, 1].
 */
double jensen_shannon_divergence(const double *p, const double *q, size_t n);

/* ================================================================== *
 *  L1: Information Cost — Core Definitions
 * ================================================================== */

/**
 * @brief A communication transcript: sequence of bits exchanged.
 *
 * Each position records who spoke (0=Alice, 1=Bob) and the bit value.
 * Transcripts are the fundamental observable of a communication protocol.
 *
 * Reference: Kushilevitz & Nisan (1997), Definition 1.1.
 */
typedef struct {
    uint8_t *bits;       /**< Sequence of bits exchanged */
    uint8_t *speakers;   /**< Who sent each bit (0=Alice, 1=Bob) */
    size_t capacity;     /**< Allocated capacity */
    size_t length;       /**< Current transcript length */
} cc_transcript_t;

cc_transcript_t *cc_transcript_create(size_t max_len);
void cc_transcript_destroy(cc_transcript_t *transcript);
void cc_transcript_append(cc_transcript_t *t, uint8_t bit, uint8_t speaker);
void cc_transcript_reset(cc_transcript_t *t);
cc_transcript_t *cc_transcript_clone(const cc_transcript_t *src);
bool cc_transcript_equal(const cc_transcript_t *a, const cc_transcript_t *b);
void cc_transcript_print(const cc_transcript_t *t, FILE *fp);
size_t cc_transcript_hash(const cc_transcript_t *t);
double cc_transcript_alice_fraction(const cc_transcript_t *t);

/**
 * @brief Information Cost contexts and estimation.
 *
 * IC_μ(Π) = I(Π; X | Y) + I(Π; Y | X)
 *
 * IC_ext_μ(Π) = I(Π; X, Y)  — external information cost
 * IC_int_μ(Π) = I(Π; X | Y) + I(Π; Y | X) — internal information cost
 *
 * Reference: Bar-Yossef, Jayram, Kumar, Sivakumar (2004).
 */
typedef void (*cc_input_sampler_t)(size_t *x, size_t *y, void *ctx);
typedef void (*cc_protocol_sim_t)(size_t x, size_t y, cc_transcript_t *out, void *ctx);

/**
 * @brief Estimate mutual information between transcript and inputs via
 * Monte Carlo simulation with adaptive histogram binning.
 *
 * Draws n_samples from the input distribution, runs protocol on each,
 * and computes the empirical mutual information I(Π; X, Y).
 *
 * @return Estimated information cost in bits (≥ 0.0).
 */
double ic_estimate(cc_input_sampler_t sampler,
                   cc_protocol_sim_t protocol,
                   size_t n_samples, void *ctx);

/**
 * @brief Multi-run IC estimation with standard error.
 *
 * Runs ic_estimate n_batches times and returns the mean ± standard error.
 *
 * @param mean  [out] Mean estimated IC.
 * @param std_err [out] Standard error of the mean.
 * @param n_batches Number of independent estimation runs.
 * @param n_samples_per_batch Samples per run.
 */
void ic_estimate_with_error(cc_input_sampler_t sampler,
                            cc_protocol_sim_t protocol,
                            size_t n_samples_per_batch, size_t n_batches,
                            void *ctx,
                            double *mean, double *std_err);

/**
 * @brief External information cost: IC_ext(Π) = I(Π; X, Y).
 * Measures total information leaked about both inputs jointly.
 *
 * By the chain rule: IC_ext = I(Π; X) + I(Π; Y|X).
 */
double ic_external(cc_input_sampler_t sampler,
                   cc_protocol_sim_t protocol,
                   size_t n_samples, void *ctx);

/**
 * @brief Internal information cost: IC_int(Π) = I(Π; X|Y) + I(Π; Y|X).
 *
 * The "standard" information cost—intuitively, what Alice learns about
 * Bob's input plus what Bob learns about Alice's input.
 */
double ic_internal(cc_input_sampler_t sampler,
                   cc_protocol_sim_t protocol,
                   size_t n_samples, void *ctx);

/**
 * @brief Prior-free information complexity:
 * IC(f, ε) = max_{μ} IC_μ(f, ε).
 *
 * Estimates the maximum information cost over all input distributions.
 * Implemented via distribution-optimizing Monte Carlo.
 */
double ic_prior_free(cc_input_sampler_t sampler,
                     cc_protocol_sim_t protocol,
                     size_t n_samples, size_t n_distributions, void *ctx);

/**
 * @brief Amortized information cost for k copies:
 * IC^k(f, ε) = IC(f^k, ε) / k.
 *
 * Computes info cost of computing f on k independent input pairs
 * and divides by k. The Direct Sum conjecture posits IC^k ≈ IC.
 */
double ic_amortized_k(cc_input_sampler_t sampler,
                      cc_protocol_sim_t protocol,
                      size_t k, size_t n_samples, void *ctx);

/* ================================================================== *
 *  L4: Information Complexity Theorems — Bound Computation
 * ================================================================== */

/**
 * @brief Braverman's compression theorem (STOC 2012 / JACM 2015):
 * Any protocol with information cost I can be compressed to a protocol
 * with communication O(I log I) while preserving the output distribution
 * up to statistical distance.
 *
 * Explicit bound: compressed CC ≤ C_const * I * log₂(I + e).
 * Using the constructive constant from Braverman-Garg (2014).
 *
 * @param ic    Information cost of the original protocol.
 * @param eps   Target statistical error (0 < eps < 1).
 * @return      Upper bound on compressed communication in bits.
 */
size_t braverman_compression_bound_eps(double ic, double eps);

/**
 * @brief Braverman compression bound with default ε = 0.01.
 */
size_t braverman_compression_bound(double ic);

/**
 * @brief Shannon's information-theoretic lower bound:
 * For any deterministic protocol Π computing f on distribution μ,
 *   D_μ(f) ≥ IC_μ(Π).
 * For randomized protocols: R_μ(f) ≥ IC_μ(Π) / 2.
 *
 * @param ic    Information cost.
 * @param randomized  true for randomized protocol bound.
 * @return      Lower bound on communication.
 */
size_t shannon_lower_bound_ext(double ic, bool randomized);

/**
 * @brief Shannon lower bound (deterministic version).
 */
size_t shannon_lower_bound(double ic);

/**
 * @brief Chain rule for information cost:
 * IC(Π₁∘Π₂) ≤ IC(Π₁) + IC(Π₂) where protocol Π₁∘Π₂ runs Π₁ then Π₂.
 * This is the subadditivity property essential for direct sum theorems.
 *
 * @return Upper bound: ic1 + ic2 (the additive chain rule bound).
 */
double ic_chain_rule_bound(double ic1, double ic2);

/**
 * @brief Data processing inequality for information cost:
 * If Π' is a "post-processing" of Π (i.e., transcript of Π' is a
 * function of Π's transcript), then IC(Π') ≤ IC(Π).
 *
 * @return True if data processing inequality holds for the given values.
 */
bool ic_data_processing_check(double ic_original, double ic_processed);

/* ================================================================== *
 *  L6: Information Complexity of Canonical Functions
 * ================================================================== */

/**
 * @brief Information complexity of canonical communication problems.
 *
 * These functions return the known asymptotic IC values:
 *   IC(EQ_n)      = O(log n)              — constant with hashing
 *   IC(DISJ_n)    = Θ(n)                  — linear lower bound
 *   IC(IP_n)      = Θ(n)                  — linear via rank argument
 *   IC(GT_n)      = Θ(log n)              — binary search
 *   IC(INDEX_n)   = Θ(n) for one-way      — asymmetric
 *   IC(MEDIAN_n)  = Θ(log n)              — binary search median
 *   IC(HAM_≤d)    = Θ(d log(n/d))         — bounded Hamming distance
 *   IC(MAJ_n)     = Θ(n)                  — majority
 */
double ic_eq(size_t n);
double ic_disj(size_t n);
double ic_ip2(size_t n);
double ic_gt(size_t n);
double ic_index(size_t n);
double ic_median(size_t n);
double ic_hamming_dist(size_t n, size_t d);
double ic_majority(size_t n);

/* ================================================================== *
 *  L5: Information Cost via Protocol Tree Analysis
 * ================================================================== */

/**
 * @brief Compute exact IC for a deterministic protocol tree on a given
 * joint distribution. Useful for verification of Monte Carlo estimates.
 *
 * @param protocol_tree  Encoding of the deterministic protocol.
 * @param joint          Joint distribution μ over X × Y.
 * @param nrows          |X|.
 * @param ncols          |Y|.
 * @return               Exact IC_μ(Π) in bits.
 */
double ic_exact_deterministic(const uint8_t *protocol_tree,
                              size_t tree_size,
                              const double *joint,
                              size_t nrows, size_t ncols);

/**
 * @brief Rectangle-based IC computation: for a partition of the communication
 * matrix into monochromatic rectangles, compute the IC as the sum over
 * rectangles of μ(R) * log₂(1/μ(R)).
 *
 * This is the combinatorial form of the IC lower bound.
 */
double ic_from_rectangle_partition(const double *rect_measures,
                                   size_t n_rectangles);

/**
 * @brief Entropy-based lower bound for IC: IC_μ(Π) ≥ H(f(X,Y) | Y) for
 * protocols where Alice speaks first and sends her input fully.
 *
 * This generalizes the fooling-set argument to the information-theoretic setting.
 */
double ic_entropy_lower_bound(const double *joint, size_t nrows, size_t ncols,
                              const uint8_t *f_outputs);

#ifdef __cplusplus
}
#endif

#endif /* INFO_COMPLEXITY_H */
