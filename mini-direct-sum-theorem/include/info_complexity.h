/**
 * @file info_complexity.h
 * @brief Information Complexity in Communication Complexity
 *
 * Reference: Bar-Yossef, Jayram, Kumar, Sivakumar (2004);
 *            Barak, Braverman, Chen, Rao (2010);
 *            Braverman, Rao (2011); Braverman (2012).
 *
 * Information complexity (IC) measures the amount of information
 * that a protocol reveals about the inputs, rather than the number
 * of bits exchanged. The key insight:
 *
 *   R(f) = Theta(IC(f))   for any Boolean function f
 *
 * That is, randomized communication complexity equals information
 * complexity (up to constant factors). This is the "IC = CC" paradigm
 * that revolutionized our understanding of direct sum and direct product.
 *
 * Definition: For a distribution mu on X x Y, the information cost
 *   IC_mu(Pi) = I(X ; Pi | Y) + I(Y ; Pi | X)
 * where Pi is the protocol transcript. The information complexity:
 *   IC_mu(f, eps) = inf{ IC_mu(Pi) : Pi computes f with error <= eps }
 *
 * Key properties:
 *   - IC(f^n) = n * IC(f)  (perfect additivity)
 *   - IC(f) <= R(f)        (trivial: information <= communication)
 *   - R(f) <= O(IC(f))     (compression theorem: communication <= O(IC))
 */

#ifndef INFO_COMPLEXITY_H
#define INFO_COMPLEXITY_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  L1: Information Complexity Definitions
 * ------------------------------------------------------------------ */

/**
 * @brief A protocol transcript: the sequence of bits exchanged.
 */
typedef struct {
    uint8_t *bits;          /**< Transcript bits */
    size_t   length;        /**< Number of bits in transcript */
    size_t   capacity;      /**< Allocated capacity */
} ic_transcript_t;

/**
 * @brief Create an empty transcript.
 */
ic_transcript_t *ic_transcript_create(void);

/**
 * @brief Destroy a transcript.
 */
void ic_transcript_destroy(ic_transcript_t *t);

/**
 * @brief Append a single bit to the transcript.
 */
void ic_transcript_append_bit(ic_transcript_t *t, uint8_t bit);

/**
 * @brief Append multiple bits.
 */
void ic_transcript_append_bits(ic_transcript_t *t,
                                const uint8_t *bits, size_t n);

/**
 * @brief Empirical distribution of transcripts for a given function.
 *
 * Collects statistics from multiple protocol runs to estimate
 * the mutual information between inputs and transcripts.
 */
typedef struct {
    size_t num_runs;            /**< Number of protocol runs recorded */
    size_t num_x;               /**< Number of distinct Alice inputs */
    size_t num_y;               /**< Number of distinct Bob inputs */
    size_t **count_xy_trans;    /**< count[x][y][transcript_hash] */
    size_t transcript_alphabet; /**< Number of distinct transcripts seen */
} ic_empirical_dist_t;

/**
 * @brief Create an empirical distribution collector.
 */
ic_empirical_dist_t *ic_empirical_dist_create(size_t num_x, size_t num_y);

/**
 * @brief Destroy empirical distribution.
 */
void ic_empirical_dist_destroy(ic_empirical_dist_t *dist);

/**
 * @brief Record a protocol run: input (x, y) produced transcript.
 */
void ic_empirical_dist_record(ic_empirical_dist_t *dist,
                               size_t x, size_t y,
                               const ic_transcript_t *transcript);

/* ------------------------------------------------------------------ *
 *  L2: Information Measures
 * ------------------------------------------------------------------ */

/**
 * @brief Compute the empirical entropy of a probability distribution.
 *
 * H(p) = -sum_i p_i * log_2(p_i).
 *
 * @param probs    Array of probabilities summing to 1.
 * @param n        Number of outcomes.
 * @return         Entropy in bits (0 if invalid).
 */
double ic_entropy(const double *probs, size_t n);

/**
 * @brief Compute the conditional entropy H(X | Y).
 *
 * @param joint_probs  Joint distribution P(X=x, Y=y), row-major.
 * @param num_x        Number of X outcomes.
 * @param num_y        Number of Y outcomes.
 * @return             H(X | Y) in bits.
 */
double ic_conditional_entropy(const double *joint_probs,
                               size_t num_x, size_t num_y);

/**
 * @brief Compute the mutual information I(X ; Y).
 *
 * I(X ; Y) = H(X) + H(Y) - H(X,Y)
 *          = sum_{x,y} P(x,y) * log_2( P(x,y) / (P(x)*P(y)) ).
 *
 * @param joint_probs  Joint distribution, row-major, sums to 1.
 * @param num_x        Number of X outcomes.
 * @param num_y        Number of Y outcomes.
 * @return             I(X ; Y) in bits.
 */
double ic_mutual_information(const double *joint_probs,
                              size_t num_x, size_t num_y);

/**
 * @brief Compute the information cost of a protocol.
 *
 * IC_mu(Pi) = I(X ; Pi | Y) + I(Y ; Pi | X)
 *
 * This measures how much the transcript reveals about each party's
 * input beyond what the other party already knows.
 *
 * @param dist  Empirical distribution from protocol runs.
 * @return      Estimated information cost in bits.
 */
double ic_information_cost(const ic_empirical_dist_t *dist);

/**
 * @brief Compute the external information cost.
 *
 * IC_ext(Pi) = I(X,Y ; Pi)
 * This is the information the transcript reveals about BOTH inputs.
 * Always >= internal IC, but easier to bound.
 *
 * @param dist  Empirical distribution.
 * @return      External information cost in bits.
 */
double ic_external_information_cost(const ic_empirical_dist_t *dist);

/* ------------------------------------------------------------------ *
 *  L3: Information Complexity of Specific Functions
 * ------------------------------------------------------------------ */

/**
 * @brief Compute IC(EQ_n): Information complexity of Equality.
 *
 * Known: IC(EQ_n) = Theta(1). EQ requires Omega(n) deterministic
 * communication but only O(1) information -- the protocol reveals
 * almost nothing about the inputs beyond their equality.
 *
 * @param n  Bit-string length.
 * @return   Estimate of IC(EQ_n).
 */
double ic_eq_complexity(size_t n);

/**
 * @brief Compute IC(DISJ_n): Information complexity of Disjointness.
 *
 * Known: IC(DISJ_n) = Theta(n). DISJ has maximal information complexity;
 * any protocol must reveal Omega(n) bits about the inputs.
 *
 * @param n  Universe size.
 * @return   Estimate of IC(DISJ_n).
 */
double ic_disj_complexity(size_t n);

/**
 * @brief Compute IC(IP_n): Information complexity of Inner Product.
 *
 * Known: IC(IP_n) = Theta(n). Like DISJ, IP has maximal IC.
 *
 * @param n  Bit-string length.
 * @return   Estimate of IC(IP_n).
 */
double ic_ip_complexity(size_t n);

/**
 * @brief Compute IC(GT_n): Information complexity of Greater-Than.
 *
 * Known: IC(GT_n) = Theta(log n). GT has sublinear information
 * complexity, which explains why amortized GT^n is cheap.
 *
 * @param n  Bit-string length.
 * @return   Estimate of IC(GT_n).
 */
double ic_gt_complexity(size_t n);

/**
 * @brief Information complexity of AND_n (n-bit AND of two bits).
 *
 * IC(AND_n) = Theta(1/n). Rare example with sub-constant IC.
 *
 * @param n  Number of bits.
 * @return   Estimate of IC(AND_n).
 */
double ic_and_n_complexity(size_t n);

/* ------------------------------------------------------------------ *
 *  L4: Theorems -- IC = CC and Compression
 * ------------------------------------------------------------------ */

/**
 * @brief The "IC = CC" theorem bound: R(f) >= IC(f).
 *
 * Trivial direction: communication >= information.
 * R_eps(f) >= IC_{mu,eps}(f) for any distribution mu.
 *
 * @param ic_f   Information complexity of f.
 * @param eps    Error parameter.
 * @return       Lower bound on R_eps(f).
 */
size_t ic_to_cc_lower_bound(double ic_f, double eps);

/**
 * @brief The Compression Theorem (Braverman 2012):
 *        R(f) <= O(IC(f) * log(IC(f))).
 *
 * Any protocol can be compressed so its communication is
 * close to its information content. This is the reverse direction
 * of IC = CC.
 *
 * @param ic_f        Information complexity of f.
 * @param eps         Error parameter.
 * @param input_size  log|X||Y| for overhead accounting.
 * @return            Upper bound on R_eps(f).
 */
size_t ic_to_cc_upper_bound(double ic_f, double eps, size_t input_size);

/**
 * @brief Information complexity additivity theorem.
 *
 * Theorem (Braverman-Rao 2011):
 *   IC_{mu^n}(f^n, eps) = n * IC_{mu}(f, eps/n).
 *
 * This exact additivity is the key to resolving the direct sum
 * question for randomized communication complexity.
 *
 * @param ic_f   Information complexity of f under mu.
 * @param n      Number of copies.
 * @param eps    Error parameter for f^n.
 * @return       n * ic_f.
 */
double ic_additivity_theorem(double ic_f, size_t n, double eps);

/**
 * @brief Chain rule for information complexity.
 *
 * For a protocol Pi running in rounds:
 *   IC(Pi) = sum_{r=1}^R I(X ; M_r | Y, M_1..M_{r-1}) + I(Y ; M_r | X, M_1..M_{r-1})
 *
 * This decomposes the information cost round by round.
 *
 * @param per_round_ic  Array of per-round information costs.
 * @param num_rounds    Number of rounds.
 * @return              Total IC = sum of per-round IC.
 */
double ic_chain_rule(const double *per_round_ic, size_t num_rounds);

/* ------------------------------------------------------------------ *
 *  L5: Algorithms -- Information Complexity Estimation
 * ------------------------------------------------------------------ */

/**
 * @brief Estimate IC by simulating many protocol runs.
 *
 * For a given function f and protocol strategy, run the protocol
 * on many random inputs and estimate the mutual information between
 * inputs and transcripts.
 *
 * @param f            Base function.
 * @param ctx          Context for f.
 * @param input_size   |X| = |Y|.
 * @param num_samples  Number of Monte Carlo samples.
 * @param IC_out       Output: estimated information complexity.
 * @return             true on success.
 */
bool ic_estimate_monte_carlo(bool (*f)(size_t, size_t, void*),
                              void *ctx, size_t input_size,
                              size_t num_samples, double *IC_out);

/**
 * @brief Upper bound IC via the rectangle partition method.
 *
 * Given a partition of the communication matrix into monochromatic
 * rectangles, the information cost is bounded by the entropy of
 * the rectangle distribution.
 *
 * @param f           Base function.
 * @param ctx         Context for f.
 * @param input_size  |X| = |Y|.
 * @param IC_upper    Output: upper bound on IC.
 * @return            true on success.
 */
bool ic_upper_bound_rectangle(bool (*f)(size_t, size_t, void*),
                               void *ctx, size_t input_size,
                               double *IC_upper);

/**
 * @brief Simulate the Braverman-Rao compression protocol.
 *
 * Given a protocol with information cost IC, compress its
 * transcripts to roughly IC bits per run using public randomness
 * and rejection sampling.
 *
 * @param transcript  Original (uncompressed) transcript.
 * @param ic_target   Target information cost.
 * @param seed        Shared random seed.
 * @param compressed  Output: compressed transcript.
 * @return            true on success.
 */
bool ic_compress_transcript(const ic_transcript_t *transcript,
                             double ic_target, uint64_t seed,
                             ic_transcript_t *compressed);

/* ------------------------------------------------------------------ *
 *  L6: Information Complexity under Input Distributions
 * ------------------------------------------------------------------ */

/**
 * @brief Generate a uniform input distribution.
 *
 * Fills the joint probability matrix with P(x,y) = 1/(num_x*num_y)
 * for the product uniform distribution.
 *
 * @param joint_out  Output: joint distribution (caller allocates).
 * @param num_x      Number of Alice's inputs.
 * @param num_y      Number of Bob's inputs.
 */
void ic_uniform_distribution(double *joint_out, size_t num_x, size_t num_y);

/**
 * @brief Generate a product distribution mu_X x mu_Y.
 *
 * @param mu_x       Marginal over X (size num_x, sums to 1).
 * @param mu_y       Marginal over Y (size num_y, sums to 1).
 * @param num_x      |X|.
 * @param num_y      |Y|.
 * @param joint_out  Output: joint distribution (caller allocates).
 */
void ic_product_distribution(const double *mu_x, const double *mu_y,
                              size_t num_x, size_t num_y,
                              double *joint_out);

/**
 * @brief Worst-case (hardest) distribution for information complexity.
 *
 * For many functions, the uniform distribution is approximately
 * the hardest. For others (like TRIBES), a non-uniform distribution
 * maximizes IC.
 *
 * @param f           Base function.
 * @param ctx         Context for f.
 * @param input_size  |X| = |Y|.
 * @param joint_out   Output: hardest joint distribution found.
 * @param max_ic_out  Output: IC under this distribution.
 * @return            true on success.
 */
bool ic_find_hardest_distribution(bool (*f)(size_t, size_t, void*),
                                   void *ctx, size_t input_size,
                                   double *joint_out, double *max_ic_out);

#ifdef __cplusplus
}
#endif

#endif /* INFO_COMPLEXITY_H */
