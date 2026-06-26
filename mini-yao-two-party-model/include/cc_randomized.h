/**
 * @file cc_randomized.h
 * @brief Randomized Communication Complexity (L2, L3)
 *
 * Reference: Kushilevitz & Nisan (1997), Chapters 2–3.
 *            Yao (1983), "Lower Bounds by Probabilistic Arguments".
 *
 * In the randomized model, Alice and Bob have access to random bits.
 * Two variants:
 *   - Public coins (R_pub): Both see the same random string.
 *   - Private coins (R_pri): Each has their own random string.
 *
 * Fundamental Theorem (Newman 1991):
 *   Any protocol with public coins can be simulated with private coins
 *   at an additive cost of O(log n + log(1/ε)) bits.
 *
 *   Hence: R_pri(f) ≤ R_pub(f) + O(log n + log(1/ε)).
 *
 * Yao's Minimax Principle (Yao 1977):
 *   The randomized complexity of f equals the distributional complexity
 *   of f under the worst-case input distribution:
 *       R_pub(f) = max_{μ} D_μ(f)
 *   where D_μ(f) is the minimum communication of a deterministic
 *   protocol that errs with probability ≤ ε under distribution μ.
 *
 * Knowledge Coverage:
 *   L2 (Core Concepts): Public vs private coins, error models
 *   L3 (Math Structures): Probability spaces, distributional complexity
 *   L4 (Fundamental Laws): Newman's theorem, Yao's minimax principle
 */

#ifndef CC_RANDOMIZED_H
#define CC_RANDOMIZED_H

#include "cc_protocol.h"
#include "cc_lower_bounds.h"
#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  L2: Error Models
 * ------------------------------------------------------------------ */

/**
 * @brief Error model for randomized protocols.
 *
 * - TWO_SIDED: Pr[protocol(x,y) ≠ f(x,y)] ≤ ε
 * - ONE_SIDED_FALSE_POS: If f(x,y)=0, protocol always returns 0.
 *   If f(x,y)=1, Pr[return 0] ≤ ε.
 * - ONE_SIDED_FALSE_NEG: Symmetric to above.
 */
typedef enum {
    CC_ERROR_TWO_SIDED         = 0,
    CC_ERROR_ONE_SIDED_FALSE_POS = 1,
    CC_ERROR_ONE_SIDED_FALSE_NEG = 2,
} cc_error_model_t;

/**
 * @brief Configuration for a randomized protocol.
 */
typedef struct {
    cc_error_model_t error_model;  /**< Error model type */
    double epsilon;                /**< Error probability bound (e.g., 1/3) */
    size_t min_success_prob;       /**< Minimum success probability (1 - ε) */
} cc_randomized_config_t;

/* ------------------------------------------------------------------ *
 *  L2: Random Tape — source of randomness
 * ------------------------------------------------------------------ */

/**
 * @brief A random tape: a shared or private sequence of random bits.
 *
 * In practice, we simulate randomness with a pseudorandom generator
 * (xoshiro256** here) for reproducibility.
 */
typedef struct {
    uint64_t state[4];    /**< PRNG state (xoshiro256**) */
    size_t   bits_used;   /**< Bits consumed so far */
    size_t   max_bits;    /**< Maximum bits available (0 = unlimited) */
} cc_random_tape_t;

/**
 * @brief Initialize a random tape with a given seed.
 *
 * @param seed  64-bit seed for the PRNG.
 */
void cc_random_tape_init(cc_random_tape_t *tape, uint64_t seed);

/**
 * @brief Generate a random bit from the tape.
 */
bool cc_random_tape_bit(cc_random_tape_t *tape);

/**
 * @brief Generate a random integer in [0, max).
 */
uint64_t cc_random_tape_int(cc_random_tape_t *tape, uint64_t max);

/**
 * @brief Generate a random n-bit integer.
 */
uint64_t cc_random_tape_nbits(cc_random_tape_t *tape, size_t nbits);

/**
 * @brief Reset the tape to a known state (for private → public reduction).
 */
void cc_random_tape_reset(cc_random_tape_t *tape, uint64_t seed);

/* ------------------------------------------------------------------ *
 *  L2: Public-Coin Randomized Protocol
 * ------------------------------------------------------------------ */

/**
 * @brief A public-coin randomized protocol.
 *
 * Alice and Bob both see a shared random string R. They then execute
 * a deterministic protocol P_R (which depends on R). The total
 * communication cost includes the description of P_R if it's adaptive.
 *
 * For fixed-cost protocols: the deterministic protocol structure is
 * fixed, and randomness only affects which messages are sent.
 */
typedef struct {
    cc_protocol_t *base_protocol;     /**< Underlying deterministic protocol */
    cc_randomized_config_t config;    /**< Error model and tolerance */
    double empirical_error;           /**< Measured error from last run */
    size_t num_trials;                /**< Number of Monte Carlo trials run */
} cc_public_coin_protocol_t;

/**
 * @brief Create a public-coin randomized protocol from a deterministic one.
 */
cc_public_coin_protocol_t *cc_public_coin_create(
    cc_protocol_t *base, const cc_randomized_config_t *config);

void cc_public_coin_destroy(cc_public_coin_protocol_t *proto);

/**
 * @brief Run the randomized protocol on input (x, y) with shared tape.
 *
 * The protocol executes the base deterministic protocol, but the
 * strategies may consult the shared random tape.
 *
 * @return Output bit (0 or 1).
 */
uint8_t cc_public_coin_execute(const cc_public_coin_protocol_t *proto,
                               size_t x, size_t y,
                               cc_random_tape_t *shared_tape,
                               void *ctx);

/**
 * @brief Estimate the error probability of the randomized protocol
 *        by Monte Carlo simulation over random inputs and tapes.
 *
 * @param nrows       Number of Alice inputs.
 * @param ncols       Number of Bob inputs.
 * @param f           The ground-truth function.
 * @param num_trials  Number of Monte Carlo trials.
 * @param ctx         Context for f.
 * @return            Estimated error probability.
 */
double cc_public_coin_estimate_error(
    const cc_public_coin_protocol_t *proto,
    size_t nrows, size_t ncols, cc_func_t f,
    size_t num_trials, void *ctx);

/* ------------------------------------------------------------------ *
 *  L3: Private-Coin Randomized Protocol
 * ------------------------------------------------------------------ */

/**
 * @brief A private-coin randomized protocol.
 *
 * Alice and Bob each have their own independent random tapes.
 * Communication is still over the protocol tree, but each player's
 * strategy may depend on their private randomness.
 */
typedef struct {
    cc_protocol_t *base_protocol;
    cc_randomized_config_t config;
    cc_random_tape_t alice_tape;
    cc_random_tape_t bob_tape;
} cc_private_coin_protocol_t;

cc_private_coin_protocol_t *cc_private_coin_create(
    cc_protocol_t *base, const cc_randomized_config_t *config);

void cc_private_coin_destroy(cc_private_coin_protocol_t *proto);

uint8_t cc_private_coin_execute(const cc_private_coin_protocol_t *proto,
                                 size_t x, size_t y, void *ctx);

double cc_private_coin_estimate_error(
    const cc_private_coin_protocol_t *proto,
    size_t nrows, size_t ncols, cc_func_t f,
    size_t num_trials, void *ctx);

/* ------------------------------------------------------------------ *
 *  L4: Newman's Theorem — Private vs Public Coins
 *
 *  Theorem (Newman 1991): For any Boolean function f on n-bit inputs,
 *  any public-coin protocol with error ε can be simulated by a
 *  private-coin protocol with error ε + δ using an additional
 *  O(log n + log(1/δ)) bits of communication.
 *
 *  The construction uses a small-bias sample space (almost pairwise
 *  independent hash functions) to derandomize the public randomness.
 * ------------------------------------------------------------------ */

/**
 * @brief Convert a public-coin protocol to a private-coin protocol
 *        using Newman's simulation.
 *
 * The key idea: Alice picks the public random string (using her private
 * randomness) and sends it to Bob.  This requires O(log(n/δ²)) bits
 * when using an ε-net over the randomness space.
 *
 * @param pub         Public-coin protocol.
 * @param n           Input size in bits.
 * @param delta       Additional error tolerance.
 * @return            Private-coin protocol simulating pub.
 */
cc_private_coin_protocol_t *cc_newman_simulation(
    const cc_public_coin_protocol_t *pub,
    size_t n, double delta);

/* ------------------------------------------------------------------ *
 *  L4: Yao's Minimax Principle
 *
 *  Yao's Principle states that the randomized communication complexity
 *  equals the distributional complexity under the hardest distribution:
 *
 *      R_ε^{pub}(f) = max_μ  D_ε^μ(f)
 *
 *  where D_ε^μ(f) is the minimum depth of a deterministic protocol
 *  achieving error ≤ ε when inputs are drawn from distribution μ.
 *
 *  This transforms proving randomized lower bounds into a distributional
 *  problem: exhibit a hard distribution μ such that every deterministic
 *  protocol with small communication errs on μ with probability > ε.
 * ------------------------------------------------------------------ */

/**
 * @brief Distributional communication complexity: find the best
 *        deterministic protocol for a given input distribution.
 *
 * @param mat    Communication matrix.
 * @param dist   Input distribution μ over X × Y.
 * @param epsilon  Allowed error.
 * @param max_depth  Maximum protocol depth to search.
 * @return       D_ε^μ(f) — the distributional complexity.
 */
size_t cc_distributional_complexity(const cc_matrix_t *mat,
                                    const cc_distribution_t *dist,
                                    double epsilon,
                                    size_t max_depth);

/**
 * @brief Apply Yao's Principle: search for a hard distribution.
 *
 * Generates a set of candidate distributions and computes
 * max_μ D_ε^μ(f) as a lower bound on R_ε^{pub}(f).
 */
size_t cc_yao_principle_lower_bound(const cc_matrix_t *mat,
                                     double epsilon,
                                     size_t max_depth,
                                     size_t num_distributions);

/* ------------------------------------------------------------------ *
 *  L3 / L5: Small-Bias Spaces and Derandomization
 *
 *  ε-biased sample spaces are fundamental tools in randomized
 *  protocols and the Newman simulation.
 * ------------------------------------------------------------------ */

/**
 * @brief Generate an ε-biased sample space of size Ω(n²/ε²).
 *
 * Using the Naor-Naor (1990) construction via random walks on
 * expanders, we produce a set of t-bit strings such that for any
 * non-empty subset S ⊆ [t],
 *     |Pr_{r∈D}[⊕_{i∈S} r_i = 1] - 1/2| ≤ ε.
 *
 * This is the key ingredient for reducing public coins to private coins.
 *
 * @param t          Length of bit strings.
 * @param epsilon    Bias parameter.
 * @param num_strings Output: number of strings generated.
 * @return           Array of t-bit strings (each as uint64_t array).
 */
uint64_t **cc_epsilon_biased_space(size_t t, double epsilon,
                                    size_t *num_strings);

/**
 * @brief Verify that a sample space is ε-biased.
 *
 * @return Maximum observed bias across all non-empty subsets.
 */
double cc_verify_bias(const uint64_t **strings, size_t num_strings, size_t t);

#ifdef __cplusplus
}
#endif

#endif /* CC_RANDOMIZED_H */
