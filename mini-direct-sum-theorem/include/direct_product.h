/**
 * @file direct_product.h
 * @brief Direct Product Theorems in Communication Complexity
 *
 * Reference: Shaltiel (2003); Raz (1998); Klauck, Spalek, de Wolf (2007);
 *            Jain, Pereszlenyi, Yao (2012); Sherstov (2008).
 *
 * A direct product theorem states: if computing f once with error <= 1/3
 * requires C bits of communication, then computing n independent copies
 * with overall success probability >= 2/3 requires Omega(n * C) bits.
 *
 * This is stronger than direct sum: not only must total communication
 * grow linearly with n, but the success probability in computing ALL
 * copies correctly drops exponentially unless communication scales up.
 *
 * Key results:
 *   - Raz (1998): Direct product for randomized CC with communication
 *                  matrices (discrepancy method).
 *   - Shaltiel (2003): Direct product via generalized discrepancy.
 *   - Sherstov (2008): Pattern matrix method for direct product.
 *   - Jain et al. (2012): Direct product for bounded-round protocols.
 *
 * Formally, a strong direct product theorem for f: X x Y -> {0,1}:
 *   If R_{1/3}(f) >= c, then for any protocol computing f^n with
 *   success probability >= (2/3)^n, the communication is >= Omega(n*c).
 */

#ifndef DIRECT_PRODUCT_H
#define DIRECT_PRODUCT_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  L1: Direct Product Definitions
 * ------------------------------------------------------------------ */

/**
 * @brief A direct product instance: n independent copies of f
 *        with a global success requirement.
 *
 * Unlike direct sum (where we care about total communication cost),
 * direct product additionally tracks the probability of correctly
 * computing all n outputs simultaneously.
 */
typedef struct {
    size_t     n;              /**< Number of copies */
    size_t     input_size;     /**< Size of each input domain */
    bool     (*base_func)(size_t x, size_t y, void *ctx);
    void      *func_ctx;       /**< Context for base_func */
    double     target_success; /**< Target overall success probability */
} dp_instance_t;

/**
 * @brief Create a direct product instance.
 *
 * @param n               Number of copies.
 * @param input_size      |X| = |Y|.
 * @param func            Base function f.
 * @param ctx             Context for f.
 * @param target_success  Target success prob (e.g., 2/3 for standard).
 * @return                Newly allocated instance.
 */
dp_instance_t *dp_instance_create(size_t n, size_t input_size,
                                   bool (*func)(size_t, size_t, void*),
                                   void *ctx, double target_success);

/**
 * @brief Destroy a direct product instance.
 */
void dp_instance_destroy(dp_instance_t *inst);

/* ------------------------------------------------------------------ *
 *  L2: Direct Product Theorems -- Statement and Bounds
 * ------------------------------------------------------------------ */

/**
 * @brief Raz's direct product theorem (1998):
 *
 * If R_{rho}(f) >= c (randomized CC with error rho), then any
 * protocol computing f^n with overall success probability
 * >= (1-rho+eps)^n requires communication >= Omega(eps^4 * n * c).
 *
 * This function computes the lower bound given the base parameters.
 *
 * @param base_cc    Randomized CC of f (R_{rho}(f)).
 * @param n          Number of copies.
 * @param rho        Base error probability (typically 1/3).
 * @param eps        Advantage over random guessing.
 * @return           Lower bound on communication for f^n.
 */
size_t dp_raz_lower_bound(size_t base_cc, size_t n,
                           double rho, double eps);

/**
 * @brief Klauck-Spalek-de Wolf direct product (2007):
 *
 * Stronger bound using the rectangle decomposition method.
 * For any Boolean f with randomized CC >= c:
 *   computing f^n correctly on >= (2/3)^n fraction of inputs
 *   requires Omega(n * c / log|X||Y|) communication.
 *
 * @param base_cc     Randomized CC of f.
 * @param n           Number of copies.
 * @param input_size  |X| = |Y|.
 * @return            Lower bound on communication for f^n.
 */
size_t dp_ksw_lower_bound(size_t base_cc, size_t n, size_t input_size);

/**
 * @brief Sherstov's pattern matrix direct product (2008):
 *
 * For pattern matrix functions (composed functions F o g^n),
 * the direct product theorem holds with NO loss in parameters:
 *   R_{delta^n}(F o g^n) >= Omega(n * R_{1/3}(F o g)).
 *
 * This is the strongest known form: exponentially small success
 * probability requires linear communication.
 *
 * @param base_cc     Randomized CC of base pattern function.
 * @param n           Number of copies (note: pattern matrix has n built in).
 * @param delta       Base success threshold (e.g., 2/3).
 * @return            Lower bound.
 */
size_t dp_sherstov_lower_bound(size_t base_cc, size_t n, double delta);

/* ------------------------------------------------------------------ *
 *  L3: Mathematical Structures -- Error Amplification
 * ------------------------------------------------------------------ */

/**
 * @brief Error reduction via direct product: computes the number
 *        of repetitions needed to amplify error from eps_in to eps_out.
 *
 * Standard Chernoff: repeating a protocol k times independently
 * and taking majority vote reduces error from eps to exp(-Omega(k)).
 *
 * For direct product (computing ALL correctly): the error per copy
 * must be O(1/n). This relates to the union bound.
 *
 * @param eps_in   Initial error probability.
 * @param eps_out  Target error probability.
 * @param n        Number of independent computations.
 * @return         Number of repetitions needed.
 */
size_t dp_error_amplification_reps(double eps_in, double eps_out, size_t n);

/**
 * @brief Success probability under independent repetition.
 *
 * If each copy succeeds with probability p, the probability that
 * all n copies succeed is at most p^n (by independence).
 *
 * This is the trivial bound; direct product theorems show that
 * this is essentially the best possible without extra communication.
 *
 * @param p   Success probability per copy.
 * @param n   Number of copies.
 * @return    p^n.
 */
double dp_independent_success_prob(double p, size_t n);

/**
 * @brief Compute the trade-off curve: success probability vs communication.
 *
 * Given a protocol achieving communication C and success s on f,
 * what combinations (C^n, s^n) are achievable on f^n?
 *
 * The naive independent protocol gives C^n = n*C, s^n = s^n.
 * Direct product theorems give lower bounds on C^n given s^n.
 *
 * @param C          Communication for f.
 * @param s          Success probability for f.
 * @param n          Number of copies.
 * @param C_n_out    Output: achievable communication for f^n.
 * @param s_n_out    Output: achievable success probability for f^n.
 */
void dp_tradeoff_curve(size_t C, double s, size_t n,
                        double *C_n_out, double *s_n_out);

/* ------------------------------------------------------------------ *
 *  L4: Theorems -- XOR Lemmas and Hardness Amplification
 * ------------------------------------------------------------------ */

/**
 * @brief Yao's XOR Lemma (1982):
 *
 * Computing the XOR of n independent copies of f is essentially
 * as hard as computing all n copies.
 *
 * Formally, if f is delta-hard (any protocol with communication <= c
 * succeeds with probability <= 1-delta), then XOR_n(f) is
 * (1/2 + (1-delta)^n)-hard for protocols with communication <= n*c/2.
 *
 * The XOR lemma is a cornerstone of hardness amplification.
 *
 * @param delta       Hardness parameter of f.
 * @param n           Number of XOR-ed copies.
 * @param base_cc     Communication bound for f.
 * @return            Communication lower bound for XOR_n(f).
 */
size_t dp_xor_lemma_bound(double delta, size_t n, size_t base_cc);

/**
 * @brief Direct product for distributional communication complexity.
 *
 * For distributional CC with error eps under distribution mu:
 *   computing f^n correctly with prob >= (1-eps+gamma)^n under mu^n
 *   requires Omega(gamma^3 * n * D_{mu,eps}(f)).
 *
 * @param D_mu_f   Distributional complexity of f under mu.
 * @param n        Number of copies.
 * @param eps      Error parameter.
 * @param gamma    Advantage over random.
 * @return         Lower bound for f^n.
 */
size_t dp_distributional_direct_product(size_t D_mu_f, size_t n,
                                         double eps, double gamma);

/**
 * @brief Direct product theorem for quantum communication complexity.
 *
 * Extends the classical direct product to the quantum setting.
 * (Klauck-Spalek-de Wolf 2007, Sherstov 2008).
 *
 * @param Q_f   Quantum communication complexity of f.
 * @param n     Number of copies.
 * @return      Lower bound on Q(f^n).
 */
size_t dp_quantum_direct_product(size_t Q_f, size_t n);

/* ------------------------------------------------------------------ *
 *  L5: Algorithms -- Direct Product Protocol Strategies
 * ------------------------------------------------------------------ */

/**
 * @brief Independent repetition strategy for direct product.
 *
 * Run n independent protocols for f, each with success probability p.
 * Overall success = p^n. Communication = n * cost_per_copy.
 *
 * This is the trivial baseline.
 *
 * @param inst           Direct product instance.
 * @param cost_per_copy  Communication per copy.
 * @param outputs        Array of n output bools (pre-allocated).
 * @param total_cost     Output: total communication used.
 * @return               true on success.
 */
bool dp_protocol_independent(const dp_instance_t *inst,
                              size_t cost_per_copy,
                              bool *outputs,
                              size_t *total_cost);

/**
 * @brief Adaptive repetition: adjust communication based on
 *        previous outcomes to target a specific success probability.
 *
 * More efficient than independent repetition when the target
 * success probability is high but not extreme.
 *
 * @param inst      Direct product instance.
 * @param outputs   Array of n output bools (pre-allocated).
 * @param total_cost Output: total communication used.
 * @return          true on success.
 */
bool dp_protocol_adaptive(const dp_instance_t *inst,
                           bool *outputs,
                           size_t *total_cost);

/**
 * @brief Majority-vote amplification protocol.
 *
 * For each of the n copies, run k independent sub-protocols and
 * take majority vote. Total runs = n*k. Communication = n*k*cost_per_try.
 *
 * The error per copy drops exponentially in k (Chernoff bound).
 *
 * @param inst          Direct product instance.
 * @param cost_per_try  Communication per sub-protocol run.
 * @param k             Number of sub-protocols per copy.
 * @param outputs       Array of n output bools (pre-allocated).
 * @param total_cost    Output: total communication.
 * @return              true on success.
 */
bool dp_protocol_majority_vote(const dp_instance_t *inst,
                                size_t cost_per_try, size_t k,
                                bool *outputs,
                                size_t *total_cost);

/* ------------------------------------------------------------------ *
 *  L6: Canonical Hard Functions under Direct Product
 * ------------------------------------------------------------------ */

/**
 * @brief Direct product hardness for EQ (Equality).
 *
 * R(EQ^n) = O(n) (batch hashing works), so direct product
 * does NOT amplify EQ's hardness. EQ is easy under direct product.
 *
 * @param n     Number of copies.
 * @return      Randomized CC of EQ^n with error 1/3.
 */
size_t dp_eq_n_hardness(size_t n);

/**
 * @brief Direct product hardness for DISJ (Disjointness).
 *
 * R(DISJ^n) = Theta(n^2). DISJ is hard under direct product:
 * the communication grows quadratically with n.
 *
 * @param n     Number of copies.
 * @return      Randomized CC of DISJ^n with error 1/3.
 */
size_t dp_disj_n_hardness(size_t n);

/**
 * @brief Direct product hardness for IP (Inner Product).
 *
 * R(IP^n) = Theta(n^2). IP has maximal hardness amplification.
 *
 * @param n     Number of copies.
 * @return      Randomized CC of IP^n with error 1/3.
 */
size_t dp_ip_n_hardness(size_t n);

/**
 * @brief Compute the direct product exponent beta where
 *        success probability of f^n <= (max_success)^(n^beta).
 *
 * beta > 0: hardness amplifies
 * beta = 0: no amplification beyond independent repetition
 *
 * @param observed_success  Array of best success probs for k copies.
 * @param n_samples         Number of samples (>= 2).
 * @return                  Estimated beta exponent.
 */
double dp_hardness_amplification_exponent(const double *observed_success,
                                           size_t n_samples);

#ifdef __cplusplus
}
#endif

#endif /* DIRECT_PRODUCT_H */
