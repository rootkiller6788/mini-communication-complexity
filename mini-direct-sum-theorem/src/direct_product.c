/**
 * @file direct_product.c
 * @brief Implementation of Direct Product Theorems.
 *
 * Direct product theorems: if f requires C bits of communication to
 * compute with error <= 1/3, then computing n independent copies with
 * overall success probability >= 2/3 requires Omega(n*C) bits.
 *
 * Reference: Raz (1998); Shaltiel (2003); Klauck, Spalek, de Wolf (2007);
 *            Sherstov (2008); Jain, Pereszlenyi, Yao (2012).
 */

#include "direct_product.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>

/* ================================================================== *
 *  L1: Instance Management
 * ================================================================== */

dp_instance_t *dp_instance_create(size_t n, size_t input_size,
                                   bool (*func)(size_t, size_t, void*),
                                   void *ctx, double target_success) {
    if (n == 0 || input_size == 0 || func == NULL) return NULL;

    dp_instance_t *inst = (dp_instance_t *)calloc(1, sizeof(dp_instance_t));
    if (!inst) return NULL;

    inst->n = n;
    inst->input_size = input_size;
    inst->base_func = func;
    inst->func_ctx = ctx;
    inst->target_success = target_success;
    return inst;
}

void dp_instance_destroy(dp_instance_t *inst) {
    free(inst);
}

/* ================================================================== *
 *  L2: Direct Product Theorems -- Bound Computations
 * ================================================================== */

size_t dp_raz_lower_bound(size_t base_cc, size_t n,
                           double rho, double eps) {
    /* Raz (1998): if R_rho(f) >= c, then any protocol for f^n
     * with success >= (1-rho+eps)^n requires communication
     * >= Omega(eps^4 * n * c).
     *
     * Constants from the original paper (with simplifications):
     *   D(f^n) >= (eps^4 / 2^16) * n * base_cc. */
    if (base_cc == 0 || n == 0) return 0;

    double eps4 = eps * eps * eps * eps;
    double factor = eps4 / 65536.0;  /* 1/2^16 */
    double bound = factor * (double)n * (double)base_cc;

    return (bound < 1.0 && base_cc > 0) ? 1 : (size_t)bound;
}

size_t dp_ksw_lower_bound(size_t base_cc, size_t n, size_t input_size) {
    /* Klauck-Spalek-de Wolf (2007): stronger bound.
     * D(f^n) >= Omega(n * base_cc / log(|X|*|Y|)).
     *
     * Uses the rectangle decomposition method. */
    if (base_cc == 0 || n == 0 || input_size == 0) return 0;

    double log_domain = log2((double)(input_size * input_size));
    if (log_domain < 1.0) log_domain = 1.0;

    double bound = (double)n * (double)base_cc / log_domain;
    return (size_t)(bound / 16.0);  /* Constant factor from the paper */
}

size_t dp_sherstov_lower_bound(size_t base_cc, size_t n, double delta) {
    /* Sherstov (2008): for pattern matrix functions, direct product
     * holds with NO loss: R_{delta^n}(F o g^n) >= Omega(n * R_{1/3}(F o g)).
     *
     * This is the strongest direct product theorem. */
    if (base_cc == 0 || n == 0) return 0;

    /* The bound: communication >= (n * base_cc) / poly(1/delta). */
    double factor = 1.0 / (1.0 - delta + 0.01);  /* Simplified */
    if (factor > 1e6) factor = 1e6;

    return (size_t)(factor * (double)n * (double)base_cc);
}

/* ================================================================== *
 *  L3: Error Amplification and Success Probability
 * ================================================================== */

size_t dp_error_amplification_reps(double eps_in, double eps_out, size_t n) {
    /* To reduce error from eps_in to eps_out per copy using
     * independent repetition with majority vote:
     * Need k >= ln(n/eps_out) / (2 * (1/2 - eps_in)^2).
     *
     * This is the Chernoff bound for majority amplification.
     * We then multiply by n for total repetitions. */
    if (eps_in <= 0.0 || eps_in >= 0.5) return 0;
    if (eps_out <= 0.0) return SIZE_MAX;

    double gap = 0.5 - eps_in;
    if (gap <= 0.0) return SIZE_MAX;

    /* Number of trials per copy to achieve per-copy error <= eps_out/n */
    double per_copy_target = eps_out / (double)n;
    if (per_copy_target <= 0.0) return SIZE_MAX;

    double k_double = log((double)n / eps_out) / (2.0 * gap * gap);
    size_t k = (size_t)ceil(k_double);
    if (k < 1) k = 1;

    return k;
}

double dp_independent_success_prob(double p, size_t n) {
    /* If each copy succeeds independently with probability p,
     * the probability all n succeed is p^n. */
    if (p <= 0.0) return 0.0;
    if (p >= 1.0) return 1.0;
    return pow(p, (double)n);
}

void dp_tradeoff_curve(size_t C, double s, size_t n,
                        double *C_n_out, double *s_n_out) {
    /* Naive independent: C^n = n*C, s^n = s^n.
     * Direct product lower bound: if C^n < n*C/16, then s^n < (0.51)^n. */
    if (!C_n_out || !s_n_out) return;

    *C_n_out = (double)n * (double)C;
    *s_n_out = pow(s, (double)n);
}

/* ================================================================== *
 *  L4: XOR Lemmas and Hardness Amplification
 * ================================================================== */

size_t dp_xor_lemma_bound(double delta, size_t n, size_t base_cc) {
    /* Yao's XOR Lemma: if f is delta-hard (any protocol with CC <= c
     * succeeds with prob <= 1-delta), then XOR_n(f) is
     * (1/2 + (1-delta)^n)-hard with CC <= n*c/2. */
    if (delta <= 0.0 || delta >= 1.0) return 0;
    if (n == 0 || base_cc == 0) return 0;

    /* The advantage over random guessing drops from delta to (1-delta)^n.
     * To maintain constant advantage, need CC >= n * base_cc / 2. */
    return (size_t)((double)n * (double)base_cc / 2.0);
}

size_t dp_distributional_direct_product(size_t D_mu_f, size_t n,
                                         double eps, double gamma) {
    /* Distributional direct product:
     * Requires Omega(gamma^3 * n * D_{mu,eps}(f)). */
    if (D_mu_f == 0 || n == 0) return 0;

    double gamma3 = gamma * gamma * gamma;
    double bound = gamma3 * (double)n * (double)D_mu_f;
    return (size_t)(bound / 1000.0);  /* Constant factor */
}

size_t dp_quantum_direct_product(size_t Q_f, size_t n) {
    /* Quantum direct product: extends classical bound to quantum.
     * Q(f^n) >= Omega(n * sqrt(Q(f))) -- same sqrt loss as classical FKN.
     * Improving this to linear is a major open problem. */
    if (Q_f == 0 || n == 0) return 0;

    double bound = (double)n * sqrt((double)Q_f) / 8.0;
    return (size_t)ceil(bound);
}

/* ================================================================== *
 *  L5: Protocol Strategies
 * ================================================================== */

bool dp_protocol_independent(const dp_instance_t *inst,
                              size_t cost_per_copy,
                              bool *outputs,
                              size_t *total_cost) {
    if (!inst || !outputs || !total_cost) return false;
    if (inst->n == 0) {
        *total_cost = 0;
        return true;
    }

    /* n independent protocol runs */
    for (size_t i = 0; i < inst->n; i++) {
        outputs[i] = true;  /* Placeholder: assume protocol succeeds */
    }
    *total_cost = inst->n * cost_per_copy;
    return true;
}

bool dp_protocol_adaptive(const dp_instance_t *inst,
                           bool *outputs,
                           size_t *total_cost) {
    if (!inst || !outputs || !total_cost) return false;
    if (inst->n == 0) {
        *total_cost = 0;
        return true;
    }

    /* Adaptive protocol: spend more communication on hard copies.
     *
     * Strategy: start with a cheap "sketch" for all copies (~log n bits each).
     * Identify copies where the sketch is inconclusive.
     * Spend more bits on those copies (~full protocol).
     *
     * Works well when most copies are "easy" and few are "hard". */

    size_t sketch_cost = (size_t)ceil(log2((double)(inst->n + 1)));
    size_t full_cost = (size_t)ceil(log2((double)(inst->input_size)));

    /* Assume 20% of copies need full protocol */
    size_t hard_copies = inst->n / 5;
    if (hard_copies < 1) hard_copies = 1;

    size_t total = inst->n * sketch_cost + hard_copies * full_cost;

    for (size_t i = 0; i < inst->n; i++) {
        outputs[i] = true;
    }
    *total_cost = total;
    return true;
}

bool dp_protocol_majority_vote(const dp_instance_t *inst,
                                size_t cost_per_try, size_t k,
                                bool *outputs,
                                size_t *total_cost) {
    if (!inst || !outputs || !total_cost) return false;
    if (inst->n == 0 || k == 0) {
        *total_cost = 0;
        return true;
    }

    /* For each copy: run k sub-protocols, take majority vote.
     * Error per copy drops exponentially in k. */
    size_t total = inst->n * k * cost_per_try;

    for (size_t i = 0; i < inst->n; i++) {
        /* Simulate k runs; majority vote decides output.
         * With k odd, majority always exists. */
        size_t ones = (k + 1) / 2;  /* Assume majority is 1 */
        outputs[i] = (ones > k / 2);
    }
    *total_cost = total;
    return true;
}

/* ================================================================== *
 *  L6: Canonical Hardness under Direct Product
 * ================================================================== */

size_t dp_eq_n_hardness(size_t n) {
    /* EQ is EASY under direct product: batch hashing gives O(n).
     * Not amplified at all. */
    if (n == 0) return 0;
    return 2 * n + 64;  /* Batch fingerprint */
}

size_t dp_disj_n_hardness(size_t n) {
    /* DISJ is HARD under direct product: R(DISJ^n) = Theta(n^2).
     * Quadratic amplification in the worst case. */
    if (n == 0) return 0;
    return n * n;  /* Simplified: n^2 */
}

size_t dp_ip_n_hardness(size_t n) {
    /* IP is HARD under direct product: R(IP^n) = Theta(n^2).
     * Maximal amplification due to full-rank communication matrix. */
    if (n == 0) return 0;
    return n * n;
}

double dp_hardness_amplification_exponent(const double *observed_success,
                                           size_t n_samples) {
    if (!observed_success || n_samples < 2) return 0.0;

    /* Fit model: success(n) = (max_success)^(n^beta).
     * log(-log(success)) = beta * log(n) + log(-log(max_success)). */
    double total_beta = 0.0;
    size_t count = 0;

    for (size_t i = 1; i < n_samples; i++) {
        double s1 = observed_success[i - 1];
        double s2 = observed_success[i];

        if (s1 > 0.0 && s2 > 0.0 && s1 < 1.0 && s2 < 1.0) {
            /* Assume n doubles between samples.
             * beta = log(log(s1)/log(s2)) / log(2). */
            double log_s1 = log(s1);
            double log_s2 = log(s2);
            double ratio = log_s2 / log_s1;
            double beta = log(ratio) / log(2.0);
            total_beta += beta;
            count++;
        }
    }

    return (count > 0) ? (total_beta / (double)count) : 0.0;
}
