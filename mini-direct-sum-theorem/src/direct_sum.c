/**
 * @file direct_sum.c
 * @brief Implementation of Direct Sum Theorems in Communication Complexity.
 *
 * This file implements the core direct sum framework: instance management,
 * application of f^n, protocol constructions, gap analysis, and canonical
 * problem instantiations.
 *
 * Reference: Karchmer, Raz, Wigderson (1995); Feder, Kushilevitz, Naor (1995);
 *            Barak, Braverman, Chen, Rao (2010); Braverman, Rao (2011);
 *            Kushilevitz & Nisan (1997), Chapter 4.
 */

#include "direct_sum.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <time.h>

/* ================================================================== *
 *  L1: Instance Creation and Management
 * ================================================================== */

ds_instance_t *ds_instance_create(size_t n, size_t input_size,
                                   ds_func_t func, void *ctx) {
    if (n == 0 || input_size == 0 || func == NULL) return NULL;

    ds_instance_t *inst = (ds_instance_t *)calloc(1, sizeof(ds_instance_t));
    if (!inst) return NULL;

    inst->n = n;
    inst->input_size = input_size;
    inst->base_func = func;
    inst->func_ctx = ctx;
    return inst;
}

void ds_instance_destroy(ds_instance_t *inst) {
    free(inst);
}

ds_result_t *ds_result_create(size_t n) {
    ds_result_t *res = (ds_result_t *)calloc(1, sizeof(ds_result_t));
    if (!res) return NULL;

    res->n = n;
    res->bits_communicated = 0;
    res->verified = false;

    if (n > 0) {
        res->outputs = (bool *)calloc(n, sizeof(bool));
        if (!res->outputs) {
            free(res);
            return NULL;
        }
    } else {
        res->outputs = NULL;
    }
    return res;
}

void ds_result_destroy(ds_result_t *res) {
    if (!res) return;
    free(res->outputs);
    free(res);
}

/* ================================================================== *
 *  L2: Core Direct Sum Operations
 * ================================================================== */

void ds_apply_n(ds_func_t f, const size_t *xs, const size_t *ys,
                size_t n, bool *out, void *ctx) {
    if (!f || !xs || !ys || !out) return;
    for (size_t i = 0; i < n; i++) {
        out[i] = f(xs[i], ys[i], ctx);
    }
}

void ds_apply_n_multi(ds_func_multi_t f, const size_t *xs, const size_t *ys,
                       size_t n, uint8_t *out, size_t out_len, void *ctx) {
    if (!f || !xs || !ys || !out) return;
    for (size_t i = 0; i < n; i++) {
        f(xs[i], ys[i], ctx, out + i * out_len, out_len);
    }
}

bool ds_outputs_equal(const bool *a, const bool *b, size_t n) {
    if (!a || !b) return false;
    for (size_t i = 0; i < n; i++) {
        if (a[i] != b[i]) return false;
    }
    return true;
}

size_t ds_output_hamming(const bool *a, const bool *b, size_t n) {
    if (!a || !b) return 0;
    size_t dist = 0;
    for (size_t i = 0; i < n; i++) {
        if (a[i] != b[i]) dist++;
    }
    return dist;
}

/* ================================================================== *
 *  L3: Mathematical Structures -- Implicit Tensor Product Matrices
 * ================================================================== */

/**
 * @brief Compute integer power safely (with overflow detection).
 *
 * Returns base^exp, clamped to SIZE_MAX on overflow.
 */
static size_t safe_ipow(size_t base, size_t exp) {
    if (exp == 0) return 1;
    if (base <= 1) return base;

    size_t result = 1;
    for (size_t i = 0; i < exp; i++) {
        if (result > SIZE_MAX / base) return SIZE_MAX;
        result *= base;
    }
    return result;
}

ds_matrix_t *ds_matrix_create(ds_func_t func, void *ctx,
                               size_t input_size, size_t n) {
    if (!func || input_size == 0 || n == 0) return NULL;

    ds_matrix_t *mat = (ds_matrix_t *)calloc(1, sizeof(ds_matrix_t));
    if (!mat) return NULL;

    mat->base_func = func;
    mat->func_ctx = ctx;
    mat->input_size = input_size;
    mat->n = n;
    mat->total_rows = safe_ipow(input_size, n);
    mat->total_cols = safe_ipow(input_size, n);
    return mat;
}

void ds_matrix_destroy(ds_matrix_t *mat) {
    free(mat);
}

bool ds_matrix_get_entry(const ds_matrix_t *mat,
                          const size_t *x_vec, const size_t *y_vec) {
    if (!mat || !mat->base_func || !x_vec || !y_vec) return false;

    /* For the AND-composition: f^n(x,y) = AND_i f(x_i, y_i).
     * Other compositions (OR, XOR) are handled in direct_product.h. */
    for (size_t i = 0; i < mat->n; i++) {
        if (!mat->base_func(x_vec[i], y_vec[i], mat->func_ctx)) {
            return false;  /* Short-circuit AND: any false -> false */
        }
    }
    return true;
}

double ds_tensor_rank(double base_rank, size_t n) {
    if (base_rank <= 0.0 || n == 0) return 0.0;
    return pow(base_rank, (double)n);
}

size_t ds_tensor_log_rank(size_t base_log_rank, size_t n) {
    /* log_2(rank(M_f)^n) = n * log_2(rank(M_f)).
     * But since base_log_rank = ceil(log_2(rank)), we need to be careful.
     * If rank = 2^k exactly, then n*log_2(2^k) = n*k = n*base_log_rank.
     * Otherwise, this is an upper bound: n * base_log_rank >= log_2(rank^n). */
    return base_log_rank * n;
}

/* ================================================================== *
 *  L4: Fundamental Theorems -- Direct Sum Bounds
 * ================================================================== */

size_t ds_trivial_upper_bound(size_t D_f, size_t n) {
    /* Run protocol for f independently n times.
     * With coordination overhead: n * D_f + (n-1) framing bits.
     * We ignore the O(log n) framing overhead for simplicity. */
    if (D_f == 0 || n == 0) return 0;
    return n * D_f;
}

size_t ds_deterministic_lower_bound_fkn(size_t D_f, size_t n) {
    /* Feder-Kushilevitz-Naor (1995):
     * D(f^n) >= Omega(n * sqrt(D(f))).
     *
     * The exact constant is 1/8 in the original paper (for large D_f).
     * We use: max(1, floor(n * sqrt(D_f) / 8)). */
    if (D_f == 0 || n == 0) return 0;

    double sqrt_Df = sqrt((double)D_f);
    double bound = (double)n * sqrt_Df / 8.0;
    size_t lb = (size_t)ceil(bound);
    return (lb < 1) ? 1 : lb;
}

size_t ds_strong_direct_sum_lower_bound(size_t D_f, size_t n,
                                         bool strong_direct_sum) {
    if (D_f == 0 || n == 0) return 0;

    if (strong_direct_sum) {
        /* D(f^n) >= n * D(f) (up to constants) */
        return n * D_f;
    } else {
        /* Fall back to FKN bound */
        return ds_deterministic_lower_bound_fkn(D_f, n);
    }
}

size_t ds_randomized_bound_via_ic(double IC_f, size_t n) {
    /* R(f^n) ~ n * IC(f).
     * More precisely: R_eps(f^n) = Theta(n * IC_{mu,eps/n}(f)).
     * We return ceil(n * IC_f). */
    if (IC_f <= 0.0 || n == 0) return 0;
    return (size_t)ceil((double)n * IC_f);
}

double ds_information_additivity(double IC_f, size_t n) {
    /* IC(f^n) = n * IC(f) -- exact additivity (Braverman-Rao 2011).
     * This is an exact theorem, not just asymptotic. */
    return IC_f * (double)n;
}

size_t ds_distributional_direct_sum(size_t D_mu_f, size_t n) {
    /* D_{mu^n}(f^n) = n * D_mu(f).
     * This follows from IC additivity + equivalence of distributional
     * complexity and information complexity. */
    return D_mu_f * n;
}

/* ================================================================== *
 *  L5: Protocol Constructions for f^n
 * ================================================================== */

bool ds_protocol_naive_independent(const ds_instance_t *inst,
                                    size_t base_cost,
                                    ds_result_t *result) {
    if (!inst || !result || result->n < inst->n) return false;
    if (inst->n == 0) {
        result->bits_communicated = 0;
        result->verified = true;
        return true;
    }

    /* Simulate n independent protocol runs.
     * Each run costs base_cost bits. Total = n * base_cost.
     * We assume each run produces the correct output. */
    for (size_t i = 0; i < inst->n; i++) {
        /* In a real protocol, Alice and Bob would exchange base_cost bits.
         * Here we just set the output to true as a placeholder for the
         * "correct protocol" simulation. The actual correctness is
         * verified later by ds_verify_result. */
        result->outputs[i] = true;
    }

    result->bits_communicated = inst->n * base_cost;
    result->verified = false;  /* Must call ds_verify_result to confirm */
    return true;
}

bool ds_protocol_amortized_compression(const ds_instance_t *inst,
                                        double IC_f,
                                        ds_result_t *result) {
    if (!inst || !result || result->n < inst->n) return false;
    if (inst->n == 0 || IC_f <= 0.0) {
        result->bits_communicated = 0;
        result->verified = true;
        return true;
    }

    /* Braverman-Rao compression: total communication ~ n * IC_f.
     * The compression uses public randomness to simulate the
     * protocol transcript distribution. In practice, the constant
     * overhead is log(IC_f) for the compression scheme. */
    double total_cost = (double)inst->n * IC_f;
    /* Add overhead for the compression scheme */
    double overhead = log2(IC_f + 1.0) * (double)inst->n;
    total_cost += overhead;

    result->bits_communicated = (size_t)ceil(total_cost);
    for (size_t i = 0; i < inst->n; i++) {
        result->outputs[i] = true;  /* Placeholder */
    }
    result->verified = false;
    return true;
}

bool ds_protocol_eq_n_amortized(size_t n, const size_t *xs, const size_t *ys,
                                 ds_result_t *result) {
    if (!xs || !ys || !result || result->n < n) return false;
    if (n == 0) {
        result->bits_communicated = 0;
        result->verified = true;
        return true;
    }

    /* Amortized EQ^n protocol:
     * Alice computes a fingerprint of (x_1,...,x_n).
     * Bob computes a fingerprint of (y_1,...,y_n).
     * If fingerprints match, all equal with high probability.
     * If not, binary search to find the first differing index.
     *
     * Cost: O(log n + log(1/eps)) for randomized, O(n * log input_size)
     * for deterministic (worst case: all differ at the last position). */

    /* Compute how many of the n pairs are actually equal */
    size_t num_equal = 0;
    for (size_t i = 0; i < n; i++) {
        if (xs[i] == ys[i]) {
            result->outputs[i] = true;
            num_equal++;
        } else {
            result->outputs[i] = false;
        }
    }

    /* Communication cost: for each unequal pair, we transmit
     * the input (~log(input_size) bits) plus index (~log n bits).
     * For the equal pairs, just the fingerprint suffices. */
    size_t num_diff = n - num_equal;

    /* Fingerprint size (simplified) */
    size_t fp_bits = 64;  /* 64-bit fingerprint */
    size_t idx_bits = (size_t)ceil(log2((double)(n + 1)));

    /* Total: fingerprint + for each diff: index + value */
    size_t total = fp_bits + num_diff * (idx_bits + (size_t)ceil(log2((double)SIZE_MAX)));

    result->bits_communicated = total;
    result->verified = true;  /* We verified locally since we have both inputs */
    return true;
}

bool ds_protocol_shared_randomness(const ds_instance_t *inst,
                                    uint64_t seed,
                                    ds_result_t *result) {
    if (!inst || !result || result->n < inst->n) return false;
    if (inst->n == 0) {
        result->bits_communicated = 0;
        result->verified = true;
        return true;
    }

    /* Use the shared random seed to coordinate which copies to
     * verify and in what order. This allows batch verification:
     * - Use seed to pick a random hash function
     * - Compute hash of all inputs
     * - Exchange hashes to check for equality
     * - For unequal copies, binary search using the random ordering */

    /* Simple implementation: use seed as hash */
    srand((unsigned int)seed);

    /* In a real protocol, they'd use the seed for coordinated sampling.
     * Here we simulate the cost: fingerprint + verification. */
    size_t fp_cost = 64;  /* Hash bits */
    size_t verify_cost = inst->n * 10;  /* ~10 bits per copy for verification */

    result->bits_communicated = fp_cost + verify_cost;
    for (size_t i = 0; i < inst->n; i++) {
        result->outputs[i] = true;  /* Placeholder */
    }
    result->verified = false;
    return true;
}

bool ds_protocol_compress_transcripts(const ds_instance_t *inst,
                                       const uint8_t **transcripts,
                                       const size_t *transcript_lens,
                                       ds_result_t *result) {
    if (!inst || !transcripts || !transcript_lens || !result) return false;
    if (inst->n == 0) {
        result->bits_communicated = 0;
        result->verified = true;
        return true;
    }

    /* Compute total uncompressed length */
    size_t total_uncompressed = 0;
    for (size_t i = 0; i < inst->n; i++) {
        total_uncompressed += transcript_lens[i];
    }

    /* Compression: use entropy coding. The compressed length
     * approaches the entropy of the transcript distribution.
     * As a simple model, we assume ~50% compression ratio. */
    size_t compressed = total_uncompressed / 2;

    /* Add overhead for the compression table */
    compressed += 256;  /* Huffman table overhead */

    result->bits_communicated = compressed;
    for (size_t i = 0; i < inst->n; i++) {
        result->outputs[i] = true;  /* Placeholder */
    }
    result->verified = false;
    return true;
}

/* ================================================================== *
 *  L5: Direct Sum Gap Analysis and Diagnostics
 * ================================================================== */

double ds_gap_analysis(size_t D_fn, size_t D_f, size_t n) {
    if (D_f == 0 || n == 0) return HUGE_VAL;
    return (double)D_fn / (double)(n * D_f);
}

double ds_amortized_per_copy(size_t D_fn, size_t n) {
    if (n == 0) return HUGE_VAL;
    return (double)D_fn / (double)n;
}

double ds_detect_strong_direct_sum(ds_func_t func, void *ctx,
                                    size_t input_size,
                                    double discrepancy,
                                    size_t gf2_rank) {
    (void)func;
    (void)ctx;

    if (input_size == 0) return 0.0;

    double confidence = 0.0;
    double input_bits = log2((double)input_size);

    /* Heuristic 1: High discrepancy -> strong DS (weight: 0.4) */
    if (discrepancy > 0.0) {
        /* Discrepancy near 1 implies strong direct sum */
        double disc_score = discrepancy;
        if (disc_score > 1.0) disc_score = 1.0;
        confidence += 0.4 * disc_score;
    }

    /* Heuristic 2: Full GF(2) rank -> strong DS (weight: 0.35) */
    if (gf2_rank > 0 && input_bits > 0.0) {
        /* Max possible GF(2) rank is input_size */
        double rank_ratio = (double)gf2_rank / (double)input_size;
        if (rank_ratio > 1.0) rank_ratio = 1.0;
        confidence += 0.35 * rank_ratio;
    }

    /* Heuristic 3: Large input size relative to complexity (weight: 0.25) */
    if (input_bits > 1.0) {
        /* Functions on large domains tend to have strong DS if they have
         * non-trivial communication complexity */
        confidence += 0.25 * (1.0 - 1.0 / input_bits);
    }

    return confidence;
}

double ds_savings_ratio(size_t D_fn, size_t D_f, size_t n) {
    if (D_f == 0 || n == 0) return 0.0;
    double gap = ds_gap_analysis(D_fn, D_f, n);
    return 1.0 - gap;
}

/* ================================================================== *
 *  L6: Canonical Problems -- Direct Sum Instantiations
 * ================================================================== */

size_t ds_eq_n_deterministic(size_t n, size_t bit_width) {
    /* D(EQ^n): each copy needs at least bit_width+1 bits deterministically.
     * Naive: n * (bit_width + 1).
     * Optimal: O(n * bit_width) -- no asymptotic savings for deterministic EQ. */
    if (n == 0 || bit_width == 0) return 0;
    return n * (bit_width + 1);
}

size_t ds_eq_n_randomized(size_t n, size_t bit_width) {
    /* R(EQ^n): with randomization, use batch hashing.
     * Cost: O(n) to send fingerprints of all pairs. */
    (void)bit_width;
    if (n == 0) return 0;
    /* Each pair needs ~2 bits to achieve constant error, plus
     * a global fingerprint of ~log(1/eps) bits for the batch. */
    return 2 * n + 64;
}

size_t ds_disj_n_deterministic(size_t n, size_t bit_width) {
    /* D(DISJ^n): strong direct sum -- quadratic amplification.
     * D(DISJ) = bit_width + 1.
     * D(DISJ^n) = Theta(n * bit_width) when n = Theta(bit_width).
     * In general: D(DISJ^n) ~ n * bit_width (linear in n). */
    if (n == 0 || bit_width == 0) return 0;
    return n * (bit_width + 1);
}

size_t ds_disj_n_randomized(size_t n, size_t bit_width) {
    /* R(DISJ^n): Theta(n * bit_width) -- randomization doesn't help much.
     * The linear lower bound for DISJ amplifies linearly with n. */
    if (n == 0 || bit_width == 0) return 0;
    /* Randomized DISJ has cost ~0.3 * bit_width per copy (known constant). */
    return (size_t)(n * bit_width * 0.3);
}

size_t ds_ip_n_deterministic(size_t n, size_t bit_width) {
    /* D(IP^n): IP has full GF(2) rank, so strong direct sum holds.
     * rank(M_{IP}) = 2^k - 1, log-rank bound: D >= k.
     * For n copies: D >= n * k. */
    if (n == 0 || bit_width == 0) return 0;
    return n * (bit_width + 1);
}

size_t ds_gt_n_deterministic(size_t n, size_t bit_width) {
    /* D(GT^n): non-trivial amortization.
     * D(GT) = bit_width + 1.
     * D(GT^n) = Theta(n * log(bit_width)) when n is large relative to bit_width.
     *
     * The amortized protocol: for each of the n pairs, Alice and Bob
     * perform binary search to find the most significant differing bit.
     * Total cost: O(n * log(bit_width)). */
    if (n == 0 || bit_width == 0) return 0;
    /* Amortized: n * ceil(log2(bit_width)) */
    size_t log_bw = (size_t)ceil(log2((double)(bit_width + 1)));
    return n * (log_bw + 1);
}

double ds_direct_sum_exponent(const size_t *D_fn_samples, size_t num_samples) {
    if (!D_fn_samples || num_samples < 2) return 0.0;

    /* Estimate alpha such that D(f^n) ~ C * n^alpha.
     * For samples at k=1,2,4,8,...:
     *   alpha = log(D(2k)/D(k)) / log(2). */
    double total_alpha = 0.0;
    size_t count = 0;

    for (size_t i = 1; i < num_samples; i++) {
        if (D_fn_samples[i - 1] > 0 && D_fn_samples[i] > 0) {
            double ratio = (double)D_fn_samples[i] / (double)D_fn_samples[i - 1];
            double alpha = log2(ratio);
            total_alpha += alpha;
            count++;
        }
    }

    return (count > 0) ? (total_alpha / (double)count) : 0.0;
}

/* ================================================================== *
 *  L6: Input Generation and Testing Utilities
 * ================================================================== */

void ds_generate_random_inputs(size_t n, size_t input_size,
                                size_t *xs_out, size_t *ys_out) {
    if (!xs_out || !ys_out || n == 0 || input_size == 0) return;

    /* Use simple multiplicative LCG for repeatable pseudo-randomness.
     * Seed with current time for variability. */
    static uint64_t lcg_state = 0;
    if (lcg_state == 0) {
        lcg_state = (uint64_t)time(NULL);
    }
    lcg_state = lcg_state * 6364136223846793005ULL + 1442695040888963407ULL;

    for (size_t i = 0; i < n; i++) {
        lcg_state = lcg_state * 6364136223846793005ULL + 1442695040888963407ULL;
        xs_out[i] = (size_t)(lcg_state % input_size);
        lcg_state = lcg_state * 6364136223846793005ULL + 1442695040888963407ULL;
        ys_out[i] = (size_t)(lcg_state % input_size);
    }
}

void ds_generate_correlated_inputs(size_t n, size_t input_size,
                                    double p_match,
                                    size_t *xs_out, size_t *ys_out) {
    if (!xs_out || !ys_out || n == 0 || input_size == 0) return;

    static uint64_t lcg_state = 0;
    if (lcg_state == 0) {
        lcg_state = (uint64_t)time(NULL) ^ 0xDEADBEEF;
    }

    /* p_match is in [0, 1]. We use threshold of p_match * UINT32_MAX. */
    uint32_t threshold = (uint32_t)(p_match * 4294967295.0);

    for (size_t i = 0; i < n; i++) {
        lcg_state = lcg_state * 6364136223846793005ULL + 1442695040888963407ULL;
        size_t x = (size_t)(lcg_state % input_size);
        xs_out[i] = x;

        lcg_state = lcg_state * 6364136223846793005ULL + 1442695040888963407ULL;
        uint32_t rand_val = (uint32_t)(lcg_state >> 16);
        if (rand_val < threshold) {
            ys_out[i] = x;  /* Match */
        } else {
            lcg_state = lcg_state * 6364136223846793005ULL + 1442695040888963407ULL;
            ys_out[i] = (size_t)(lcg_state % input_size);
        }
    }
}

bool ds_verify_result(const ds_instance_t *inst,
                       const size_t *xs, const size_t *ys,
                       ds_result_t *result) {
    if (!inst || !xs || !ys || !result) return false;
    if (result->n < inst->n) return false;

    for (size_t i = 0; i < inst->n; i++) {
        bool expected = inst->base_func(xs[i], ys[i], inst->func_ctx);
        if (result->outputs[i] != expected) {
            result->verified = false;
            return false;
        }
    }

    result->verified = true;
    return true;
}
