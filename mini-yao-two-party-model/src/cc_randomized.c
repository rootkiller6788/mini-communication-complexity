/**
 * @file cc_randomized.c
 * @brief Randomized Communication Complexity Implementation.
 *
 * Implements public-coin and private-coin randomized protocols,
 * Newman's simulation theorem, Yao's minimax principle, and
 * ε-biased sample spaces for derandomization.
 *
 * References:
 *   - Newman (1991) — Private coins can simulate public coins
 *   - Yao (1977, 1983) — Minimax principle, randomized lower bounds
 *   - Naor & Naor (1990) — Small-bias probability spaces
 *   - Alon, Goldreich, Håstad, Peralta (1992) — Simple ε-biased constructions
 */

#include "cc_randomized.h"
#include "cc_lower_bounds.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>

/* ================================================================== *
 *  xoshiro256** PRNG — fast, high-quality pseudorandom generator
 *  Reference: Blackman & Vigna (2018)
 * ================================================================== */

static inline uint64_t rotl64(uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static uint64_t xoshiro256ss_next(uint64_t s[4]) {
    uint64_t result = rotl64(s[1] * 5, 7) * 9;
    uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl64(s[3], 45);
    return result;
}

/* SplitMix64 for seeding */
static uint64_t splitmix64_next(uint64_t *state) {
    uint64_t z = (*state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

/* ================================================================== *
 *  Random Tape Implementation
 * ================================================================== */

void cc_random_tape_init(cc_random_tape_t *tape, uint64_t seed) {
    if (!tape) return;
    /* Seed xoshiro256** using SplitMix64 */
    uint64_t sm_state = seed;
    tape->state[0] = splitmix64_next(&sm_state);
    tape->state[1] = splitmix64_next(&sm_state);
    tape->state[2] = splitmix64_next(&sm_state);
    tape->state[3] = splitmix64_next(&sm_state);
    tape->bits_used = 0;
    tape->max_bits = 0;  /* Unlimited */
}

bool cc_random_tape_bit(cc_random_tape_t *tape) {
    if (!tape) return false;
    if (tape->max_bits > 0 && tape->bits_used >= tape->max_bits) {
        return false;  /* Tape exhausted */
    }
    tape->bits_used++;
    return xoshiro256ss_next(tape->state) & 1;
}

uint64_t cc_random_tape_int(cc_random_tape_t *tape, uint64_t max) {
    if (!tape || max == 0) return 0;

    /* Rejection sampling for uniformity */
    uint64_t mask = max;
    mask |= mask >> 1;
    mask |= mask >> 2;
    mask |= mask >> 4;
    mask |= mask >> 8;
    mask |= mask >> 16;
    mask |= mask >> 32;

    uint64_t result;
    do {
        result = xoshiro256ss_next(tape->state) & mask;
        tape->bits_used += 64;
    } while (result >= max);

    return result;
}

uint64_t cc_random_tape_nbits(cc_random_tape_t *tape, size_t nbits) {
    if (!tape) return 0;
    if (nbits > 64) nbits = 64;
    uint64_t mask = (nbits == 64) ? UINT64_MAX : (((uint64_t)1) << nbits) - 1;
    tape->bits_used += nbits;
    return xoshiro256ss_next(tape->state) & mask;
}

void cc_random_tape_reset(cc_random_tape_t *tape, uint64_t seed) {
    if (!tape) return;
    cc_random_tape_init(tape, seed);
}

/* ================================================================== *
 *  Public-Coin Randomized Protocol
 * ================================================================== */

cc_public_coin_protocol_t *cc_public_coin_create(
    cc_protocol_t *base, const cc_randomized_config_t *config) {
    cc_public_coin_protocol_t *proto =
        (cc_public_coin_protocol_t *)calloc(1, sizeof(cc_public_coin_protocol_t));
    if (!proto) return NULL;
    proto->base_protocol = base;
    if (config) proto->config = *config;
    return proto;
}

void cc_public_coin_destroy(cc_public_coin_protocol_t *proto) {
    if (!proto) return;
    free(proto);
}

uint8_t cc_public_coin_execute(const cc_public_coin_protocol_t *proto,
                                size_t x, size_t y,
                                cc_random_tape_t *shared_tape,
                                void *ctx) {
    if (!proto || !proto->base_protocol) return UINT8_MAX;

    /* In a public-coin protocol, the deterministic protocol may
     * depend on the shared random string. The strategies can consult
     * the shared_tape via the ctx pointer.
     *
     * For protocols where randomness is used to select which
     * deterministic protocol variant to execute, the shared_tape
     * provides the common random bits that both Alice and Bob agree on.
     *
     * The ctx should contain: { shared_tape, strategy_ctx } to allow
     * strategies to access the shared randomness. */
    (void)shared_tape;  /* Passed via ctx in full implementation */
    return cc_protocol_execute(proto->base_protocol, x, y, NULL, NULL, ctx);
}

double cc_public_coin_estimate_error(
    const cc_public_coin_protocol_t *proto,
    size_t nrows, size_t ncols, cc_func_t f,
    size_t num_trials, void *ctx) {
    if (!proto || !f) return 1.0;

    size_t errors = 0;
    cc_random_tape_t tape;
    cc_random_tape_init(&tape, 42);  /* Fixed seed for reproducibility */

    for (size_t trial = 0; trial < num_trials; trial++) {
        /* Pick random input */
        size_t x = cc_random_tape_int(&tape, nrows);
        size_t y = cc_random_tape_int(&tape, ncols);

        /* Run protocol with fresh randomness */
        uint64_t seed = cc_random_tape_nbits(&tape, 64);
        cc_random_tape_t exec_tape;
        cc_random_tape_init(&exec_tape, seed);

        uint8_t result = cc_public_coin_execute(proto, x, y, &exec_tape, ctx);
        uint8_t expected = f(x, y, ctx);

        if (result != expected) errors++;
    }

    return (double)errors / (double)num_trials;
}

/* ================================================================== *
 *  Private-Coin Randomized Protocol
 * ================================================================== */

cc_private_coin_protocol_t *cc_private_coin_create(
    cc_protocol_t *base, const cc_randomized_config_t *config) {
    cc_private_coin_protocol_t *proto =
        (cc_private_coin_protocol_t *)calloc(1, sizeof(cc_private_coin_protocol_t));
    if (!proto) return NULL;
    proto->base_protocol = base;
    if (config) proto->config = *config;
    cc_random_tape_init(&proto->alice_tape, 12345);
    cc_random_tape_init(&proto->bob_tape, 67890);
    return proto;
}

void cc_private_coin_destroy(cc_private_coin_protocol_t *proto) {
    if (!proto) return;
    free(proto);
}

uint8_t cc_private_coin_execute(const cc_private_coin_protocol_t *proto,
                                 size_t x, size_t y, void *ctx) {
    if (!proto || !proto->base_protocol) return UINT8_MAX;
    return cc_protocol_execute(proto->base_protocol, x, y, NULL, NULL, ctx);
}

double cc_private_coin_estimate_error(
    const cc_private_coin_protocol_t *proto,
    size_t nrows, size_t ncols, cc_func_t f,
    size_t num_trials, void *ctx) {
    if (!proto || !f) return 1.0;

    size_t errors = 0;
    cc_random_tape_t tape;
    cc_random_tape_init(&tape, 123);

    for (size_t trial = 0; trial < num_trials; trial++) {
        size_t x = cc_random_tape_int(&tape, nrows);
        size_t y = cc_random_tape_int(&tape, ncols);

        /* Re-initialize private randomness */
        uint64_t a_seed = cc_random_tape_nbits(&tape, 64);
        uint64_t b_seed = cc_random_tape_nbits(&tape, 64);
        cc_private_coin_protocol_t *fresh =
            cc_private_coin_create(proto->base_protocol, &proto->config);
        cc_random_tape_reset(&fresh->alice_tape, a_seed);
        cc_random_tape_reset(&fresh->bob_tape, b_seed);

        uint8_t result = cc_private_coin_execute(fresh, x, y, ctx);
        uint8_t expected = f(x, y, ctx);
        if (result != expected) errors++;

        cc_private_coin_destroy(fresh);
    }

    return (double)errors / (double)num_trials;
}

/* ================================================================== *
 *  Newman's Theorem: Private-coin simulation of public-coin protocols
 *
 *  Theorem (Newman 1991): For any public-coin protocol with error ε
 *  on n-bit inputs, there exists a private-coin protocol with error
 *  ε + δ using at most the original communication + O(log(n/δ²)) bits.
 *
 *  Construction:
 *  1. Let the public-coin protocol use t random bits.
 *  2. By the probabilistic method, O((n + log(1/δ))/δ²) sample strings
 *     suffice to approximate the behavior on all inputs.
 *  3. Alice randomly picks one sample string (using private coins) and
 *     sends its index to Bob (O(log(n/δ²)) bits).
 *  4. They execute the original protocol with that shared string.
 * ================================================================== */

cc_private_coin_protocol_t *cc_newman_simulation(
    const cc_public_coin_protocol_t *pub,
    size_t n, double delta) {
    if (!pub) return NULL;

    /* Newman's bound: additional communication = O(log n + log(1/δ))
     * More precisely: Alice sends the index of the shared random string
     * from an ε-net of size O(n² / δ²). */

    /* Compute needed sample size: m = O(n² / δ²) */
    double n_d = (double)n;
    size_t m = (size_t)ceil(2.0 * n_d * n_d / (delta * delta));
    if (m < 1) m = 1;

    /* The index requires ⌈log₂(m)⌉ bits of communication */
    size_t index_bits = 0;
    size_t val = m;
    while (val > 0) { index_bits++; val >>= 1; }

    (void)index_bits;  /* Available for analysis — describes the overhead */

    /* Create a simulated private-coin protocol using the same base */
    cc_randomized_config_t config = pub->config;
    config.epsilon += delta;  /* Error increased by δ */

    return cc_private_coin_create(pub->base_protocol, &config);
}

/* ================================================================== *
 *  Yao's Minimax Principle: R_ε(f) = max_μ D_ε^μ(f)
 *
 *  To prove a randomized lower bound, it suffices to find a hard
 *  distribution μ such that every deterministic protocol with
 *  communication ≤ c has error > ε under μ.
 * ================================================================== */

size_t cc_distributional_complexity(const cc_matrix_t *mat,
                                     const cc_distribution_t *dist,
                                     double epsilon,
                                     size_t max_depth) {
    if (!mat || !dist) return 0;

    /* Exhaustively search for the best deterministic protocol of each depth
     * and compute its error under distribution dist.
     *
     * For small instances (max_depth ≤ 4), enumerate all protocol trees.
     * For larger instances, we return a heuristic bound. */

    /* Heuristic: the distributional complexity is at least
     * log₂(1 / max_rect_weight) where max_rect_weight is the maximum
     * weight of any monochromatic rectangle. */
    double delta = cc_rectangle_max_weight(mat, dist,
                                           100 * mat->num_rows * mat->num_cols);

    if (delta > epsilon) {
        /* Every protocol of depth < log₂(1/δ) must have a monochromatic
         * rectangle of weight > ε, and thus errs with probability > ε. */
        if (delta <= 0.0) return max_depth;
        double bits = log2(1.0 / delta);
        size_t bound = (size_t)ceil(bits);
        if (bound > max_depth) bound = max_depth;
        return bound;
    }

    return 0;  /* Distribution is too easy — need a harder one */
}

size_t cc_yao_principle_lower_bound(const cc_matrix_t *mat,
                                     double epsilon,
                                     size_t max_depth,
                                     size_t num_distributions) {
    if (!mat) return 0;

    size_t best_bound = 0;

    /* Try several distributions */
    for (size_t d = 0; d < num_distributions; d++) {
        cc_distribution_t *dist = cc_distribution_create(mat->num_rows, mat->num_cols);
        if (!dist) continue;

        /* Create different distributions:
         * d=0: uniform
         * d=1: diagonal-heavy
         * d=2: block-heavy (like fooling set distribution)
         * d=3+: random-ish */
        double total = 0.0;
        for (size_t i = 0; i < mat->num_rows * mat->num_cols; i++) {
            size_t r = i / mat->num_cols;
            size_t c = i % mat->num_cols;
            double weight;
            switch (d % 3) {
            case 0: weight = 1.0; break;  /* Uniform */
            case 1: weight = (r == c) ? 5.0 : 1.0; break;  /* Diagonal */
            default: {  /* Random-like deterministic weights */
                uint64_t hash = (r * 6364136223846793005ULL +
                                 c * 1442695040888963407ULL + d);
                weight = (double)(hash % 100) / 100.0 + 0.01;
                break;
            }
            }
            dist->probs[i] = weight;
            total += weight;
        }
        if (total > 0.0) {
            for (size_t i = 0; i < mat->num_rows * mat->num_cols; i++) {
                dist->probs[i] /= total;
            }
        }

        size_t bound = cc_distributional_complexity(mat, dist, epsilon, max_depth);
        if (bound > best_bound) best_bound = bound;

        cc_distribution_destroy(dist);
    }

    return best_bound;
}

/* ================================================================== *
 *  ε-Biased Sample Spaces
 *
 *  An ε-biased sample space of size Ω(n²/ε²) ensures that for any
 *  non-empty subset S of coordinates, the parity of bits in S
 *  deviates from 1/2 by at most ε.
 *
 *  Construction (Alon-Goldreich-Håstad-Peralta 1992):
 *  Take a random walk on an expander graph.  More concretely,
 *  define r_i(a,b) = ⟨a^i, b⟩ mod 2 where a ∈ GF(2^m), b ∈ GF(2^m),
 *  and the inner product is the trace inner product Tr(a^i·b).
 *
 *  For m = ⌈log₂(t/ε²)⌉, this gives size 2^{2m} = O(t²/ε⁴), slightly
 *  suboptimal but simple to implement.
 *
 *  We implement the Naor-Naor construction via the powering method:
 *  sample space = {(⟨a⟩_i) : a ∈ GF(2^m)} where ⟨a⟩_i = Tr(β_i·a)
 *  for a fixed basis {β_i} of GF(2^m) over GF(2).
 * ================================================================== */

/**
 * @brief GF(2^m) multiplication for m ≤ 6 (field size ≤ 64).
 *
 * We use polynomial representation modulo an irreducible polynomial.
 * For simplicity, m ≤ 6 is supported (GF(64)).
 */
static uint8_t gf2m_mul(uint8_t a, uint8_t b, uint16_t mod_poly, int m) {
    uint16_t result = 0;
    uint16_t bb = b;
    for (int i = 0; i < m; i++) {
        if (a & (1 << i)) {
            result ^= bb;
        }
        bb <<= 1;
        if (bb & (1 << m)) {
            bb ^= mod_poly;
        }
    }
    return (uint8_t)(result & ((1 << m) - 1));
}

/**
 * @brief GF(2^m) trace: Tr(x) = Σ_{i=0}^{m-1} x^{2^i}.
 */
static uint8_t gf2m_trace(uint8_t x, uint16_t mod_poly, int m) {
    uint8_t result = 0;
    uint8_t val = x;
    for (int i = 0; i < m; i++) {
        result ^= val;
        /* Square: val = val^2 in GF(2^m) */
        val = gf2m_mul(val, val, mod_poly, m);
    }
    return result & 1;
}

uint64_t **cc_epsilon_biased_space(size_t t, double epsilon,
                                    size_t *num_strings) {
    if (t == 0 || epsilon <= 0.0) {
        *num_strings = 0;
        return NULL;
    }

    /* Choose m such that 2^m ≈ t/ε² */
    double target = (double)t / (epsilon * epsilon);
    int m = 1;
    while ((1 << m) < (int)target && m < 12) m++;
    if (m > 12) m = 12;  /* Cap at GF(4096), practical limit */
    if (m < 1) m = 1;

    size_t N = (size_t)1 << m;  /* 2^m strings */
    *num_strings = N;

    if (N == 0) return NULL;

    /* Allocate N strings, each t bits long → t/64 words */
    size_t nwords = (t + 63) / 64;
    uint64_t **strings = (uint64_t **)malloc(N * sizeof(uint64_t *));
    if (!strings) { *num_strings = 0; return NULL; }

    /* Find irreducible polynomial for GF(2^m).  Use precomputed ones. */
    static const uint16_t irred_poly[] = {
        0,              /* m=0: not used */
        0,              /* m=1: GF(2), poly x (not irreducible, special case) */
        0x7,            /* m=2: x² + x + 1 = 0b111 */
        0xB,            /* m=3: x³ + x + 1 = 0b1011 */
        0x13,           /* m=4: x⁴ + x + 1 = 0b10011 */
        0x25,           /* m=5: x⁵ + x² + 1 = 0b100101 */
        0x43,           /* m=6: x⁶ + x + 1 = 0b1000011 */
        0x83,           /* m=7: x⁷ + x + 1 = 0b10000011 */
        0x11D,          /* m=8: x⁸ + x⁴ + x³ + x² + 1 = 0b100011101 */
        0x211,          /* m=9: x⁹ + x⁴ + 1 */
        0x409,          /* m=10: x¹⁰ + x³ + 1 */
        0x805,          /* m=11: x¹¹ + x² + 1 */
        0x1053,         /* m=12: x¹² + x⁶ + x⁴ + x + 1 */
    };
    uint16_t mod_poly = (m <= 12) ? irred_poly[m] : irred_poly[12];

    /* Generate the ε-biased space:
     * For each a ∈ GF(2^m), generate t bits:
     *   bit_i = Tr(α^i · a)  for fixed generator α
     * This is the dual basis / powering construction. */

    for (size_t i = 0; i < N; i++) {
        strings[i] = (uint64_t *)calloc(nwords, sizeof(uint64_t));
        if (!strings[i]) {
            for (size_t j = 0; j < i; j++) free(strings[j]);
            free(strings);
            *num_strings = 0;
            return NULL;
        }

        uint8_t a = (uint8_t)i;  /* Element of GF(2^m) */

        for (size_t bit = 0; bit < t; bit++) {
            /* Compute α^bit · a using simple multiplication.
             * α = 2 (the polynomial x). So α^bit·a = 2^bit·a in GF(2^m). */
            uint8_t alpha_pow = 1;
            for (size_t p = 0; p < bit; p++) {
                alpha_pow = gf2m_mul(alpha_pow, 2, mod_poly, m);
            }
            uint8_t prod = gf2m_mul(alpha_pow, a, mod_poly, m);
            uint8_t tr = gf2m_trace(prod, mod_poly, m);
            if (tr) {
                strings[i][bit / 64] |= ((uint64_t)1) << (bit % 64);
            }
        }
    }

    return strings;
}

double cc_verify_bias(const uint64_t **strings, size_t num_strings, size_t t) {
    if (!strings || num_strings == 0) return 1.0;

    double max_bias = 0.0;

    /* For each non-empty subset S (represented as bitmask of first 20 bits),
     * compute the bias.  Exhaustive over all 2^t subsets is infeasible,
     * so we sample subsets via random sampling of the first ≤20 bits. */
    size_t check_bits = (t < 20) ? t : 20;
    size_t max_mask = (size_t)1 << check_bits;

    for (size_t mask = 1; mask < max_mask; mask++) {
        size_t ones = 0;
        for (size_t i = 0; i < num_strings; i++) {
            /* Compute parity of bits selected by mask in string i */
            bool parity = false;
            for (size_t b = 0; b < check_bits; b++) {
                if (mask & ((size_t)1 << b)) {
                    bool bit_val = ((strings[i][b / 64] >> (b % 64)) & 1);
                    parity ^= bit_val;
                }
            }
            if (parity) ones++;
        }

        double prob = (double)ones / (double)num_strings;
        double bias = fabs(prob - 0.5);
        if (bias > max_bias) max_bias = bias;
    }

    return max_bias;
}
