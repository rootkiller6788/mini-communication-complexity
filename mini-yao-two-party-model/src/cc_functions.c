/**
 * @file cc_functions.c
 * @brief Implementation of Canonical Communication Problems.
 *
 * Each function is a classic problem studied in communication complexity.
 * We provide both the function definition and, where applicable, efficient
 * randomized protocols demonstrating the power of randomness.
 *
 * References:
 *   - Kushilevitz & Nisan (1997), Chapters 1–3
 *   - Yao (1979) — EQn randomized protocol
 *   - Kalyanasundaram & Schnitger (1987) — DISJ randomized lower bound Ω(n)
 *   - Babai, Frankl, Simon (1986) — IP complexity
 *   - Nisan (1993) — GT randomized protocol O(log n)
 */

#include "cc_functions.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>

/* ================================================================== *
 *  Bit-string helpers
 * ================================================================== */

cc_bits_t *cc_bits_create(size_t nbits) {
    cc_bits_t *bits = (cc_bits_t *)calloc(1, sizeof(cc_bits_t));
    if (!bits) return NULL;
    bits->nbits = nbits;
    bits->nwords = (nbits + 63) / 64;
    bits->words = (uint64_t *)calloc(bits->nwords, sizeof(uint64_t));
    if (!bits->words) {
        free(bits);
        return NULL;
    }
    return bits;
}

void cc_bits_destroy(cc_bits_t *bits) {
    if (!bits) return;
    free(bits->words);
    free(bits);
}

bool cc_bits_get(const cc_bits_t *bits, size_t i) {
    if (!bits || i >= bits->nbits) return false;
    return (bits->words[i / 64] >> (i % 64)) & 1;
}

void cc_bits_set(cc_bits_t *bits, size_t i, bool val) {
    if (!bits || i >= bits->nbits) return;
    if (val) {
        bits->words[i / 64] |= ((uint64_t)1) << (i % 64);
    } else {
        bits->words[i / 64] &= ~(((uint64_t)1) << (i % 64));
    }
}

uint64_t cc_bits_to_u64(const cc_bits_t *bits) {
    if (!bits || bits->nwords == 0) return 0;
    return bits->words[0] & ((bits->nbits >= 64) ? UINT64_MAX :
                              (((uint64_t)1 << bits->nbits) - 1));
}

void cc_bits_from_u64(cc_bits_t *bits, uint64_t val) {
    if (!bits || bits->nwords == 0) return;
    bits->words[0] = val;
    for (size_t i = 1; i < bits->nwords; i++) {
        bits->words[i] = 0;
    }
}

size_t cc_bits_popcount(const cc_bits_t *bits) {
    if (!bits) return 0;
    size_t count = 0;
    for (size_t i = 0; i < bits->nwords; i++) {
        /* Built-in popcount if available, otherwise software fallback */
#ifdef __GNUC__
        count += __builtin_popcountll(bits->words[i]);
#else
        uint64_t v = bits->words[i];
        v = v - ((v >> 1) & 0x5555555555555555ULL);
        v = (v & 0x3333333333333333ULL) + ((v >> 2) & 0x3333333333333333ULL);
        v = (v + (v >> 4)) & 0x0F0F0F0F0F0F0F0FULL;
        count += (v * 0x0101010101010101ULL) >> 56;
#endif
    }
    /* Mask off bits beyond nbits */
    if (bits->nbits % 64 != 0) {
        uint64_t mask = (((uint64_t)1) << (bits->nbits % 64)) - 1;
        size_t last = bits->nwords - 1;
#ifdef __GNUC__
        count -= __builtin_popcountll(bits->words[last] & ~mask);
#else
        uint64_t v2 = bits->words[last] & ~mask;
        v2 = v2 - ((v2 >> 1) & 0x5555555555555555ULL);
        v2 = (v2 & 0x3333333333333333ULL) + ((v2 >> 2) & 0x3333333333333333ULL);
        v2 = (v2 + (v2 >> 4)) & 0x0F0F0F0F0F0F0F0FULL;
        count -= (v2 * 0x0101010101010101ULL) >> 56;
#endif
    }
    return count;
}

size_t cc_bits_hamming_weight(const cc_bits_t *bits) {
    return cc_bits_popcount(bits);
}

bool cc_bits_equal(const cc_bits_t *a, const cc_bits_t *b) {
    if (!a || !b) return (a == b);
    if (a->nbits != b->nbits) return false;
    for (size_t i = 0; i < a->nwords; i++) {
        if (a->words[i] != b->words[i]) return false;
    }
    return true;
}

void cc_bits_print(const cc_bits_t *bits) {
    if (!bits) { printf("(null)\n"); return; }
    for (size_t i = 0; i < bits->nbits; i++) {
        printf("%c", cc_bits_get(bits, bits->nbits - 1 - i) ? '1' : '0');
    }
}

/* ================================================================== *
 *  L6: Equality — EQ_n
 *
 *  D(EQ) = n+1 (Alice sends all n bits, trivial)
 *  R_pub(EQ) = O(1) for constant error
 *
 *  The randomized protocol uses polynomial identity testing:
 *  Treat x and y as integers, pick random prime p, compare x ≡ y (mod p).
 * ================================================================== */

bool cc_func_eq(size_t n, const cc_bits_t *x, const cc_bits_t *y) {
    if (!x || !y) return false;
    if (n == 0) return true;
    return cc_bits_equal(x, y);
}

/* Simple prime sieve up to N for EQ randomized protocol */
static size_t *generate_primes(size_t N, size_t *count) {
    bool *is_prime = (bool *)calloc(N + 1, sizeof(bool));
    if (!is_prime) { *count = 0; return NULL; }

    for (size_t i = 2; i <= N; i++) is_prime[i] = true;
    for (size_t i = 2; i * i <= N; i++) {
        if (is_prime[i]) {
            for (size_t j = i * i; j <= N; j += i) {
                is_prime[j] = false;
            }
        }
    }

    size_t cnt = 0;
    for (size_t i = 2; i <= N; i++) {
        if (is_prime[i]) cnt++;
    }

    size_t *primes = (size_t *)malloc(cnt * sizeof(size_t));
    if (!primes) { free(is_prime); *count = 0; return NULL; }

    size_t idx = 0;
    for (size_t i = 2; i <= N; i++) {
        if (is_prime[i]) primes[idx++] = i;
    }

    free(is_prime);
    *count = cnt;
    return primes;
}

/* Compute x mod p for a multi-word big integer stored as uint64_t array */
static uint64_t bigint_mod(const uint64_t *words, size_t nwords, uint64_t p) {
    uint64_t result = 0;
    /* Process from most significant word down */
    for (size_t i = nwords; i > 0; i--) {
        size_t idx = i - 1;
        /* Each word is 2^64, so shift result by 2^64 mod p */
        uint64_t word_mod = words[idx] % p;
        /* result = (result * 2^64 + word_mod) % p */
        /* Use 128-bit arithmetic for safety */
        for (int b = 0; b < 64; b++) {
            result = (result * 2) % p;
        }
        result = (result + word_mod) % p;
    }
    return result;
}

bool cc_func_eq_randomized(const cc_bits_t *x, const cc_bits_t *y,
                           uint64_t *shared_random_tape, size_t tape_len,
                           double *error_prob) {
    (void)shared_random_tape;
    (void)tape_len;

    if (!x || !y) return false;
    if (x->nbits != y->nbits) return false;

    /* For n-bit inputs, use primes up to N = n^3.
     * A non-zero integer ≤ 2^n has at most n distinct prime factors.
     * So Pr[p divides |x-y|] ≤ n / π(N) ≈ n / (N/ln N) ≈ n ln N / N.
     * For N = n^3, this is O(log n / n²). */
    size_t N = x->nbits * x->nbits * x->nbits;
    if (N < 100) N = 100;

    size_t num_primes = 0;
    size_t *primes = generate_primes(N, &num_primes);
    if (!primes || num_primes == 0) {
        if (error_prob) *error_prob = 1.0;
        return false;
    }

    /* Pick a random prime (simulated via hash of inputs for determinism) */
    size_t idx = (x->words[0] * 6364136223846793005ULL +
                  y->words[0] * 1442695040888963407ULL) % num_primes;
    uint64_t p = primes[idx];

    /* Compute fingerprints */
    uint64_t fx = bigint_mod(x->words, x->nwords, p);
    uint64_t fy = bigint_mod(y->words, y->nwords, p);

    free(primes);

    /* Error probability: P[error] ≤ n * ln(N) / N (very small for N=n^3) */
    if (error_prob) {
        *error_prob = (double)(x->nbits) * log((double)N) / (double)N;
    }

    return (fx == fy);
}

/* ================================================================== *
 *  L6: Disjointness — DISJ_n
 *  DISJ_n(x,y) = 1 iff x ∩ y = ∅ (i.e., ∀i: ¬(x_i ∧ y_i))
 *
 *  D(DISJ) = n+1
 *  R_pub(DISJ) = Θ(n)  —  randomization doesn't help asymptotically!
 *
 *  This makes DISJ the quintessential "hard" problem in communication
 *  complexity. The linear lower bound was proven by Kalyanasundaram
 *  and Schnitger (1987) using the discrepancy method, and later
 *  simplified by Razborov (1990).
 * ================================================================== */

bool cc_func_disj(const cc_bits_t *x, const cc_bits_t *y) {
    if (!x || !y) return false;
    size_t n = (x->nbits < y->nbits) ? x->nbits : y->nbits;
    for (size_t i = 0; i < n; i++) {
        if (cc_bits_get(x, i) && cc_bits_get(y, i)) {
            return false;  /* Intersection found */
        }
    }
    return true;  /* Disjoint */
}

bool cc_func_disj_threshold(const cc_bits_t *x, const cc_bits_t *y, size_t k) {
    if (!x || !y) return false;
    size_t n = (x->nbits < y->nbits) ? x->nbits : y->nbits;
    size_t intersection_size = 0;
    for (size_t i = 0; i < n; i++) {
        if (cc_bits_get(x, i) && cc_bits_get(y, i)) {
            intersection_size++;
            if (intersection_size >= k) return false;
        }
    }
    return true;  /* Intersection size < k */
}

/* ================================================================== *
 *  L6: Inner Product mod 2 — IP_n
 *
 *  IP_n(x,y) = Σ_{i=0}^{n-1} x_i·y_i  (mod 2)
 *
 *  Communication matrix M_IP is the Hadamard matrix H_{2^n}:
 *    M[x][y] = (-1)^{IP(x,y)}  (in ±1 representation)
 *    H_{2^n} is Hadamard: H·H^T = 2^n·I, so rank = 2^n.
 *
 *  Therefore D(IP) ≥ log_2(rank) = n.
 *
 *  This is the canonical example where the log-rank bound gives an
 *  optimal lower bound. Randomized complexity is also Θ(n) because
 *  the ε-approximate rank remains exponential (Forster 2002).
 * ================================================================== */

bool cc_func_ip2(const cc_bits_t *x, const cc_bits_t *y) {
    if (!x || !y) return false;
    size_t n = (x->nbits < y->nbits) ? x->nbits : y->nbits;
    bool parity = false;
    for (size_t i = 0; i < n; i++) {
        if (cc_bits_get(x, i) && cc_bits_get(y, i)) {
            parity = !parity;
        }
    }
    return parity;
}

uint64_t cc_func_ip_mod(const cc_bits_t *x, const cc_bits_t *y, uint64_t p) {
    if (!x || !y) return 0;
    if (p == 0) return 0;
    size_t n = (x->nbits < y->nbits) ? x->nbits : y->nbits;
    uint64_t sum = 0;
    for (size_t i = 0; i < n; i++) {
        if (cc_bits_get(x, i) && cc_bits_get(y, i)) {
            sum = (sum + 1) % p;
        }
    }
    return sum;
}

/* ================================================================== *
 *  L6: Greater-Than — GT_n
 *
 *  GT_n(x, y) = 1 iff x > y (as n-bit integers)
 *
 *  D(GT) = n+1 (trivial: Alice sends x, Bob compares)
 *
 *  R_pub(GT) = O(log n) — using binary search over the most
 *  significant differing bit.  This is an exponential separation
 *  between deterministic and randomized communication.
 *
 *  Protocol (Nisan 1993):
 *  Alice and Bob use public coins to hash prefixes and find the
 *  first position where x and y differ via binary search.
 * ================================================================== */

bool cc_func_gt(const cc_bits_t *x, const cc_bits_t *y) {
    if (!x || !y) return false;
    size_t n = (x->nbits > y->nbits) ? x->nbits : y->nbits;
    for (size_t i = n; i > 0; i--) {
        bool xb = cc_bits_get(x, i - 1);
        bool yb = cc_bits_get(y, i - 1);
        if (xb != yb) return xb;  /* x has 1 where y has 0 → x > y */
    }
    return false;  /* x == y */
}

/* ================================================================== *
 *  L6: Hamming Distance
 *
 *  HAM(x,y) = number of positions where x and y differ.
 *  HAM_n,d(x,y) = 1 iff Δ(x,y) ≤ d.
 *
 *  D(HAM_threshold) = Ω(n) (hard even with randomization up to
 *  constant factor approximation)
 *
 *  However, the gap-Hamming problem (distinguishing Δ ≤ n/2-√n
 *  from Δ ≥ n/2+√n) has randomized complexity O(1/ε²), and
 *  its one-way randomized complexity is Θ(min{n, 1/ε²}).
 *
 *  This forms the basis of many streaming and sketching lower bounds.
 * ================================================================== */

size_t cc_func_hamming_dist(const cc_bits_t *x, const cc_bits_t *y) {
    if (!x || !y) return 0;
    size_t n = (x->nbits < y->nbits) ? x->nbits : y->nbits;

    /* Compute XOR words and popcount */
    size_t dist = 0;
    for (size_t i = 0; i < n; i++) {
        if (cc_bits_get(x, i) != cc_bits_get(y, i)) {
            dist++;
        }
    }
    return dist;
}

bool cc_func_ham_threshold(const cc_bits_t *x, const cc_bits_t *y, size_t d) {
    return cc_func_hamming_dist(x, y) <= d;
}

/* ================================================================== *
 *  L6: INDEX
 *
 *  INDEX_n: Alice has x ∈ {0,1}^n, Bob has i ∈ [n].
 *  INDEX_n(x,i) = x_i.
 *
 *  D(INDEX) = n+1 (trivial one-way: Alice sends x)
 *  R^{one-way}(INDEX) = Ω(n) (even randomized one-way is hard)
 *  R^{two-way}(INDEX) = O(log n)   (two-way helps exponentially!)
 *
 *  This is the canonical problem separating one-way from two-way
 *  randomized communication complexity.
 * ================================================================== */

bool cc_func_index(const cc_bits_t *x, size_t i, size_t n) {
    if (!x || i >= n) return false;
    return cc_bits_get(x, i);
}

/* ================================================================== *
 *  L6: MEDIAN
 *
 *  Alice and Bob each hold a sorted array of n integers in [0, M].
 *  They want to compute the median of the 2n-element multiset.
 *
 *  Non-trivial protocol: Binary search on the range [0, M], at each
 *  step Alice and Bob each report how many of their elements are ≤ mid.
 *  Cost: O(log² M) bits.  This is optimal (Karchmer 2003).
 * ================================================================== */

uint64_t cc_func_median(const uint64_t *a, const uint64_t *b, size_t n) {
    if (!a || !b || n == 0) return 0;

    /* Find overall min and max */
    uint64_t lo = (a[0] < b[0]) ? a[0] : b[0];
    uint64_t hi = (a[n-1] > b[n-1]) ? a[n-1] : b[n-1];

    /* Lower median: element at 1-indexed position n, 0-indexed n-1.
     * count(≤v) ≤ n-1 gives us the value at position n-1. */
    size_t target = n - 1;

    while (lo < hi) {
        uint64_t mid = lo + (hi - lo) / 2;

        /* Count elements ≤ mid in a and b */
        size_t count = 0;

        /* Binary search in a */
        size_t l = 0, r = n;
        while (l < r) {
            size_t m = l + (r - l) / 2;
            if (a[m] <= mid) l = m + 1;
            else r = m;
        }
        count += l;

        /* Binary search in b */
        l = 0; r = n;
        while (l < r) {
            size_t m = l + (r - l) / 2;
            if (b[m] <= mid) l = m + 1;
            else r = m;
        }
        count += l;

        if (count <= target) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    return lo;
}

/* ================================================================== *
 *  L6: Pattern Matrix
 *
 *  The pattern matrix F ∘ g^n is a fundamental construction in
 *  lifting theorems (see mini-lifting-theorems). It combines an
 *  outer function F with an inner gadget g applied n times.
 * ================================================================== */

bool cc_func_pattern_matrix(cc_outer_func_t F,
                            cc_gadget_func_t g,
                            const size_t *xs, const size_t *ys,
                            size_t n, void *gctx) {
    if (!F || !g || !xs || !ys) return false;

    uint8_t *gadget_outputs = (uint8_t *)malloc(n * sizeof(uint8_t));
    if (!gadget_outputs) return false;

    for (size_t i = 0; i < n; i++) {
        gadget_outputs[i] = g(xs[i], ys[i], gctx) ? 1 : 0;
    }

    bool result = F(gadget_outputs, n);
    free(gadget_outputs);
    return result;
}

/* ================================================================== *
 *  L7: Applications
 * ================================================================== */

size_t cc_streaming_lower_bound(size_t n, size_t cc_lower_bound) {
    /* The reduction: a streaming algorithm with space S bits for
     * a data stream problem implies a one-way communication protocol
     * with cost S.  Therefore S ≥ D¹(f).
     *
     * For DISTINCT-ELEMENTS with universe size N, the communication
     * lower bound from DISJ gives S = Ω(N) for exact counting and
     * S = Ω(N) for (1±ε)-approximation.
     */
    (void)n;
    return cc_lower_bound;
}

double cc_vlsi_at2_lower_bound(size_t D_f) {
    /* Thompson's AT² lower bound (1979):
     *   For any VLSI circuit computing f with area A and time T,
     *   AT² ≥ D(f)² / 4.
     *
     * Proof sketch: cut the chip in half; the communication across
     * the cut is bounded by O(√A) bits per cycle, and T/2 cycles
     * are available, so at most O(T√A) bits can cross.  This must
     * be ≥ D(f)/2 (half the inputs are on each side).
     *
     * Thus: T√A ≥ D(f)/2 → AT² ≥ D(f)²/4.
     */
    double D = (double)D_f;
    return (D * D) / 4.0;
}

size_t cc_cell_probe_lower_bound(size_t D_f, size_t cell_size) {
    /* In the cell-probe model, each probe reads a cell of w bits.
     * A data structure with probe complexity t induces a communication
     * protocol where Alice probes the data structure and sends the
     * contents to Bob.  The communication is t * w bits.
     *
     * Therefore: t * w ≥ D(f) → t ≥ D(f) / w.
     *
     * This yields fundamental lower bounds for data structures:
     *   - Predecessor search: t = Ω(log n / log log n) (Beame-Fich 2002)
     *   - Dynamic connectivity: t = Ω(log n) (Patrascu-Demaine 2006)
     */
    if (cell_size == 0) return D_f;
    return (D_f + cell_size - 1) / cell_size;  /* ceil(D_f / cell_size) */
}
