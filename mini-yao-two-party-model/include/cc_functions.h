/**
 * @file cc_functions.h
 * @brief Canonical Communication Problems (L6)
 *
 * Reference: Kushilevitz & Nisan (1997), Chapters 1–3.
 *            Rao & Yehudayoff (2020), Chapters 1–2.
 *
 * These are the classic functions studied in communication complexity.
 * Each function maps X × Y → {0,1} (or a small set), defined over
 * n-bit strings.
 *
 * Knowledge Coverage:
 *   L6 (Canonical Problems): EQ, DISJ, IP, GT, HAM, INDEX, MED
 *   L7 (Applications): Data stream lower bounds, VLSI area-time
 */

#ifndef CC_FUNCTIONS_H
#define CC_FUNCTIONS_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  Bit-string helpers
 * ------------------------------------------------------------------ */

/**
 * @brief Pack n-bit vector into an array of 64-bit words.
 *
 * For n ≤ 64, a single uint64_t suffices. For larger n, multiple words.
 */
typedef struct {
    size_t  nbits;      /**< Number of bits in the string */
    size_t  nwords;     /**< Number of 64-bit words used */
    uint64_t *words;    /**< Bit-packed representation */
} cc_bits_t;

cc_bits_t *cc_bits_create(size_t nbits);
void cc_bits_destroy(cc_bits_t *bits);
bool cc_bits_get(const cc_bits_t *bits, size_t i);
void cc_bits_set(cc_bits_t *bits, size_t i, bool val);
uint64_t cc_bits_to_u64(const cc_bits_t *bits);
void cc_bits_from_u64(cc_bits_t *bits, uint64_t val);
size_t cc_bits_popcount(const cc_bits_t *bits);
size_t cc_bits_hamming_weight(const cc_bits_t *bits);  /* alias */
bool cc_bits_equal(const cc_bits_t *a, const cc_bits_t *b);
void cc_bits_print(const cc_bits_t *bits);

/* ------------------------------------------------------------------ *
 *  L6: Equality — EQ_n(x, y) = 1 iff x = y
 *
 *  D(EQ) = n+1 (deterministic)
 *  R_pub(EQ) = O(1) (randomized public coins, error ≤ 1/3)
 *  R_pri(EQ) = O(log n) (randomized private coins)
 *
 *  Application: Set reconciliation, fingerprinting, data stream algorithms.
 *  Theorem (Yao 1979): The randomized communication complexity of EQ
 *  with private coins is Θ(log n).
 * ------------------------------------------------------------------ */

/**
 * @brief EQ_n: Returns 1 iff x == y (both n-bit strings).
 */
bool cc_func_eq(size_t n, const cc_bits_t *x, const cc_bits_t *y);

/**
 * @brief Randomized EQ protocol using polynomial identity testing.
 *
 * Alice and Bob share a random prime p ∈ [2, N].  Alice sends
 * (x mod p) and p; Bob compares (y mod p).
 *
 * Error probability ≤ (n log N) / π(N) where π(N) is prime count.
 * For N = n^3, error ≤ O(1/n).
 *
 * This illustrates the power of public randomness: O(log N) bits
 * versus Ω(n) for deterministic protocols.
 */
typedef struct {
    uint64_t prime;       /**< Shared random prime */
    uint64_t fingerprint; /**< x mod prime */
} cc_eq_randomized_msg_t;

bool cc_func_eq_randomized(const cc_bits_t *x, const cc_bits_t *y,
                           uint64_t *shared_random_tape, size_t tape_len,
                           double *error_prob);

/* ------------------------------------------------------------------ *
 *  L6: Disjointness — DISJ_n(x, y) = 1 iff ∀i: ¬(x_i ∧ y_i)
 *
 *  D(DISJ) = n+1 (trivial upper bound)
 *  R_pub(DISJ) = Θ(n) (randomized, Kalyanasundaram-Schnitger 1987)
 *  Q(DISJ) = Θ(√n) (quantum, Razborov 2002)
 *
 *  This is the canonical "hard" problem: it remains difficult even
 *  with randomization.  The linear lower bound is a cornerstone result.
 *  Application: Database join emptiness, set intersection.
 * ------------------------------------------------------------------ */

bool cc_func_disj(const cc_bits_t *x, const cc_bits_t *y);

/**
 * @brief DISJ with threshold k: returns 1 iff |x ∩ y| < k.
 *
 * For k = Θ(n), the randomized complexity is Ω(n).
 */
bool cc_func_disj_threshold(const cc_bits_t *x, const cc_bits_t *y, size_t k);

/* ------------------------------------------------------------------ *
 *  L6: Inner Product — IP_n(x, y) = Σ_i x_i·y_i mod 2
 *
 *  D(IP) = n+1 (deterministic — trivial only)
 *  R(IP)  = n+1 (randomized doesn't help!)
 *  Q(IP)  = n+1 (even quantum doesn't help!)
 *
 *  IP is the hardest Boolean function in communication complexity:
 *  its communication matrix is a Hadamard matrix, which is full-rank
 *  over GF(2).  This gives the strongest possible lower bound via
 *  the log-rank method.
 *
 *  Theorem: rank_{GF(2)}(M_IP) = 2^n - 1, hence D(IP) ≥ n.
 * ------------------------------------------------------------------ */

bool cc_func_ip2(const cc_bits_t *x, const cc_bits_t *y);

/**
 * @brief Generalized Inner Product over GF(p).
 *
 * @param p  Prime modulus (must be ≤ 2^16 for efficiency).
 */
uint64_t cc_func_ip_mod(const cc_bits_t *x, const cc_bits_t *y, uint64_t p);

/* ------------------------------------------------------------------ *
 *  L6: Greater-Than — GT_n(x, y) = 1 iff x > y (as integers)
 *
 *  D(GT) = n+1
 *  R(GT) = O(log n) (randomized, using binary search ideas)
 *
 *  Application: Private comparison, secure auctions.
 * ------------------------------------------------------------------ */

bool cc_func_gt(const cc_bits_t *x, const cc_bits_t *y);

/* ------------------------------------------------------------------ *
 *  L6: Hamming Distance — HAM_{n,d}(x,y) = 1 iff Δ(x,y) ≤ d
 *
 *  D(HAM) = Θ(n) for d = n/2
 *  R(HAM) = Θ(1/ε²) for (1±ε)-approximation
 *
 *  This is the basis for sketching and streaming algorithms.
 * ------------------------------------------------------------------ */

bool cc_func_ham_threshold(const cc_bits_t *x, const cc_bits_t *y, size_t d);

/**
 * @brief Compute the exact Hamming distance between x and y.
 */
size_t cc_func_hamming_dist(const cc_bits_t *x, const cc_bits_t *y);

/* ------------------------------------------------------------------ *
 *  L6: INDEX — INDEX_n(x, i) = x_i
 *
 *  Alice has x ∈ {0,1}^n, Bob has i ∈ [n].
 *
 *  D(INDEX) = n+1 (Alice must send full x)
 *  R_one-way(INDEX) = Ω(n) (even randomized one-way is linear)
 *  R_two-way(INDEX) = Θ(log n) (two-way helps!)
 *
 *  This separates one-way from two-way communication complexity.
 * ------------------------------------------------------------------ */

bool cc_func_index(const cc_bits_t *x, size_t i, size_t n);

/* ------------------------------------------------------------------ *
 *  L6: MEDIAN — MED(x, y) = median of multiset x ∪ y
 *
 *  Alice and Bob each hold a sorted list of n numbers.
 *  D(MED) = O(log² n), a non-trivial protocol exists.
 * ------------------------------------------------------------------ */

uint64_t cc_func_median(const uint64_t *a, const uint64_t *b, size_t n);

/* ------------------------------------------------------------------ *
 *  L6: Pattern Matrix Problem — F ∘ g gadget composition
 *
 *  For a function F: {0,1}^k → {0,1} and gadget g: X×Y → {0,1},
 *  the pattern matrix F ∘ g^n is defined by:
 *    (F ∘ g^n)((x_1,...,x_n),(y_1,...,y_n)) = F(g(x_1,y_1),...,g(x_n,y_n))
 *
 *  The pattern matrix method (Sherstov 2008) gives strong lower bounds
 *  by combining discrepancy with dual polynomials.
 *
 *  Here we provide a generic constructor for pattern matrices.
 * ------------------------------------------------------------------ */

/**
 * @brief Compose a function F with gadget g n times.
 *
 * @param F     Outer function, takes n boolean inputs.
 * @param g     Inner gadget, takes a single x,y pair.
 * @param xs    Array of n Alice inputs (each for one copy of g).
 * @param ys    Array of n Bob   inputs (each for one copy of g).
 * @param n     Number of copies (gadget arity for F).
 * @param gctx  Context for gadget g.
 * @return      F(g(x_1,y_1), ..., g(x_n,y_n)).
 */
typedef bool (*cc_outer_func_t)(const uint8_t *bits, size_t n);
typedef bool (*cc_gadget_func_t)(size_t x, size_t y, void *ctx);

bool cc_func_pattern_matrix(cc_outer_func_t F,
                            cc_gadget_func_t g,
                            const size_t *xs, const size_t *ys,
                            size_t n, void *gctx);

/* ------------------------------------------------------------------ *
 *  L7: Applications
 * ------------------------------------------------------------------ */

/**
 * @brief Streaming lower-bound via communication complexity.
 *
 * Given a one-pass streaming algorithm using S bits of space for
 * a function f, we obtain a one-way communication protocol for f
 * with cost S.  Hence: S ≥ D¹(f).
 *
 * This function derives the streaming space lower bound for a given
 * communication function.  Specifically, it computes the set-disjointness
 * lower bound: any streaming algorithm for DISTINCT-ELEMENTS requires
 * Ω(n) space.
 *
 * @param n        Input size.
 * @param cc_lower_bound  Known communication lower bound for the problem.
 * @return         Streaming space lower bound in bits.
 */
size_t cc_streaming_lower_bound(size_t n, size_t cc_lower_bound);

/**
 * @brief VLSI area-time lower bound via communication complexity.
 *
 * Theorem (Thompson 1979): If a VLSI chip computes f with area A
 * and time T, then AT² ≥ D²(f)/4.
 *
 * This connects the physical layout of a circuit to the abstract
 * communication complexity of the function it computes.
 *
 * @param D_f  Deterministic communication complexity of f.
 * @return     Lower bound on AT² product.
 */
double cc_vlsi_at2_lower_bound(size_t D_f);

/**
 * @brief Data structure cell-probe lower bound.
 *
 * Any data structure for a problem with communication complexity D
 * requires Ω(D) probes in the cell-probe model.
 *
 * @param D_f     Communication complexity.
 * @param cell_size  Bits per cell.
 * @return        Probe lower bound.
 */
size_t cc_cell_probe_lower_bound(size_t D_f, size_t cell_size);

#ifdef __cplusplus
}
#endif

#endif /* CC_FUNCTIONS_H */
