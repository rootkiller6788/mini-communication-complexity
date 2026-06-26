/*
 * mcc_nih.h — Multiparty Number-In-Hand Communication Complexity Model
 *
 * Main header for the mini-multiparty-nih-model submodule.
 *
 * This submodule implements the k-party Number-In-Hand (NIH) model
 * of communication complexity, covering:
 *
 * L1 — Definitions:
 *   - k-party NIH protocol, deterministic/randomized/nondeterministic
 *   - Simultaneous Messages (SM) model
 *   - Coordinator model
 *   - Communication cost measures
 *   - Protocol tree, cylinder intersection
 *
 * L2 — Core Concepts:
 *   - Protocol decomposition and cylinder intersections
 *   - Communication matrix → tensor generalization
 *   - Public vs private randomness
 *   - Information complexity
 *   - Direct sum decomposition
 *
 * L3 — Mathematical Structures:
 *   - k-dimensional communication tensor
 *   - Cylinder algebra for multiparty protocols
 *   - Rank methods over real numbers
 *   - Probability distributions over product spaces
 *
 * L4 — Fundamental Laws:
 *   - Deterministic lower bound via fooling set (log of size)
 *   - Randomized lower bound via discrepancy method
 *   - Information complexity lower bound (IC ≤ R)
 *   - Rank lower bound (D ≥ log rank)
 *   - Cylinder intersection cover number lower bound
 *
 * L5 — Algorithms/Methods:
 *   - Efficient DISJ_k protocol with NIH communication
 *   - AMS sketch for F_2 estimation
 *   - Count-Min sketch for heavy hitters
 *   - Rabin-Karp fingerprinting for EQ_k
 *   - Median/quantile computation via distributed binary search
 *   - FedAvg for federated gradient aggregation
 *
 * L6 — Canonical Problems:
 *   - k-party Set Disjointness (DISJ_k)
 *   - k-party Equality (EQ_k)
 *   - k-party Inner Product (IP_k, GIP_k)
 *   - Frequency moments (F_0, F_1, F_2, F_∞)
 *   - Heavy hitters (HH)
 *   - k-party median/quantile
 *
 * L7 — Applications:
 *   - Distributed database join optimization
 *   - Multi-site network traffic monitoring
 *   - Federated learning communication
 *   - Sensor network aggregation (smart grid)
 *
 * L8 — Advanced Topics:
 *   - Information complexity for multiparty NIH
 *   - Direct sum theorems
 *   - NIH vs NOF model separations
 *   - Communication-security tradeoffs
 *
 * L9 — Research Frontiers:
 *   - Quantum multiparty communication complexity
 *   - Interactive proofs in multiparty model
 *   - Communication-efficient distributed learning
 *
 * Reference:
 *   Kushilevitz, E. and Nisan, N. (1997). Communication Complexity.
 *     Cambridge University Press.
 *   Chattopadhyay, A. and Pitassi, T. (2016). The Story of Disjointness.
 *     In ACM SIGACT News.
 *   Braverman, M., Garg, A., Pankratov, D., Weinstein, O. (2013).
 *     From Information to Exact Communication. In STOC '13.
 *   Alon, N., Matias, Y., Szegedy, M. (1999). The Space Complexity of
 *     Approximating the Frequency Moments. In JCSS.
 *
 * Courses:
 *   MIT 6.841 — Advanced Complexity Theory
 *   Stanford CS254 — Computational Complexity
 *   Berkeley CS278 — Computational Complexity
 *   CMU 15-855 — Graduate Complexity Theory
 *   Princeton COS 522 — Computational Complexity
 *   Caltech CS 151 — Complexity Theory
 *   Cambridge Part III — Advanced Complexity Theory
 *   Oxford — Advanced Complexity Theory
 *   ETH 263-4650 — Advanced Complexity
 */

#ifndef MCC_NIH_H
#define MCC_NIH_H

#include "mcc_nih_types.h"
#include "mcc_nih_protocol.h"
#include "mcc_nih_lower_bounds.h"
#include "mcc_nih_functions.h"
#include "mcc_nih_applications.h"

/* Library version */
#define MCC_NIH_VERSION_MAJOR 1
#define MCC_NIH_VERSION_MINOR 0

/* ================================================================
 * Utility Functions
 * ================================================================ */

/* Simple 64-bit xorshift PRNG (Marsaglia, 2003) */
uint64_t mcc_xorshift_next(MCCRng *rng);

/* Initialize PRNG with a seed */
void mcc_rng_init(MCCRng *rng, uint64_t seed);

/* Generate a random 64-bit number */
uint64_t mcc_rng_rand64(MCCRng *rng);

/* Generate a random integer in [0, max) */
uint64_t mcc_rng_rand_range(MCCRng *rng, uint64_t max);

/* Hash function: (a*x + b) mod p for large prime p */
uint64_t mcc_hash_universal(uint64_t x, uint64_t a, uint64_t b, uint64_t p);

/* 4-wise independent hash (for AMS sketch) */
int mcc_hash_4wise(uint64_t x, uint64_t seed, int num_buckets);

/* Pack an array of bits into uint64_t words */
void mcc_pack_bits(const int *bits, size_t n, uint64_t *out);

/* Unpack uint64_t words to an array of bits */
void mcc_unpack_bits(const uint64_t *packed, size_t n, int *out);

/* Print a 64-bit value as a binary string */
void mcc_print_binary(uint64_t x, int n_bits);

/* Print a bitset (array of uint64_t) */
void mcc_print_bitset(const uint64_t *data, size_t n_bits);

/* Count the number of set bits in a uint64_t (popcount) */
int mcc_popcount(uint64_t x);

/* Count set bits in a bitset */
size_t mcc_popcount_bitset(const uint64_t *data, size_t n_bits);

/* Compute the number of uint64_t words needed for n bits */
static inline size_t mcc_words_for_bits(size_t n) {
    return (n + 63) / 64;
}

#endif /* MCC_NIH_H */
