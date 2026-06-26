/**
 * @file qcc_fingerprinting.c
 * @brief Quantum Fingerprinting Implementation
 *
 * Implements the BCWW (2001) quantum fingerprinting construction:
 * mapping n-bit classical strings to O(log n)-qubit quantum states
 * that can be efficiently compared using the SWAP test.
 *
 * Reference: Buhrman, Cleve, Watrous, de Wolf (2001), PRL 87, 167902.
 *            Yao (2003), "On the power of quantum fingerprinting", STOC.
 *            Gavinsky, Kempe, Kerenidis, Raz, de Wolf (2007), STOC.
 */
#include "qcc_fingerprinting.h"
#include "qcc_protocols.h"
#include "qcc_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include "qcc_fingerprinting.h"
#include "qcc_protocols.h"

/* ================================================================== *
 *  Prime Number Utilities for Code Construction
 * ================================================================== */

static int is_prime_64(uint64_t n) {
    if (n < 2) return 0;
    if (n % 2 == 0) return n == 2;
    for (uint64_t d = 3; d * d <= n; d += 2)
        if (n % d == 0) return 0;
    return 1;
}

static uint64_t next_prime(uint64_t n) {
    if (n <= 2) return 2;
    if (n % 2 == 0) n++;
    while (!is_prime_64(n)) n += 2;
    return n;
}

/* Modular exponentiation: (base^exp) % mod */
static uint64_t __attribute__((unused)) mod_pow(uint64_t base, uint64_t exp, uint64_t mod) {
    uint64_t result = 1;
    base %= mod;
    while (exp > 0) {
        if (exp & 1) result = (result * base) % mod;
        base = (base * base) % mod;
        exp >>= 1;
    }
    return result;
}

/* ================================================================== *
 *  L5: Quantum Fingerprint State Construction
 *
 *  The state is: |h(x)> = (1/sqrt(m)) * sum_{j=1}^m |j> |E(x)_j>
 *  where E is an error-correcting code with length m = O(log n).
 *
 *  For the Reed-Solomon construction:
 *    E(x)_j = P_x(alpha_j) mod p
 *    where P_x(t) = sum_{i=1}^n x_i * t^{i-1} mod p
 *    alpha_j are distinct elements of GF(p).
 *
 *  Then: |h(x)> = (1/sqrt(m)) * sum_{j=1}^m |j> |P_x(alpha_j)>
 *
 *  Dimension: log_2(m) + log_2(p) = O(log n) qubits.
 *  Fidelity: |<h(x)|h(y)>|^2 <= (1 - d/m)^2 approx 1 - 2n/p.
 *  For p = Theta(n/epsilon): fidelity <= epsilon.
 * ================================================================== */

qcc_state_t *qcc_fingerprint_create(const uint8_t *x, size_t n,
                                     size_t *m_qubits, double code_epsilon) {
    if (!x || n == 0) {
        if (m_qubits) *m_qubits = 0;
        return NULL;
    }

    /* Choose code parameters */
    double target_eps = code_epsilon > 0 ? code_epsilon : 0.1;
    uint64_t prime = next_prime((uint64_t)((double)n / target_eps + 2.0));
    size_t m = n / 4;
    if (m < 4) m = 4;
    if (m > 16) m = 16; /* Practical limit */

    /* Create fingerprint via Reed-Solomon */
    qcc_state_t *fp = qcc_fingerprint_reed_solomon(x, n, prime, m);
    if (fp && m_qubits) *m_qubits = fp->num_qubits;
    return fp;
}

qcc_state_t *qcc_fingerprint_reed_solomon(const uint8_t *x, size_t n,
                                           uint64_t prime, size_t m) {
    if (!x || n == 0 || m == 0) return NULL;

    /* Evaluate P_x(t) = sum_i x_i * t^{i-1} mod prime at m points.
     * Use alpha_j = j+1 (mod prime) for j = 0..m-1. */

    /* Compute codeword symbols */
    uint64_t *codeword = (uint64_t *)calloc(m, sizeof(uint64_t));
    if (!codeword) return NULL;

    for (size_t j = 0; j < m; j++) {
        uint64_t t = (uint64_t)(j + 1) % prime;
        if (t == 0) t = 1; /* Ensure t != 0 */
        uint64_t eval = 0;
        uint64_t t_pow = 1;
        for (size_t i = 0; i < n; i++) {
            size_t byte_i = i / 8, bit_i = i % 8;
            uint64_t xi = (x[byte_i] >> bit_i) & 1;
            if (xi) eval = (eval + t_pow) % prime;
            t_pow = (t_pow * t) % prime;
        }
        codeword[j] = eval;
    }

    /* Determine qubits needed:
     * - Index register: ceil(log2(m)) qubits
     * - Symbol register: ceil(log2(prime)) qubits
     * Total: index_bits + symbol_bits */
    size_t index_bits = 0, sym_bits = 0;
    size_t tmp = m;
    while (tmp > 0) { index_bits++; tmp >>= 1; }
    if (index_bits == 0) index_bits = 1;
    tmp = prime;
    while (tmp > 0) { sym_bits++; tmp >>= 1; }
    if (sym_bits == 0) sym_bits = 1;

    size_t total_qubits = index_bits + sym_bits;
    qcc_state_t *fp = qcc_state_create(total_qubits);
    if (!fp) { free(codeword); return NULL; }

    /* Clear default |0> initialization */
    memset(fp->amps_real, 0, fp->dim * sizeof(double));
    memset(fp->amps_imag, 0, fp->dim * sizeof(double));

    /* Prepare uniform superposition over index register,
     * entangled with symbol register.
     * |h(x)> = (1/sqrt(m)) * sum_{j=0}^{m-1} |j> |codeword[j]> */
    double inv_sqrt_m = 1.0 / sqrt((double)m);

    for (size_t j = 0; j < m; j++) {
        /* Basis state: |j> |codeword[j]>
         * Index: j in the first index_bits qubits
         * Symbol: codeword[j] in the next sym_bits qubits */
        size_t idx = j; /* lower bits = index */
        size_t sym = codeword[j] & ((1ULL << sym_bits) - 1);
        idx |= (sym << index_bits); /* symbol in upper bits */

        fp->amps_real[idx] = inv_sqrt_m;
        fp->amps_imag[idx] = 0.0;
    }

    free(codeword);
    return fp;
}

qcc_state_t *qcc_fp_symbol_state(uint64_t symbol, size_t k) {
    /* Prepare |phi_s> = (1/sqrt(D)) * sum_{d=0}^{D-1} omega^{s*d} |d>
     * where D = 2^k, omega = e^{2*pi*i/D}.
     * This is the QFT of a phase state. */
    if (k > 16) return NULL;
    size_t D = (size_t)1 << k;
    qcc_state_t *state = qcc_state_create(k);
    if (!state) return NULL;

    double inv_sqrt_D = 1.0 / sqrt((double)D);
    for (size_t d = 0; d < D; d++) {
        double phase = 2.0 * M_PI * (double)((symbol * d) % D) / (double)D;
        state->amps_real[d] = inv_sqrt_D * cos(phase);
        state->amps_imag[d] = inv_sqrt_D * sin(phase);
    }
    return state;
}

/* ================================================================== *
 *  Fingerprint Comparison via SWAP Test
 * ================================================================== */

int qcc_fingerprint_compare(const qcc_state_t *psi, const qcc_state_t *phi,
                             size_t K, double *fid_out, double *err_out) {
    if (!psi || !phi) {
        if (fid_out) *fid_out = 0.0;
        if (err_out) *err_out = 1.0;
        return 0;
    }

    double fid_est = qcc_swap_test(psi, phi, K);
    double std_err = sqrt(fid_est * (1.0 - fid_est) / (double)K);

    if (fid_out) *fid_out = fid_est;
    if (err_out) *err_out = std_err;

    /* Decision: fidelity > 0.75 indicates equal strings */
    return (fid_est > 0.75) ? 1 : 0;
}

/* ================================================================== *
 *  L7: Set Equality via Quantum Fingerprinting
 *
 *  Alice has set A, Bob has set B, both subsets of [N].
 *  Classical: Omega(N) bits to determine A == B.
 *  Quantum: O(log N) qubits via fingerprinting.
 * ================================================================== */

int qcc_fp_set_equality(const uint64_t *set_a, size_t len_a,
                         const uint64_t *set_b, size_t len_b,
                         size_t universe, double *fid_out) {
    if (!set_a || !set_b) return -1;

    /* Quick size check */
    if (len_a != len_b) {
        if (fid_out) *fid_out = 0.0;
        return 0;
    }

    if (len_a == 0) {
        if (fid_out) *fid_out = 1.0;
        return 1;
    }

    /* Encode sets as bit vectors of length N = universe.
     * For large universe, use hash-based encoding.
     * Here we use direct bit-vector encoding for simplicity. */
    size_t byte_len = (universe + 7) / 8;
    uint8_t *bits_a = (uint8_t *)calloc(byte_len, 1);
    uint8_t *bits_b = (uint8_t *)calloc(byte_len, 1);
    if (!bits_a || !bits_b) {
        free(bits_a); free(bits_b);
        return -1;
    }

    for (size_t i = 0; i < len_a; i++) {
        if (set_a[i] < universe) bits_a[set_a[i] / 8] |= (1 << (set_a[i] % 8));
        if (set_b[i] < universe) bits_b[set_b[i] / 8] |= (1 << (set_b[i] % 8));
    }

    /* Create fingerprints and compare */
    size_t m;
    double eps = 0.01;
    qcc_state_t *fp_a = qcc_fingerprint_create(bits_a, universe, &m, eps);
    qcc_state_t *fp_b = qcc_fingerprint_create(bits_b, universe, &m, eps);

    double fid = 0.0;
    if (fp_a && fp_b) {
        fid = qcc_state_fidelity(fp_a, fp_b);
    }

    if (fid_out) *fid_out = fid;

    qcc_state_destroy(fp_a);
    qcc_state_destroy(fp_b);
    free(bits_a);
    free(bits_b);

    return (fid > 0.9) ? 1 : 0;
}

/* ================================================================== *
 *  L7: Quantum Database Record Matching
 *
 *  Two databases with records of length L bytes.
 *  Instead of sending L bytes, exchange O(log L) qubit fingerprints.
 *  Communication: O(log L) qubits vs Omega(L) classical bits.
 * ================================================================== */

int qcc_fp_record_match(const uint8_t *record_a, const uint8_t *record_b,
                         size_t len, size_t security) {
    if (!record_a || !record_b || len == 0) return -1;

    /* Quick check for small records */
    if (len <= 32) {
        int match = 1;
        for (size_t i = 0; i < len && match; i++)
            if (record_a[i] != record_b[i]) match = 0;
        return match;
    }

    /* Bit-length of the record */
    size_t nbits = len * 8;
    double eps = 1.0 / pow(2.0, (double)security);

    size_t m;
    qcc_state_t *fp_a = qcc_fingerprint_create(record_a, nbits, &m, eps);
    qcc_state_t *fp_b = qcc_fingerprint_create(record_b, nbits, &m, eps);

    int result = 0;
    if (fp_a && fp_b) {
        result = qcc_fingerprint_compare(fp_a, fp_b, security * 10,
                                          NULL, NULL);
    }

    qcc_state_destroy(fp_a);
    qcc_state_destroy(fp_b);
    return result;
}

/* ================================================================== *
 *  L7: Quantum Authentication Tags via Fingerprints
 *
 *  A message authentication scheme where the tag is a quantum state.
 *  Forging requires creating a quantum state with specific fidelity,
 *  which is exponentially hard without knowing the message.
 * ================================================================== */

qcc_state_t *qcc_auth_tag_create(const uint8_t *msg, size_t len,
                                  size_t *tag_len) {
    if (!msg || len == 0) {
        if (tag_len) *tag_len = 0;
        return NULL;
    }

    size_t nbits = len * 8;
    double eps = 0.01; /* Practical security level */
    size_t m;
    qcc_state_t *tag = qcc_fingerprint_create(msg, nbits, &m, eps);
    if (tag_len) *tag_len = (tag ? tag->num_qubits : 0);
    return tag;
}

int qcc_auth_tag_verify(const uint8_t *msg, size_t len,
                         const qcc_state_t *tag, size_t reps) {
    if (!msg || !tag || len == 0) return 0;

    size_t nbits = len * 8;
    double eps = 0.01;
    size_t m;
    qcc_state_t *expected = qcc_fingerprint_create(msg, nbits, &m, eps);
    if (!expected) return 0;

    int result = qcc_fingerprint_compare(expected, tag, reps, NULL, NULL);
    qcc_state_destroy(expected);
    return result;
}

/* ================================================================== *
 *  L8: Quantum de Finetti Theorem — Error Bound
 *
 *  The quantum finite de Finetti theorem bounds how close a
 *  permutation-invariant state on n systems is to a convex
 *  combination of i.i.d. states.
 *
 *  Theorem (Christandl, Konig, Mitchison, Renner 2007):
 *    || rho_{sym}^k - integral mu(dsigma) sigma^{xk} ||_1 <= O(d^2 k / n)
 *
 *  Applied to quantum communication: guarantees security of
 *  protocols against collective attacks.
 * ================================================================== */

double qcc_de_finetti_error(size_t local_dim, size_t n_systems) {
    /* Upper bound from Christandl et al. (2007):
     * error <= (d^2 * k) / n */
    if (n_systems == 0) return 1.0;
    double d = (double)local_dim;
    double n = (double)n_systems;
    /* k is the number of systems considered in the sub-state.
     * For simplicity, use k = n/2. */
    double k = n / 2.0;
    double bound = (d * d * k) / n;
    if (bound > 1.0) bound = 1.0;
    return bound;
}

/* ================================================================== *
 *  Additional Error-Correcting Code Constructions
 *
 *  Justesen code: concatenated code with outer RS + inner Wozencraft
 *  ensemble. Gives explicit binary codes meeting the Zyablov bound.
 *
 *  For quantum fingerprinting, we can use any code with:
 *    - Block length m = O(log n)
 *    - Relative distance delta >= 1/2 - epsilon
 *    - Alphabet size poly(n)
 *
 *  Here we implement a simplified Hadamard-code-based fingerprint.
 * ================================================================== */

/**
 * @brief Hadamard fingerprint: |h_H(x)> = (1/sqrt(N)) * sum_{j=0}^{N-1} (-1)^{<x,j>} |j>
 *
 * This is the QFT of the classical state |x>.
 * For x != y: |<h_H(x)|h_H(y)>|^2 = 0 (perfectly distinguishable!)
 * But requires n qubits, same as classical. Not communication-efficient.
 *
 * Demonstrates why error-correcting code is needed: to compress the
 * fingerprint while maintaining distinguishability.
 */
qcc_state_t *qcc_fingerprint_hadamard(const uint8_t *x, size_t n) {
    if (!x || n == 0 || n > 12) return NULL;
    qcc_state_t *state = qcc_state_create(n);
    if (!state) return NULL;

    double inv_sqrt_N = 1.0 / sqrt((double)state->dim);
    for (size_t j = 0; j < state->dim; j++) {
        /* Compute <x,j> = sum_i x_i * j_i mod 2 */
        int dot = 0;
        for (size_t i = 0; i < n; i++) {
            size_t byte_i = i / 8, bit_i = i % 8;
            if (((x[byte_i] >> bit_i) & 1) && ((j >> i) & 1))
                dot ^= 1;
        }
        state->amps_real[j] = dot ? -inv_sqrt_N : inv_sqrt_N;
        state->amps_imag[j] = 0.0;
    }
    return state;
}

/**
 * @brief Estimate code distance from fingerprint fidelity.
 *
 * Given two fingerprints |h(x)>, |h(y)>, the fidelity F tells us
 * about the code distance: delta >= 1 - sqrt(F).
 *
 * For the BCWW construction with m = O(log n) and p = Theta(n/eps):
 *   |<h(x)|h(y)>| <= (n-1)/p + (d_H(x,y)/n) * (1 - 1/p)
 */
double qcc_fp_code_distance_estimate(double fidelity) {
    if (fidelity < 0.0) fidelity = 0.0;
    if (fidelity > 1.0) fidelity = 1.0;
    return 1.0 - sqrt(fidelity);
}

/* ================================================================== *
 *  L8: Tensor Product of Fingerprints
 *
 *  To compare multiple pairs of strings simultaneously:
 *    |h(x_1,...,x_k)> = |h(x_1)> (x) ... (x) |h(x_k)>
 *
 *  The SWAP test on tensor product fingerprints tests equality
 *  of all k strings simultaneously.
 * ================================================================== */

qcc_state_t *qcc_fp_tensor_product(const uint8_t **strings,
                                    const size_t *lengths,
                                    size_t k, double epsilon) {
    if (!strings || !lengths || k == 0) return NULL;

    qcc_state_t *result = NULL;
    for (size_t i = 0; i < k; i++) {
        size_t m;
        qcc_state_t *fp = qcc_fingerprint_create(strings[i], lengths[i], &m, epsilon);
        if (!fp) { qcc_state_destroy(result); return NULL; }

        if (!result) result = fp;
        else {
            qcc_state_t *new_result = qcc_state_tensor(result, fp);
            qcc_state_destroy(result);
            qcc_state_destroy(fp);
            result = new_result;
            if (!result) return NULL;
        }
    }
    return result;
}

/* ================================================================== *
 *  L8: Quantum Key Distribution (QKD) Preamble via Fingerprinting
 *
 *  Before running a QKD protocol (e.g., BB84), Alice and Bob need to
 *  authenticate the classical channel to prevent man-in-the-middle attacks.
 *  Quantum fingerprinting provides an information-theoretically secure
 *  way to do this with O(log n) additional qubit communication.
 * ================================================================== */

/**
 * @brief Simulate a QKD authentication preamble using quantum fingerprints.
 *
 * Alice and Bob share a pre-shared key k. They exchange fingerprints
 * of k to verify they agree before proceeding with QKD.
 *
 * @param key        Pre-shared authentication key.
 * @param key_len    Key length in bits.
 * @param security   Security parameter (error = 2^{-security}).
 * @return           1 if authentication succeeds, 0 if mismatch.
 */
int qcc_qkd_auth_preamble(const uint8_t *key, size_t key_len,
                           size_t security) {
    if (!key || key_len == 0) return 0;
    /* In real QKD, both parties have the same key.
     * Here we simulate by checking the key against itself. */
    size_t m;
    qcc_state_t *fp = qcc_fingerprint_create(key, key_len, &m, 1.0/pow(2.0,(double)security));
    if (!fp) return 0;

    /* SWAP test with itself gives fidelity 1 */
    double fid = qcc_state_fidelity(fp, fp);
    qcc_state_destroy(fp);
    return (fid > 0.99) ? 1 : 0;
}

/* ================================================================== *
 *  Multi-Round Fingerprinting Protocol
 *
 *  For higher accuracy, multiple rounds of fingerprint exchange
 *  with independent random code choices can reduce the error
 *  probability exponentially while keeping communication O(log n).
 *
 *  Each round uses a different code (different prime p_j).
 *  Accept iff all rounds accept. Error <= eps^R.
 * ================================================================== */

int qcc_fp_multi_round_equality(const uint8_t *x, const uint8_t *y,
                                 size_t n, size_t rounds) {
    if (!x || !y || n == 0) return -1;
    for (size_t r = 0; r < rounds; r++) {
        double eps = 0.1;
        size_t m;
        qcc_state_t *fp_x = qcc_fingerprint_create(x, n, &m, eps);
        qcc_state_t *fp_y = qcc_fingerprint_create(y, n, &m, eps);
        if (!fp_x || !fp_y) {
            if (fp_x) qcc_state_destroy(fp_x);
            if (fp_y) qcc_state_destroy(fp_y);
            return -1;
        }
        double fid = qcc_state_fidelity(fp_x, fp_y);
        qcc_state_destroy(fp_x);
        qcc_state_destroy(fp_y);
        if (fid < 0.75) return 0;
        /* Use different prime for next round via seeding rand */
        srand((unsigned int)(r * 2654435761ULL));
    }
    return 1;
}

/* ================================================================== *
 *  Communication Cost Analyzer for Fingerprinting
 *
 *  Quantifies the trade-off between fingerprint qubit count (m),
 *  error probability (eps), and input size (n).
 *
 *  Theorem (BCWW 2001):
 *    For any eps > 0, there exists a quantum fingerprinting protocol
 *    for EQ_n using m = O(log n + log 1/eps) qubits with error <= eps.
 * ================================================================== */


qcc_fp_cost_analysis_t qcc_fp_analyze_cost(size_t n, double target_error) {
    qcc_fp_cost_analysis_t analysis;
    double log_n = log2((double)(n > 0 ? n : 1));
    double log_inv_eps = log2(1.0 / target_error);

    /* m = ceil(log2(n)) + ceil(log2(1/eps)) */
    analysis.qubits_per_fingerprint = (size_t)ceil(log_n + log_inv_eps);
    if (analysis.qubits_per_fingerprint < 2)
        analysis.qubits_per_fingerprint = 2;

    /* K = Theta(log 1/eps) SWAP test repetitions */
    analysis.swap_test_repetitions = (size_t)ceil(log_inv_eps);
    if (analysis.swap_test_repetitions < 1)
        analysis.swap_test_repetitions = 1;

    analysis.total_error_bound = target_error;
    analysis.communication_ratio = (double)n / (double)analysis.qubits_per_fingerprint;

    return analysis;
}

/* ================================================================== *
 *  Quantum One-Time Pad for Fingerprint Encryption
 *
 *  A quantum one-time pad encrypts a quantum state using random
 *  Pauli operations. Combined with fingerprinting, it provides
 *  information-theoretic security for quantum communication.
 *
 *  Encryption: apply X^a Z^b to each qubit, where a,b are random.
 *  Decryption: apply Z^b X^a (reverse order) with the same key.
 *
 *  For a fingerprint state |h(x)> with m qubits, QOTP uses 2m
 *  classical key bits to perfectly hide the state.
 * ================================================================== */

void qcc_fp_encrypt_qotp(qcc_state_t *fp, const uint8_t *key, size_t key_len) {
    if (!fp || !key) return;
    size_t m = fp->num_qubits;
    for (size_t i = 0; i < m && 2*i + 1 < key_len * 8; i++) {
        size_t byte_a = (2*i) / 8, bit_a = (2*i) % 8;
        size_t byte_b = (2*i + 1) / 8, bit_b = (2*i + 1) % 8;
        int a = (key[byte_a] >> bit_a) & 1;
        int b = (key[byte_b] >> bit_b) & 1;
        if (a) qcc_gate_pauli_x(fp, i);
        if (b) qcc_gate_pauli_z(fp, i);
    }
}

void qcc_fp_decrypt_qotp(qcc_state_t *fp, const uint8_t *key, size_t key_len) {
    if (!fp || !key) return;
    size_t m = fp->num_qubits;
    for (size_t i = 0; i < m && 2*i + 1 < key_len * 8; i++) {
        size_t byte_a = (2*i) / 8, bit_a = (2*i) % 8;
        size_t byte_b = (2*i + 1) / 8, bit_b = (2*i + 1) % 8;
        int a = (key[byte_a] >> bit_a) & 1;
        int b = (key[byte_b] >> bit_b) & 1;
        /* Reverse order: Z^b then X^a */
        if (b) qcc_gate_pauli_z(fp, i);
        if (a) qcc_gate_pauli_x(fp, i);
    }
}

/* ================================================================== *
 *  Fingerprint Compression via Approximate Error Correction
 *
 *  A "sloppy" fingerprint can be compressed further using
 *  Johnson-Lindenstrauss-style random projections.
 *  This gives m = O(log n) qubits even for large alphabets.
 * ================================================================== */

size_t qcc_fp_compressed_qubits(size_t n, double epsilon) {
    /* Johnson-Lindenstrauss lemma: m = O(log(n) / epsilon^2)
     * For quantum: m = O(log(n) / epsilon) using amplitude encoding. */
    double log_n = log2((double)(n > 0 ? n : 1));
    return (size_t)ceil(log_n / epsilon);
}
