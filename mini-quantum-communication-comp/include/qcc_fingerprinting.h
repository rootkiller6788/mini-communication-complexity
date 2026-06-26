/**
 * @file qcc_fingerprinting.h
 * @brief Quantum Fingerprinting — Exponential Savings
 *
 * Reference: Buhrman, Cleve, Watrous, de Wolf (2001), PRL 87, 167902.
 *            Yao (2003), STOC.
 *
 * Knowledge: L5 (Algorithms), L7 (Applications), L8 (Advanced)
 *
 * Maps n-bit strings to O(log n)-qubit states for efficient comparison.
 * Core: |h(x)> with |<h(x)|h(y)>|^2 = 1 if x=y, <= 1/2+eps otherwise.
 * SWAP test distinguishes equal vs distinct with O(1) repetitions.
 */

#ifndef QCC_FINGERPRINTING_H
#define QCC_FINGERPRINTING_H

#include "qcc_core.h"
#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

qcc_state_t *qcc_fingerprint_create(const uint8_t *x, size_t n,
                                     size_t *m_qubits, double code_epsilon);
qcc_state_t *qcc_fingerprint_reed_solomon(const uint8_t *x, size_t n,
                                           uint64_t prime, size_t m);
qcc_state_t *qcc_fp_symbol_state(uint64_t symbol, size_t k);
int qcc_fingerprint_compare(const qcc_state_t *psi, const qcc_state_t *phi,
                             size_t K, double *fid_out, double *err_out);
int qcc_fp_set_equality(const uint64_t *set_a, size_t len_a,
                         const uint64_t *set_b, size_t len_b,
                         size_t universe, double *fid_out);
int qcc_fp_record_match(const uint8_t *record_a, const uint8_t *record_b,
                         size_t len, size_t security);
qcc_state_t *qcc_auth_tag_create(const uint8_t *msg, size_t len,
                                  size_t *tag_len);
int qcc_auth_tag_verify(const uint8_t *msg, size_t len,
                         const qcc_state_t *tag, size_t reps);
double qcc_de_finetti_error(size_t local_dim, size_t n_systems);

#ifdef __cplusplus
}
#endif

/* Additional fingerprint constructions and applications */
qcc_state_t *qcc_fingerprint_hadamard(const uint8_t *x, size_t n);
double qcc_fp_code_distance_estimate(double fidelity);
qcc_state_t *qcc_fp_tensor_product(const uint8_t **strings,
                                    const size_t *lengths,
                                    size_t k, double epsilon);
int qcc_qkd_auth_preamble(const uint8_t *key, size_t key_len,
                           size_t security);

int qcc_fp_multi_round_equality(const uint8_t *x, const uint8_t *y,
                                 size_t n, size_t rounds);

typedef struct {
    size_t qubits_per_fingerprint;
    size_t swap_test_repetitions;
    double total_error_bound;
    double communication_ratio;
} qcc_fp_cost_analysis_t;

qcc_fp_cost_analysis_t qcc_fp_analyze_cost(size_t n, double target_error);

void qcc_fp_encrypt_qotp(qcc_state_t *fp, const uint8_t *key, size_t key_len);
void qcc_fp_decrypt_qotp(qcc_state_t *fp, const uint8_t *key, size_t key_len);
size_t qcc_fp_compressed_qubits(size_t n, double epsilon);

#endif /* QCC_FINGERPRINTING_H */
