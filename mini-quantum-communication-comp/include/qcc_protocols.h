/**
 * @file qcc_protocols.h
 * @brief Quantum Communication Protocols for Canonical Problems
 *
 * Reference: Nielsen & Chuang (2010), Ch.8
 *            Razborov (2002), Buhrman et al. (2001)
 *
 * Knowledge: L5 (Algorithms), L6 (Canonical Problems), L7 (Applications)
 *
 * Quantum advantages:
 *   EQ_n:  D=n+1,     Q=O(log n)    [fingerprinting]
 *   DISJ_n: R=Theta(n), Q=Theta(sqrt(n)) [quadratic]
 *   IP_n:   D=n+1,     Q=Theta(n)    [no advantage]
 *   GT_n:   R=O(log n), Q=O(log n)   [no asymptotic advantage]
 *   HM_n:   R=Omega(sqrt(n)), Q=O(log n) [exponential separation]
 */

#ifndef QCC_PROTOCOLS_H
#define QCC_PROTOCOLS_H

#include "qcc_core.h"
#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

int qcc_proto_eq_quantum(const uint8_t *x, const uint8_t *y,
                          size_t n, size_t num_reps, double *error_out);
double qcc_swap_test(const qcc_state_t *psi, const qcc_state_t *phi,
                      size_t reps);
int qcc_proto_disj_quantum(const uint8_t *x, const uint8_t *y,
                            size_t n, size_t rounds,
                            qcc_protocol_resources_t *res);
size_t qcc_disj_grover_cost(size_t n, bool intersect, double *qubits_out);
int qcc_proto_ip_quantum(const uint8_t *x, const uint8_t *y, size_t n,
                          qcc_protocol_resources_t *res);
size_t qcc_ip_lower_bound(size_t n);
int qcc_proto_gt_quantum(const uint8_t *x, const uint8_t *y, size_t n,
                          qcc_protocol_resources_t *res);
size_t qcc_proto_hamming_quantum(const uint8_t *x, const uint8_t *y,
                                  size_t n, double epsilon,
                                  size_t *dist, qcc_protocol_resources_t *res);
int qcc_proto_matching_quantum(const uint8_t *adj, size_t n, size_t *qubits);
void qcc_proto_hidden_matching(const uint8_t *x, const size_t *pairs,
                                size_t n, size_t *out_i, size_t *out_j,
                                int *out_xor);

#ifdef __cplusplus
}
#endif

/* Additional protocol functions */
int qcc_proto_vsp_quantum(const double *v, size_t n,
                           const double *S0_basis, const double *S1_basis,
                           size_t dim);
void qcc_coherent_round_simulate(qcc_state_t *alice, qcc_state_t *bob,
                                  size_t qubits_to_send,
                                  qcc_protocol_resources_t *res);
void qcc_protocol_summary(const char *name, const qcc_protocol_resources_t *res);

#endif /* QCC_PROTOCOLS_H */
