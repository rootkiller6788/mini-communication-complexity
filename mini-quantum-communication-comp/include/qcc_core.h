/**
 * @file qcc_core.h
 * @brief Quantum Communication Complexity — Core Definitions and Primitives
 *
 * Reference: Nielsen & Chuang (2010), "Quantum Computation and Quantum Information"
 *            Kushilevitz & Nisan (1997), "Communication Complexity"
 *            Buhrman, Cleve, Watrous, de Wolf (2001), "Quantum Fingerprinting"
 *            Holevo, A.S. (1973), "Bounds for the quantity of information"
 *
 * Knowledge Coverage: L1 (Definitions), L2 (Core Concepts), L3 (Math Structures)
 *
 * A quantum communication protocol extends Yao's two-party model by allowing
 * Alice and Bob to exchange qubits instead of classical bits.
 * Key resources: qubit communication, entanglement (ebits), classical bits.
 *
 * Superdense Coding (Bennett-Wiesner 1992):
 *   1 qubit + 1 EPR pair = 2 classical bits.
 * Holevo's Theorem (1973): n qubits carry at most n classical bits.
 * Quantum Fingerprinting (BCWW 2001): EQ_n with O(log n) qubits.
 */

#ifndef QCC_CORE_H
#define QCC_CORE_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================== *
 *  L1: Qubit — fundamental unit of quantum information
 *  |psi> = alpha|0> + beta|1>,  |alpha|^2 + |beta|^2 = 1
 * ================================================================== */

typedef struct {
    double alpha_real;
    double alpha_imag;
    double beta_real;
    double beta_imag;
} qcc_qubit_t;

qcc_qubit_t qcc_qubit_zero(void);
qcc_qubit_t qcc_qubit_one(void);
qcc_qubit_t qcc_qubit_plus(void);
qcc_qubit_t qcc_qubit_minus(void);
qcc_qubit_t qcc_qubit_from_bloch(double theta, double phi);
double qcc_qubit_prob_zero(const qcc_qubit_t *q);
double qcc_qubit_prob_one(const qcc_qubit_t *q);
double qcc_qubit_normalize(qcc_qubit_t *q);
int qcc_qubit_measure(qcc_qubit_t *q);
double qcc_qubit_fidelity(const qcc_qubit_t *a, const qcc_qubit_t *b);
double qcc_qubit_trace_distance(const qcc_qubit_t *a, const qcc_qubit_t *b);
void qcc_qubit_print(const qcc_qubit_t *q);

/* ================================================================== *
 *  L1/L3: Multi-qubit Quantum State (Pure State Vector)
 *  |psi> = sum_i c_i |i>,  dimension = 2^n
 * ================================================================== */

typedef struct {
    size_t   num_qubits;
    size_t   dim;
    double  *amps_real;
    double  *amps_imag;
} qcc_state_t;

qcc_state_t *qcc_state_create(size_t num_qubits);
void qcc_state_destroy(qcc_state_t *state);
qcc_state_t *qcc_state_copy(const qcc_state_t *state);
void qcc_state_get_amp(const qcc_state_t *state, size_t i,
                       double *real_out, double *imag_out);
void qcc_state_set_amp(qcc_state_t *state, size_t i,
                       double real_val, double imag_val);
double qcc_state_normalize(qcc_state_t *state);
qcc_state_t *qcc_state_tensor(const qcc_state_t *a, const qcc_state_t *b);
qcc_state_t *qcc_state_partial_trace(const qcc_state_t *state,
                                      uint64_t trace_mask);
size_t qcc_state_measure(qcc_state_t *state);
void qcc_state_inner_product(const qcc_state_t *a, const qcc_state_t *b,
                              double *real_out, double *imag_out);
double qcc_state_fidelity(const qcc_state_t *a, const qcc_state_t *b);

/* ================================================================== *
 *  L3: Density Matrix — Mixed State Representation
 *  2^n x 2^n complex Hermitian, trace=1, positive semi-definite
 * ================================================================== */

typedef struct {
    size_t   num_qubits;
    size_t   dim;
    double  *entries_real;
    double  *entries_imag;
} qcc_density_matrix_t;

qcc_density_matrix_t *qcc_density_create(size_t num_qubits);
void qcc_density_destroy(qcc_density_matrix_t *rho);
qcc_density_matrix_t *qcc_density_from_pure(const qcc_state_t *state);
double qcc_density_trace(const qcc_density_matrix_t *rho);
double qcc_density_entropy(const qcc_density_matrix_t *rho);
double qcc_density_holevo_chi(qcc_density_matrix_t **states,
                               const double *probs, size_t n);
double qcc_density_fidelity(const qcc_density_matrix_t *a,
                             const qcc_density_matrix_t *b);
double qcc_density_trace_distance(const qcc_density_matrix_t *a,
                                   const qcc_density_matrix_t *b);

/* ================================================================== *
 *  L1/L3: Single-Qubit Quantum Gates
 * ================================================================== */

void qcc_gate_hadamard(qcc_state_t *state, size_t k);
void qcc_gate_pauli_x(qcc_state_t *state, size_t k);
void qcc_gate_pauli_z(qcc_state_t *state, size_t k);
void qcc_gate_pauli_y(qcc_state_t *state, size_t k);
void qcc_gate_phase(qcc_state_t *state, size_t k);
void qcc_gate_t(qcc_state_t *state, size_t k);
void qcc_gate_rx(qcc_state_t *state, size_t k, double theta);
void qcc_gate_ry(qcc_state_t *state, size_t k, double theta);
void qcc_gate_rz(qcc_state_t *state, size_t k, double theta);

/* Two-Qubit Gates */
void qcc_gate_cnot(qcc_state_t *state, size_t control, size_t target);
void qcc_gate_cz(qcc_state_t *state, size_t control, size_t target);
void qcc_gate_swap(qcc_state_t *state, size_t a, size_t b);
void qcc_gate_controlled_u(qcc_state_t *state, size_t control, size_t target,
                            const double U_real[4], const double U_imag[4]);

/* ================================================================== *
 *  L1: Bell States (EPR Pairs)
 * ================================================================== */

typedef enum {
    QCC_BELL_PHI_PLUS  = 0,
    QCC_BELL_PHI_MINUS = 1,
    QCC_BELL_PSI_PLUS  = 2,
    QCC_BELL_PSI_MINUS = 3,
} qcc_bell_state_t;

qcc_state_t *qcc_bell_create(qcc_bell_state_t which);
qcc_state_t *qcc_epr_pair(void);
qcc_bell_state_t qcc_bell_measure(qcc_state_t *state);

/* ================================================================== *
 *  L2: Superdense Coding (Bennett-Wiesner 1992)
 *  1 qubit + 1 ebit = 2 cbits
 * ================================================================== */

void qcc_superdense_encode(qcc_state_t *epr_state, int b1, int b0);
void qcc_superdense_decode(qcc_state_t *epr_state, int *b1_out, int *b0_out);
bool qcc_superdense_simulate(int b1, int b0);

/* ================================================================== *
 *  L2: Quantum Teleportation (Bennett et al. 1993)
 *  1 ebit + 2 cbits = 1 qubit
 * ================================================================== */

qcc_qubit_t qcc_teleport(const qcc_qubit_t *psi, qcc_state_t *epr_state,
                          int bits[2]);

/* ================================================================== *
 *  L2: Quantum Communication Model — Resource Tracking
 * ================================================================== */

typedef struct {
    size_t qubits_sent;
    size_t cbits_sent;
    size_t epr_pairs_consumed;
    size_t local_gates;
    double error_prob;
} qcc_protocol_resources_t;

void qcc_resources_init(qcc_protocol_resources_t *res);

typedef enum {
    QCC_MODEL_PURE_QUBIT = 0,
    QCC_MODEL_ENTANGLEMENT_ASSISTED,
    QCC_MODEL_HYBRID,
} qcc_model_t;

double qcc_holevo_bound(size_t num_qubits);
size_t qcc_nayak_lower_bound(size_t log_rank);
size_t qcc_kremer_lower_bound(size_t log_rank);

#ifdef __cplusplus
}
#endif

#endif /* QCC_CORE_H */
