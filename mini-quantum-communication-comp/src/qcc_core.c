/**
 * @file qcc_core.c
 * @brief Quantum Communication Complexity - Core Implementation
 *
 * Reference: Nielsen & Chuang (2010), Holevo (1973),
 *            Bennett & Wiesner (1992), Bennett et al. (1993)
 * Knowledge Coverage: L1 (Definitions), L2 (Core Concepts), L3 (Math Structures)
 */
#include "qcc_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================== *
 *  L1: Qubit Implementation
 * ================================================================== */

qcc_qubit_t qcc_qubit_zero(void) {
    qcc_qubit_t q = {1.0, 0.0, 0.0, 0.0};
    return q;
}

qcc_qubit_t qcc_qubit_one(void) {
    qcc_qubit_t q = {0.0, 0.0, 1.0, 0.0};
    return q;
}

qcc_qubit_t qcc_qubit_plus(void) {
    double inv_sqrt2 = 1.0 / sqrt(2.0);
    qcc_qubit_t q = {inv_sqrt2, 0.0, inv_sqrt2, 0.0};
    return q;
}

qcc_qubit_t qcc_qubit_minus(void) {
    double inv_sqrt2 = 1.0 / sqrt(2.0);
    qcc_qubit_t q = {inv_sqrt2, 0.0, -inv_sqrt2, 0.0};
    return q;
}

qcc_qubit_t qcc_qubit_from_bloch(double theta, double phi) {
    qcc_qubit_t q;
    double cos_t2 = cos(theta / 2.0);
    double sin_t2 = sin(theta / 2.0);
    q.alpha_real = cos_t2;
    q.alpha_imag = 0.0;
    q.beta_real  = sin_t2 * cos(phi);
    q.beta_imag  = sin_t2 * sin(phi);
    return q;
}

double qcc_qubit_prob_zero(const qcc_qubit_t *q) {
    if (!q) return 0.0;
    return q->alpha_real * q->alpha_real + q->alpha_imag * q->alpha_imag;
}

double qcc_qubit_prob_one(const qcc_qubit_t *q) {
    if (!q) return 0.0;
    return q->beta_real * q->beta_real + q->beta_imag * q->beta_imag;
}

double qcc_qubit_normalize(qcc_qubit_t *q) {
    if (!q) return 0.0;
    double norm_sq = qcc_qubit_prob_zero(q) + qcc_qubit_prob_one(q);
    if (norm_sq < 1e-15) return 0.0;
    double inv_norm = 1.0 / sqrt(norm_sq);
    q->alpha_real *= inv_norm; q->alpha_imag *= inv_norm;
    q->beta_real  *= inv_norm; q->beta_imag  *= inv_norm;
    return sqrt(norm_sq);
}

int qcc_qubit_measure(qcc_qubit_t *q) {
    if (!q) return 0;
    double p0 = qcc_qubit_prob_zero(q);
    double r = (double)rand() / (double)RAND_MAX;
    if (r < p0) {
        q->alpha_real = 1.0; q->alpha_imag = 0.0;
        q->beta_real  = 0.0; q->beta_imag  = 0.0;
        return 0;
    } else {
        q->alpha_real = 0.0; q->alpha_imag = 0.0;
        q->beta_real  = 1.0; q->beta_imag  = 0.0;
        return 1;
    }
}

double qcc_qubit_fidelity(const qcc_qubit_t *a, const qcc_qubit_t *b) {
    if (!a || !b) return 0.0;
    double re = a->alpha_real * b->alpha_real + a->alpha_imag * b->alpha_imag
              + a->beta_real  * b->beta_real  + a->beta_imag  * b->beta_imag;
    double im = a->alpha_real * b->alpha_imag - a->alpha_imag * b->alpha_real
              + a->beta_real  * b->beta_imag  - a->beta_imag  * b->beta_real;
    return re * re + im * im;
}

double qcc_qubit_trace_distance(const qcc_qubit_t *a, const qcc_qubit_t *b) {
    if (!a || !b) return 1.0;
    double F = qcc_qubit_fidelity(a, b);
    double d_sq = 1.0 - F;
    if (d_sq < 0.0) d_sq = 0.0;
    return sqrt(d_sq);
}

void qcc_qubit_print(const qcc_qubit_t *q) {
    if (!q) { printf("null qubit\n"); return; }
    printf("|psi> = (%.4f%+.4fi)|0> + (%.4f%+.4fi)|1>\n",
           q->alpha_real, q->alpha_imag, q->beta_real, q->beta_imag);
}

/* ================================================================== *
 *  L1/L3: Multi-qubit State Implementation
 * ================================================================== */

qcc_state_t *qcc_state_create(size_t num_qubits) {
    if (num_qubits > 20) return NULL;
    qcc_state_t *state = (qcc_state_t *)calloc(1, sizeof(qcc_state_t));
    if (!state) return NULL;
    state->num_qubits = num_qubits;
    state->dim = (size_t)1 << num_qubits;
    state->amps_real = (double *)calloc(state->dim, sizeof(double));
    state->amps_imag = (double *)calloc(state->dim, sizeof(double));
    if (!state->amps_real || !state->amps_imag) {
        free(state->amps_real); free(state->amps_imag);
        free(state); return NULL;
    }
    state->amps_real[0] = 1.0;
    return state;
}

void qcc_state_destroy(qcc_state_t *state) {
    if (!state) return;
    free(state->amps_real); free(state->amps_imag);
    free(state);
}

qcc_state_t *qcc_state_copy(const qcc_state_t *state) {
    if (!state) return NULL;
    qcc_state_t *copy = qcc_state_create(state->num_qubits);
    if (!copy) return NULL;
    memcpy(copy->amps_real, state->amps_real, state->dim * sizeof(double));
    memcpy(copy->amps_imag, state->amps_imag, state->dim * sizeof(double));
    return copy;
}

void qcc_state_get_amp(const qcc_state_t *state, size_t i,
                       double *real_out, double *imag_out) {
    if (!state || i >= state->dim) {
        if (real_out) *real_out = 0.0;
        if (imag_out) *imag_out = 0.0;
        return;
    }
    if (real_out) *real_out = state->amps_real[i];
    if (imag_out) *imag_out = state->amps_imag[i];
}

void qcc_state_set_amp(qcc_state_t *state, size_t i,
                       double real_val, double imag_val) {
    if (!state || i >= state->dim) return;
    state->amps_real[i] = real_val; state->amps_imag[i] = imag_val;
}

double qcc_state_normalize(qcc_state_t *state) {
    if (!state) return 0.0;
    double norm_sq = 0.0;
    for (size_t i = 0; i < state->dim; i++)
        norm_sq += state->amps_real[i] * state->amps_real[i]
                 + state->amps_imag[i] * state->amps_imag[i];
    if (norm_sq < 1e-15) return 0.0;
    double inv_norm = 1.0 / sqrt(norm_sq);
    for (size_t i = 0; i < state->dim; i++) {
        state->amps_real[i] *= inv_norm; state->amps_imag[i] *= inv_norm;
    }
    return sqrt(norm_sq);
}

qcc_state_t *qcc_state_tensor(const qcc_state_t *a, const qcc_state_t *b) {
    if (!a || !b) return NULL;
    size_t total_qubits = a->num_qubits + b->num_qubits;
    qcc_state_t *result = qcc_state_create(total_qubits);
    if (!result) return NULL;
    for (size_t i = 0; i < a->dim; i++) {
        double ar = a->amps_real[i], ai = a->amps_imag[i];
        if (fabs(ar) < 1e-15 && fabs(ai) < 1e-15) continue;
        for (size_t j = 0; j < b->dim; j++) {
            double br = b->amps_real[j], bi = b->amps_imag[j];
            if (fabs(br) < 1e-15 && fabs(bi) < 1e-15) continue;
            size_t idx = i * b->dim + j;
            result->amps_real[idx] = ar * br - ai * bi;
            result->amps_imag[idx] = ar * bi + ai * br;
        }
    }
    return result;
}

qcc_state_t *qcc_state_partial_trace(const qcc_state_t *state,
                                      uint64_t trace_mask) {
    if (!state || state->num_qubits > 12) return NULL;
    size_t keep_count = 0, keep_map[64], trace_map[64];
    (void)trace_map;
    size_t tk = 0, kp = 0;
    for (size_t q = 0; q < state->num_qubits; q++) {
        if (trace_mask & ((uint64_t)1 << q)) trace_map[tk++] = q;
        else keep_map[kp++] = q;
    }
    keep_count = kp; size_t trace_count = tk;
    size_t keep_dim = (size_t)1 << keep_count;
    size_t trace_dim = (size_t)1 << trace_count;
    qcc_state_t *result = qcc_state_create(keep_count);
    if (!result) return NULL;
    for (size_t i = 0; i < keep_dim; i++) {
        double prob = 0.0;
        for (size_t k = 0; k < trace_dim; k++) {
            size_t idx = 0, tmp_i = i, tmp_k = k;
            for (size_t q = 0; q < state->num_qubits; q++) {
                int is_keep = 0;
                for (size_t kq2 = 0; kq2 < keep_count; kq2++)
                    if (keep_map[kq2] == q) { is_keep = 1; break; }
                if (is_keep) { if (tmp_i & 1) idx |= ((size_t)1 << q); tmp_i >>= 1; }
                else { if (tmp_k & 1) idx |= ((size_t)1 << q); tmp_k >>= 1; }
            }
            prob += state->amps_real[idx] * state->amps_real[idx]
                  + state->amps_imag[idx] * state->amps_imag[idx];
        }
        if (prob < 0.0) prob = 0.0;
        result->amps_real[i] = sqrt(prob);
    }
    qcc_state_normalize(result);
    return result;
}

size_t qcc_state_measure(qcc_state_t *state) {
    if (!state) return 0;
    double r = (double)rand() / (double)RAND_MAX;
    double cumulative = 0.0;
    for (size_t i = 0; i < state->dim; i++) {
        cumulative += state->amps_real[i]*state->amps_real[i]
                    + state->amps_imag[i]*state->amps_imag[i];
        if (r < cumulative) {
            memset(state->amps_real, 0, state->dim * sizeof(double));
            memset(state->amps_imag, 0, state->dim * sizeof(double));
            state->amps_real[i] = 1.0;
            return i;
        }
    }
    memset(state->amps_real, 0, state->dim * sizeof(double));
    memset(state->amps_imag, 0, state->dim * sizeof(double));
    state->amps_real[state->dim - 1] = 1.0;
    return state->dim - 1;
}

void qcc_state_inner_product(const qcc_state_t *a, const qcc_state_t *b,
                              double *real_out, double *imag_out) {
    if (!a || !b || a->dim != b->dim) {
        if (real_out) *real_out = 0.0;
        if (imag_out) *imag_out = 0.0;
        return;
    }
    double re = 0.0, im = 0.0;
    for (size_t i = 0; i < a->dim; i++) {
        re += a->amps_real[i]*b->amps_real[i] + a->amps_imag[i]*b->amps_imag[i];
        im += a->amps_real[i]*b->amps_imag[i] - a->amps_imag[i]*b->amps_real[i];
    }
    if (real_out) *real_out = re;
    if (imag_out) *imag_out = im;
}

double qcc_state_fidelity(const qcc_state_t *a, const qcc_state_t *b) {
    double re, im;
    qcc_state_inner_product(a, b, &re, &im);
    return re * re + im * im;
}

/* ================================================================== *
 *  L3: Density Matrix Implementation
 * ================================================================== */

qcc_density_matrix_t *qcc_density_create(size_t num_qubits) {
    if (num_qubits > 10) return NULL;
    qcc_density_matrix_t *rho = (qcc_density_matrix_t *)calloc(1, sizeof(*rho));
    if (!rho) return NULL;
    rho->num_qubits = num_qubits;
    rho->dim = (size_t)1 << num_qubits;
    size_t total = rho->dim * rho->dim;
    rho->entries_real = (double *)calloc(total, sizeof(double));
    rho->entries_imag = (double *)calloc(total, sizeof(double));
    if (!rho->entries_real || !rho->entries_imag) {
        free(rho->entries_real); free(rho->entries_imag);
        free(rho); return NULL;
    }
    rho->entries_real[0] = 1.0;
    return rho;
}

void qcc_density_destroy(qcc_density_matrix_t *rho) {
    if (!rho) return;
    free(rho->entries_real); free(rho->entries_imag);
    free(rho);
}

qcc_density_matrix_t *qcc_density_from_pure(const qcc_state_t *state) {
    if (!state) return NULL;
    qcc_density_matrix_t *rho = qcc_density_create(state->num_qubits);
    if (!rho) return NULL;
    for (size_t i = 0; i < state->dim; i++) {
        double ar = state->amps_real[i], ai = state->amps_imag[i];
        for (size_t j = 0; j < state->dim; j++) {
            double br = state->amps_real[j], bi = -state->amps_imag[j];
            size_t idx = i * state->dim + j;
            rho->entries_real[idx] = ar * br - ai * bi;
            rho->entries_imag[idx] = ar * bi + ai * br;
        }
    }
    return rho;
}

double qcc_density_trace(const qcc_density_matrix_t *rho) {
    if (!rho) return 0.0;
    double trace = 0.0;
    for (size_t i = 0; i < rho->dim; i++)
        trace += rho->entries_real[i * rho->dim + i];
    return trace;
}

/* Jacobi eigenvalue algorithm for real symmetric matrices */
static size_t jacobi_eigenvalues(const double *mat, size_t dim,
                                  double *ev, size_t max_iter) {
    double *A = (double *)malloc(dim * dim * sizeof(double));
    if (!A) return 0;
    memcpy(A, mat, dim * dim * sizeof(double));
    for (size_t iter = 0; iter < max_iter; iter++) {
        size_t p = 0, q = 1; double max_off = 0.0;
        for (size_t i = 0; i < dim; i++)
            for (size_t j = i + 1; j < dim; j++) {
                double val = fabs(A[i * dim + j]);
                if (val > max_off) { max_off = val; p = i; q = j; }
            }
        if (max_off < 1e-12) break;
        double app = A[p*dim+p], aqq = A[q*dim+q], apq = A[p*dim+q];
        double theta = (fabs(app-aqq)<1e-15)
            ? ((apq>0) ? M_PI/4.0 : -M_PI/4.0)
            : 0.5 * atan2(2.0*apq, app-aqq);
        double c = cos(theta), s = sin(theta);
        for (size_t i = 0; i < dim; i++) {
            if (i != p && i != q) {
                double aip = A[i*dim+p], aiq = A[i*dim+q];
                A[i*dim+p] = c*aip - s*aiq; A[p*dim+i] = A[i*dim+p];
                A[i*dim+q] = s*aip + c*aiq; A[q*dim+i] = A[i*dim+q];
            }
        }
        A[p*dim+p] = c*c*app + s*s*aqq - 2.0*s*c*apq;
        A[q*dim+q] = s*s*app + c*c*aqq + 2.0*s*c*apq;
        A[p*dim+q] = A[q*dim+p] = 0.0;
    }
    for (size_t i = 0; i < dim; i++) {
        ev[i] = A[i*dim+i]; if (ev[i] < 0.0) ev[i] = 0.0;
    }
    for (size_t i = 0; i < dim; i++)
        for (size_t j = i+1; j < dim; j++)
            if (ev[j] > ev[i]) { double t=ev[i]; ev[i]=ev[j]; ev[j]=t; }
    free(A); return dim;
}

double qcc_density_entropy(const qcc_density_matrix_t *rho) {
    if (!rho) return 0.0;
    size_t dim = rho->dim;
    double *ev = malloc(dim*sizeof(double));
    double *rm = malloc(dim*dim*sizeof(double));
    if (!ev||!rm) { free(ev); free(rm); return -1.0; }
    for (size_t i=0; i<dim*dim; i++) rm[i]=rho->entries_real[i];
    size_t n = jacobi_eigenvalues(rm, dim, ev, 100);
    double S=0.0;
    for (size_t i=0; i<n; i++)
        if (ev[i]>1e-15) S -= ev[i]*log2(ev[i]);
    free(ev); free(rm); return S;
}

double qcc_density_holevo_chi(qcc_density_matrix_t **states,
                               const double *probs, size_t n) {
    if (!states || !probs || n==0) return 0.0;
    qcc_density_matrix_t *avg = qcc_density_create(states[0]->num_qubits);
    if (!avg) return -1.0;
    memset(avg->entries_real, 0, avg->dim*avg->dim*sizeof(double));
    memset(avg->entries_imag, 0, avg->dim*avg->dim*sizeof(double));
    size_t total = states[0]->dim * states[0]->dim;
    for (size_t k=0; k<n; k++)
        for (size_t i=0; i<total; i++) {
            avg->entries_real[i] += probs[k]*states[k]->entries_real[i];
            avg->entries_imag[i] += probs[k]*states[k]->entries_imag[i];
        }
    double S_avg = qcc_density_entropy(avg);
    double sum_S = 0.0;
    for (size_t k=0; k<n; k++) sum_S += probs[k]*qcc_density_entropy(states[k]);
    qcc_density_destroy(avg);
    return S_avg - sum_S;
}

double qcc_density_fidelity(const qcc_density_matrix_t *a,
                             const qcc_density_matrix_t *b) {
    if (!a||!b||a->dim!=b->dim) return 0.0;
    size_t dim=a->dim;
    double tr_a2=0.0, tr_b2=0.0;
    for (size_t i=0; i<dim; i++)
        for (size_t j=0; j<dim; j++) {
            tr_a2 += a->entries_real[i*dim+j]*a->entries_real[j*dim+i]
                   - a->entries_imag[i*dim+j]*a->entries_imag[j*dim+i];
            tr_b2 += b->entries_real[i*dim+j]*b->entries_real[j*dim+i]
                   - b->entries_imag[i*dim+j]*b->entries_imag[j*dim+i];
        }
    if (fabs(tr_a2-1.0)<0.01 && fabs(tr_b2-1.0)<0.01) {
        double re=0.0;
        for (size_t i=0; i<dim; i++)
            for (size_t j=0; j<dim; j++)
                re += a->entries_real[i*dim+j]*b->entries_real[j*dim+i]
                    - a->entries_imag[i*dim+j]*b->entries_imag[j*dim+i];
        if (re<0.0) re=0.0;
        if (re>1.0) re=1.0;
        return re;
    }
    double *ea=malloc(dim*sizeof(double)),*eb=malloc(dim*sizeof(double));
    double *ra=malloc(dim*dim*sizeof(double)),*rb=malloc(dim*dim*sizeof(double));
    if(!ea||!eb||!ra||!rb){free(ea);free(eb);free(ra);free(rb);return 0.0;}
    for(size_t i=0;i<dim*dim;i++){ra[i]=a->entries_real[i];rb[i]=b->entries_real[i];}
    jacobi_eigenvalues(ra,dim,ea,100); jacobi_eigenvalues(rb,dim,eb,100);
    double fid=0.0;
    for(size_t i=0;i<dim;i++) fid+=sqrt(ea[i]*eb[i]);
    fid*=fid; free(ea);free(eb);free(ra);free(rb);
    if (fid<0.0) fid=0.0;
    if (fid>1.0) fid=1.0;
    return fid;
}

double qcc_density_trace_distance(const qcc_density_matrix_t *a,
                                   const qcc_density_matrix_t *b) {
    if (!a||!b) return 1.0;
    double F=qcc_density_fidelity(a,b);
    return 0.5*((1.0-sqrt(F))+sqrt(1.0-F));
}

/* ================================================================== *
 *  Single-Qubit Gates: apply 2x2 unitary U to qubit k
 *  U = [u00,u01,u10,u11] stored as {real,imag} pairs: U[0..7]
 * ================================================================== */

static void apply_1q_gate(qcc_state_t *state, size_t k, const double U[8]) {
    if (!state || k >= state->num_qubits) return;
    size_t mask = (size_t)1 << k;
    for (size_t i = 0; i < state->dim; i++) {
        if (i & mask) continue;
        size_t i1 = i | mask;
        double c0r=state->amps_real[i], c0i=state->amps_imag[i];
        double c1r=state->amps_real[i1], c1i=state->amps_imag[i1];
        state->amps_real[i]  = U[0]*c0r - U[1]*c0i + U[2]*c1r - U[3]*c1i;
        state->amps_imag[i]  = U[0]*c0i + U[1]*c0r + U[2]*c1i + U[3]*c1r;
        state->amps_real[i1] = U[4]*c0r - U[5]*c0i + U[6]*c1r - U[7]*c1i;
        state->amps_imag[i1] = U[4]*c0i + U[5]*c0r + U[6]*c1i + U[7]*c1r;
    }
}

void qcc_gate_hadamard(qcc_state_t *state, size_t k) {
    double is2 = 1.0/sqrt(2.0);
    double U[8] = {is2,0.0, is2,0.0, is2,0.0, -is2,0.0};
    apply_1q_gate(state, k, U);
}

void qcc_gate_pauli_x(qcc_state_t *state, size_t k) {
    double U[8] = {0.0,0.0, 1.0,0.0, 1.0,0.0, 0.0,0.0};
    apply_1q_gate(state, k, U);
}

void qcc_gate_pauli_z(qcc_state_t *state, size_t k) {
    double U[8] = {1.0,0.0, 0.0,0.0, 0.0,0.0, -1.0,0.0};
    apply_1q_gate(state, k, U);
}

void qcc_gate_pauli_y(qcc_state_t *state, size_t k) {
    double U[8] = {0.0,0.0, 0.0,-1.0, 0.0,1.0, 0.0,0.0};
    apply_1q_gate(state, k, U);
}

void qcc_gate_phase(qcc_state_t *state, size_t k) {
    double U[8] = {1.0,0.0, 0.0,0.0, 0.0,0.0, 0.0,1.0};
    apply_1q_gate(state, k, U);
}

void qcc_gate_t(qcc_state_t *state, size_t k) {
    double c=cos(M_PI/4.0), s=sin(M_PI/4.0);
    double U[8] = {1.0,0.0, 0.0,0.0, 0.0,0.0, c,s};
    apply_1q_gate(state, k, U);
}

void qcc_gate_rx(qcc_state_t *state, size_t k, double theta) {
    double c=cos(theta/2.0), s=sin(theta/2.0);
    double U[8] = {c,0.0, 0.0,-s, 0.0,-s, c,0.0};
    apply_1q_gate(state, k, U);
}

void qcc_gate_ry(qcc_state_t *state, size_t k, double theta) {
    double c=cos(theta/2.0), s=sin(theta/2.0);
    double U[8] = {c,0.0, -s,0.0, s,0.0, c,0.0};
    apply_1q_gate(state, k, U);
}

void qcc_gate_rz(qcc_state_t *state, size_t k, double theta) {
    double c=cos(theta/2.0), s=sin(theta/2.0);
    double U[8] = {c,-s, 0.0,0.0, 0.0,0.0, c,s};
    apply_1q_gate(state, k, U);
}

/* ================================================================== *
 *  Two-Qubit Gates: CNOT, CZ, SWAP, Controlled-U
 * ================================================================== */

void qcc_gate_cnot(qcc_state_t *state, size_t control, size_t target) {
    if (!state || control >= state->num_qubits || target >= state->num_qubits) return;
    if (control == target) return;
    size_t cmask = (size_t)1 << control, tmask = (size_t)1 << target;
    for (size_t i = 0; i < state->dim; i++) {
        if (!(i & cmask) || (i & tmask)) continue;
        size_t j = i ^ tmask;
        double tr=state->amps_real[i], ti=state->amps_imag[i];
        state->amps_real[i]=state->amps_real[j]; state->amps_imag[i]=state->amps_imag[j];
        state->amps_real[j]=tr; state->amps_imag[j]=ti;
    }
}

void qcc_gate_cz(qcc_state_t *state, size_t control, size_t target) {
    if (!state || control >= state->num_qubits || target >= state->num_qubits) return;
    if (control == target) return;
    size_t cmask = (size_t)1 << control, tmask = (size_t)1 << target;
    for (size_t i = 0; i < state->dim; i++)
        if ((i & cmask) && (i & tmask)) {
            state->amps_real[i] = -state->amps_real[i];
            state->amps_imag[i] = -state->amps_imag[i];
        }
}

void qcc_gate_swap(qcc_state_t *state, size_t a, size_t b) {
    if (!state || a >= state->num_qubits || b >= state->num_qubits) return;
    if (a == b) return;
    size_t amask = (size_t)1 << a, bmask = (size_t)1 << b;
    for (size_t i = 0; i < state->dim; i++) {
        size_t ba=(i>>a)&1, bb=(i>>b)&1;
        if (ba == bb) continue;
        size_t j = (i & ~amask & ~bmask) | (ba ? bmask : 0) | (bb ? amask : 0);
        if (j <= i) continue;
        double tr=state->amps_real[i], ti=state->amps_imag[i];
        state->amps_real[i]=state->amps_real[j]; state->amps_imag[i]=state->amps_imag[j];
        state->amps_real[j]=tr; state->amps_imag[j]=ti;
    }
}

void qcc_gate_controlled_u(qcc_state_t *state, size_t control, size_t target,
                            const double Ur[4], const double Ui[4]) {
    if (!state || control >= state->num_qubits || target >= state->num_qubits) return;
    if (control == target) return;
    size_t cmask = (size_t)1 << control, tmask = (size_t)1 << target;
    for (size_t i = 0; i < state->dim; i++) {
        if (!(i & cmask) || (i & tmask)) continue;
        size_t i0 = i & ~tmask, i1 = i0 | tmask;
        double c0r=state->amps_real[i0], c0i=state->amps_imag[i0];
        double c1r=state->amps_real[i1], c1i=state->amps_imag[i1];
        state->amps_real[i0] = Ur[0]*c0r - Ui[0]*c0i + Ur[1]*c1r - Ui[1]*c1i;
        state->amps_imag[i0] = Ur[0]*c0i + Ui[0]*c0r + Ur[1]*c1i + Ui[1]*c1r;
        state->amps_real[i1] = Ur[2]*c0r - Ui[2]*c0i + Ur[3]*c1r - Ui[3]*c1i;
        state->amps_imag[i1] = Ur[2]*c0i + Ui[2]*c0r + Ur[3]*c1i + Ui[3]*c1r;
    }
}

/* ================================================================== *
 *  L1: Bell States (EPR Pairs)
 * ================================================================== */

qcc_state_t *qcc_bell_create(qcc_bell_state_t which) {
    qcc_state_t *s = qcc_state_create(2);
    if (!s) return NULL;
    double is2 = 1.0/sqrt(2.0);
    memset(s->amps_real, 0, 4*sizeof(double));
    memset(s->amps_imag, 0, 4*sizeof(double));
    switch (which) {
    case QCC_BELL_PHI_PLUS:  s->amps_real[0]=is2; s->amps_real[3]=is2; break;
    case QCC_BELL_PHI_MINUS: s->amps_real[0]=is2; s->amps_real[3]=-is2; break;
    case QCC_BELL_PSI_PLUS:  s->amps_real[1]=is2; s->amps_real[2]=is2; break;
    case QCC_BELL_PSI_MINUS: s->amps_real[1]=is2; s->amps_real[2]=-is2; break;
    }
    return s;
}

qcc_state_t *qcc_epr_pair(void) { return qcc_bell_create(QCC_BELL_PHI_PLUS); }

qcc_bell_state_t qcc_bell_measure(qcc_state_t *state) {
    if (!state || state->num_qubits < 2) return QCC_BELL_PHI_PLUS;
    qcc_gate_cnot(state, 0, 1);
    qcc_gate_hadamard(state, 0);
    size_t outcome = qcc_state_measure(state);
    switch (outcome) {
    case 0: return QCC_BELL_PHI_PLUS;
    case 1: return QCC_BELL_PSI_PLUS;
    case 2: return QCC_BELL_PHI_MINUS;
    case 3: return QCC_BELL_PSI_MINUS;
    default: return QCC_BELL_PHI_PLUS;
    }
}

/* ================================================================== *
 *  L2: Superdense Coding (Bennett-Wiesner 1992)
 *  1 qubit + 1 ebit = 2 cbits
 * ================================================================== */

void qcc_superdense_encode(qcc_state_t *epr_state, int b1, int b0) {
    if (!epr_state || epr_state->num_qubits < 2) return;
    /* Standard convention: b0=X, b1=Z */
    if (b0) qcc_gate_pauli_z(epr_state, 0);
    if (b1) qcc_gate_pauli_x(epr_state, 0);
}

void qcc_superdense_decode(qcc_state_t *epr_state, int *b1_out, int *b0_out) {
    if (!epr_state || epr_state->num_qubits < 2) {
        if (b1_out) *b1_out = 0;
        if (b0_out) *b0_out = 0;
        return;
    }
    qcc_gate_cnot(epr_state, 0, 1);
    qcc_gate_hadamard(epr_state, 0);
    double p[4];
    for (int k=0; k<4; k++)
        p[k] = epr_state->amps_real[k]*epr_state->amps_real[k]
             + epr_state->amps_imag[k]*epr_state->amps_imag[k];
    int outcome = 0;
    for (int k=1; k<4; k++) if (p[k] > p[outcome]) outcome = k;
    if (b1_out) *b1_out = (outcome >> 1) & 1;
    if (b0_out) *b0_out = outcome & 1;
    memset(epr_state->amps_real, 0, 4*sizeof(double));
    memset(epr_state->amps_imag, 0, 4*sizeof(double));
    epr_state->amps_real[outcome] = 1.0;
}

bool qcc_superdense_simulate(int b1, int b0) {
    qcc_state_t *epr = qcc_epr_pair();
    if (!epr) return false;
    qcc_superdense_encode(epr, b1, b0);
    int rb1, rb0;
    qcc_superdense_decode(epr, &rb1, &rb0);
    qcc_state_destroy(epr);
    return (rb1 == b1) && (rb0 == b0);
}

/* ================================================================== *
 *  L2: Quantum Teleportation (Bennett et al. 1993)
 *  1 ebit + 2 cbits = 1 qubit
 * ================================================================== */

qcc_qubit_t qcc_teleport(const qcc_qubit_t *psi, qcc_state_t *epr_state,
                          int bits[2]) {
    qcc_qubit_t result = {1.0, 0.0, 0.0, 0.0};
    if (!psi || !epr_state || epr_state->num_qubits < 2) return result;

    qcc_state_t *psi_s = qcc_state_create(1);
    if (!psi_s) return result;
    psi_s->amps_real[0]=psi->alpha_real; psi_s->amps_imag[0]=psi->alpha_imag;
    psi_s->amps_real[1]=psi->beta_real;  psi_s->amps_imag[1]=psi->beta_imag;

    qcc_state_t *comb = qcc_state_tensor(psi_s, epr_state);
    qcc_state_destroy(psi_s);
    if (!comb) return result;

    qcc_gate_cnot(comb, 0, 1);
    qcc_gate_hadamard(comb, 0);

    double p00=0,p01=0,p10=0,p11=0;
    for (size_t i=0; i<8; i++) {
        double prob = comb->amps_real[i]*comb->amps_real[i]
                    + comb->amps_imag[i]*comb->amps_imag[i];
        if ((i&3)==0) p00+=prob; else if ((i&3)==1) p01+=prob;
        else if ((i&3)==2) p10+=prob; else p11+=prob;
    }
    double r = (double)rand()/(double)RAND_MAX;
    if (r<p00) {bits[0]=0;bits[1]=0;}
    else if (r<p00+p01) {bits[0]=1;bits[1]=0;}
    else if (r<p00+p01+p10) {bits[0]=0;bits[1]=1;}
    else {bits[0]=1;bits[1]=1;}

    double ar=0,ai=0,br=0,bi=0;
    for (size_t i=0; i<8; i++) {
        size_t q0=i&1, q1=(i>>1)&1, q2=(i>>2)&1;
        if ((int)q0!=bits[0] || (int)q1!=bits[1]) continue;
        if (q2==0) { ar+=comb->amps_real[i]; ai+=comb->amps_imag[i]; }
        else { br+=comb->amps_real[i]; bi+=comb->amps_imag[i]; }
    }
    double norm=sqrt(ar*ar+ai*ai+br*br+bi*bi);
    if (norm>1e-15) { ar/=norm; ai/=norm; br/=norm; bi/=norm; }
    else { ar=1.0; ai=0.0; br=0.0; bi=0.0; }
    if (bits[0]) { double tr=ar,ti=ai; ar=br;ai=bi; br=tr;bi=ti; }
    if (bits[1]) { br=-br; bi=-bi; }
    result.alpha_real=ar; result.alpha_imag=ai;
    result.beta_real=br; result.beta_imag=bi;
    qcc_state_destroy(comb);
    return result;
}

/* ================================================================== *
 *  L2: Resource Tracking and Fundamental Bounds
 * ================================================================== */

void qcc_resources_init(qcc_protocol_resources_t *res) {
    if (!res) return;
    res->qubits_sent=0; res->cbits_sent=0;
    res->epr_pairs_consumed=0; res->local_gates=0;
    res->error_prob=0.0;
}

double qcc_holevo_bound(size_t num_qubits) {
    /* Holevo's theorem: chi <= n bits for n-qubit system */
    return (double)num_qubits;
}

size_t qcc_nayak_lower_bound(size_t log_rank) {
    /* Nayak (1999): Q(f) >= (1/2)*log_rank - O(1) */
    if (log_rank <= 1) return 0;
    return (log_rank - 1) / 2;
}

size_t qcc_kremer_lower_bound(size_t log_rank) {
    /* Kremer (1995): Q(f) >= (1/2)*ceil(log2(rank(M_f))) */
    return (log_rank + 1) / 2;
}

/* ================================================================== *
 *  L8: Quantum Random Access Codes (QRAC)
 *  (2,1,0.85)-QRAC: encode 2 bits into 1 qubit
 *  (3,1,0.79)-QRAC: encode 3 bits into 1 qubit
 * ================================================================== */

qcc_qubit_t qcc_qrac_encode_2_1(int b1, int b0) {
    /* Encoding: 00->|0>, 01->|+>, 10->|->, 11->|1> */
    if (b1 == 0 && b0 == 0) return qcc_qubit_zero();
    if (b1 == 0 && b0 == 1) return qcc_qubit_plus();
    if (b1 == 1 && b0 == 0) return qcc_qubit_minus();
    return qcc_qubit_one();
}

int qcc_qrac_decode_2_1(const qcc_qubit_t *q, int i) {
    if (!q) return 0;
    qcc_qubit_t m = *q;
    /* For bit 0: measure in computational basis. P(0) = |alpha|^2 */
    if (i == 0) return qcc_qubit_measure(&m);
    /* For bit 1: measure in Hadamard basis. P(+) = |<+|psi>|^2 */
    /* Simulate: apply H then measure */
    qcc_state_t *s = qcc_state_create(1);
    s->amps_real[0]=q->alpha_real; s->amps_imag[0]=q->alpha_imag;
    s->amps_real[1]=q->beta_real;  s->amps_imag[1]=q->beta_imag;
    qcc_gate_hadamard(s, 0);
    int result = (int)qcc_state_measure(s);
    qcc_state_destroy(s);
    return result;
}

qcc_qubit_t qcc_qrac_encode_3_1(int b2, int b1, int b0) {
    /* Encode 3 bits onto Bloch sphere vertices of a cube */
    int idx = (b2<<2) | (b1<<1) | b0;
    double theta_vals[8] = {
        M_PI/4, M_PI/4, 3*M_PI/4, 3*M_PI/4,
        M_PI/4, M_PI/4, 3*M_PI/4, 3*M_PI/4
    };
    double phi_vals[8] = {
        M_PI/4, 7*M_PI/4, 3*M_PI/4, 5*M_PI/4,
        3*M_PI/4, 5*M_PI/4, M_PI/4, 7*M_PI/4
    };
    return qcc_qubit_from_bloch(theta_vals[idx], phi_vals[idx]);
}

int qcc_qrac_decode_3_1(const qcc_qubit_t *q, int i) {
    if (!q || i < 0 || i > 2) return 0;
    /* Measure in basis optimized for bit i */
    qcc_state_t *s = qcc_state_create(1);
    s->amps_real[0]=q->alpha_real; s->amps_imag[0]=q->alpha_imag;
    s->amps_real[1]=q->beta_real;  s->amps_imag[1]=q->beta_imag;
    /* Rotate to measurement basis */
    if (i == 0) { /* X-basis measurement */ }
    else if (i == 1) { qcc_gate_hadamard(s, 0); }
    else { qcc_gate_phase(s, 0); qcc_gate_hadamard(s, 0); }
    int result = (int)qcc_state_measure(s);
    qcc_state_destroy(s);
    return result;
}
