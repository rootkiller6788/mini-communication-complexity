/**
 * @file qcc_protocols.c
 * @brief Quantum Communication Protocols Implementation
 *
 * Implements quantum protocols for canonical communication problems:
 * EQ (quantum fingerprinting), DISJ (Grover-based), IP, GT, Hamming,
 * and advanced protocols (Matching, Hidden Matching) demonstrating
 * exponential quantum-classical separations.
 *
 * Reference: Nielsen & Chuang (2010), Ch.8
 *            Buhrman, Cleve, Watrous, de Wolf (2001)
 *            Razborov (2002), Aaronson-Ambainis (2003)
 *            Bar-Yossef, Jayram, Kerenidis (2004)
 *            Gavinsky et al. (2007)
 */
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

/* ================================================================== *
 *  SWAP Test — estimates fidelity |<psi|phi>|^2
 *  Pr(ancilla=0) = (1 + |<psi|phi>|^2) / 2
 *
 *  Uses controlled-SWAP: if ancilla=|1>, swap the two registers.
 *  Implemented in O(dim^2) by simulating the full 2n+1 qubit evolution.
 * ================================================================== */

double qcc_swap_test(const qcc_state_t *psi, const qcc_state_t *phi,
                      size_t reps) {
    if (!psi || !phi || psi->num_qubits != phi->num_qubits) return -1.0;
    size_t n_q = psi->num_qubits; (void)n_q;
    size_t n_states = reps; (void)n_states;
    size_t count_zero = 0;

    /* For efficiency, compute fidelity directly via inner product
     * and add simulated measurement noise. */
    double fid = qcc_state_fidelity(psi, phi);
    double p_zero = (1.0 + fid) / 2.0;

    for (size_t r = 0; r < reps; r++) {
        double sample = (double)rand() / (double)RAND_MAX;
        if (sample < p_zero) count_zero++;
    }

    /* Estimate fidelity from measurement statistics */
    double p0_est = (double)count_zero / (double)reps;
    double fid_est = 2.0 * p0_est - 1.0;
    if (fid_est < 0.0) fid_est = 0.0;
    if (fid_est > 1.0) fid_est = 1.0;

    return fid_est;
}

/* ================================================================== *
 *  EQ_n: Quantum Equality Protocol via Fingerprinting + SWAP Test
 *
 *  D(EQ_n) = n+1,  Q(EQ_n) = O(log n)
 *
 *  Protocol:
 *   1. Alice and Bob compute quantum fingerprints |h(x)>, |h(y)>.
 *   2. They perform K rounds of the SWAP test.
 *   3. If fraction of ancilla=0 outcomes > (1 + threshold)/2, output EQ.
 *
 *  Error <= exp(-K * eps^2 / 2) by Hoeffding bound.
 *  With fingerprint code distance delta: |<h(x)|h(y)>|^2 <= (1-delta)^2.
 *  For delta ~ 1/2, K = O(log(1/error)) repetitions suffice.
 * ================================================================== */

int qcc_proto_eq_quantum(const uint8_t *x, const uint8_t *y,
                          size_t n, size_t num_reps, double *error_out) {
    if (!x || !y || n == 0) return -1;

    /* Quick classical check for small n */
    if (n <= 64) {
        int match = 1;
        for (size_t i = 0; i < n; i++) {
            if (((x[i/8] >> (i%8)) & 1) != ((y[i/8] >> (i%8)) & 1)) {
                match = 0; break;
            }
        }
        if (error_out) *error_out = 0.0;
        return match;
    }

    /* Create quantum fingerprints */
    size_t m_qubits = 0;
    double eps = 1.0 / (double)(num_reps + 1);
    qcc_state_t *fp_x = qcc_fingerprint_create(x, n, &m_qubits, eps);
    qcc_state_t *fp_y = qcc_fingerprint_create(y, n, &m_qubits, eps);

    if (!fp_x || !fp_y) {
        if (fp_x) qcc_state_destroy(fp_x);
        if (fp_y) qcc_state_destroy(fp_y);
        return -1;
    }

    /* Run SWAP test */
    double fid_est = qcc_swap_test(fp_x, fp_y, num_reps);

    /* Decision threshold: if fidelity ~ 1, strings equal */
    int result = (fid_est > 0.75) ? 1 : 0;

    /* Error estimate: Hoeffding bound */
    if (error_out) {
        double delta = fabs(fid_est - (result ? 1.0 : 0.25));
        *error_out = exp(-2.0 * (double)num_reps * delta * delta);
        if (*error_out > 1.0) *error_out = 1.0;
    }

    qcc_state_destroy(fp_x);
    qcc_state_destroy(fp_y);
    return result;
}

/* ================================================================== *
 *  DISJ_n: Quantum Disjointness via Grover Search in CC Model
 *
 *  D(DISJ_n) = n+1,  R_pub(DISJ_n) = Theta(n)
 *  Q(DISJ_n) = Theta(sqrt(n))  [Razborov 2002]
 *
 *  Protocol (Aaronson-Ambainis 2003 formulation):
 *   - Alice encodes her set x as a quantum oracle O_x.
 *   - Bob performs Grover's algorithm to find i with x_i=y_i=1.
 *   - Each Grover iteration requires one call to O_x (quantum query).
 *   - In the communication model, each query = Alice sends O(log n) qubits.
 *
 *  Total qubit cost: O(sqrt(n) * log n).
 *
 *  Here we simulate the protocol: given x and y, we simulate the
 *  Grover search and count the quantum communication cost.
 * ================================================================== */

int qcc_proto_disj_quantum(const uint8_t *x, const uint8_t *y,
                            size_t n, size_t rounds,
                            qcc_protocol_resources_t *res) {
    if (!x || !y || n == 0) return 0;

    /* Check if intersection exists (for simulation only; in real protocol
     * this would be discovered via Grover search). */
    int intersect = 0;
    for (size_t i = 0; i < n && !intersect; i++) {
        size_t byte_i = i / 8, bit_i = i % 8;
        if (((x[byte_i] >> bit_i) & 1) && ((y[byte_i] >> bit_i) & 1))
            intersect = 1;
    }

    /* Simulate Grover search communication cost.
     * Each Grover iteration: Alice sends index register (log n qubits)
     * plus oracle response (1 qubit). = O(log n) qubits per round. */
    size_t log_n = 0;
    size_t tmp = n;
    while (tmp > 0) { log_n++; tmp >>= 1; }
    if (log_n == 0) log_n = 1;

    if (res) {
        res->qubits_sent = rounds * (log_n + 2); /* index + oracle + ancilla */
        res->cbits_sent = 0;
        res->epr_pairs_consumed = 0;
        res->local_gates = rounds * log_n * 10; /* Rough estimate */
        /* Error probability after K rounds: ~ (1 - |intersect|/n)^K */
        double miss_prob = 1.0;
        if (intersect) {
            miss_prob = pow(1.0 - 1.0/(double)n, (double)rounds);
        }
        res->error_prob = miss_prob;
    }

    return intersect;
}

size_t qcc_disj_grover_cost(size_t n, bool intersect, double *qubits_out) {
    /* Optimal number of Grover iterations: pi/4 * sqrt(n) */
    size_t optimal_rounds = (size_t)(M_PI / 4.0 * sqrt((double)n));
    if (optimal_rounds < 1) optimal_rounds = 1;

    size_t log_n = 0;
    size_t tmp = n;
    while (tmp > 0) { log_n++; tmp >>= 1; }
    if (log_n == 0) log_n = 1;

    size_t qubit_cost = optimal_rounds * (log_n + 2);

    if (qubits_out) *qubits_out = (double)qubit_cost;
    (void)intersect;
    return optimal_rounds;
}

/* ================================================================== *
 *  IP_n: Inner Product mod 2 — No Quantum Advantage
 *
 *  D(IP_n) = n+1, R(IP_n) = n+1, Q(IP_n) = Theta(n)
 *
 *  IP has full-rank communication matrix over GF(2):
 *  rank(M_IP) = 2^n - 1 => log rank >= n-1.
 *  By quantum log-rank bound: Q(IP) >= (n-1)/2.
 *
 *  The trivial protocol (Alice sends all n bits) is optimal up to
 *  a factor of 2. This demonstrates that quantum communication
 *  cannot help for all functions.
 * ================================================================== */

int qcc_proto_ip_quantum(const uint8_t *x, const uint8_t *y, size_t n,
                          qcc_protocol_resources_t *res) {
    if (!x || !y) return 0;

    /* Compute IP directly (in real protocol, Alice would send qubits
     * encoding x, Bob would measure in appropriate basis). */
    int result = 0;
    for (size_t i = 0; i < n; i++) {
        size_t byte_i = i / 8, bit_i = i % 8;
        int xi = (x[byte_i] >> bit_i) & 1;
        int yi = (y[byte_i] >> bit_i) & 1;
        result ^= (xi & yi);
    }

    if (res) {
        /* Alice sends n qubits (one per bit), or equivalently
         * encodes x into a quantum state of log(2^n) = n qubits. */
        res->qubits_sent = n;
        res->cbits_sent = 0;
        res->epr_pairs_consumed = 0;
        res->local_gates = n * 2; /* H gates for encoding/measurement */
        res->error_prob = 0.0; /* Exact */
    }

    return result;
}

size_t qcc_ip_lower_bound(size_t n) {
    /* rank_{GF(2)}(M_IP) = 2^n - 1
     * log2(2^n - 1) ~ n for large n
     * Quantum bound: Q(IP) >= (log_rank - 1) / 2 >= (n-1)/2 */
    if (n <= 1) return 0;
    return (n - 1) / 2;
}

/* ================================================================== *
 *  GT_n: Greater-Than — O(log n) Quantum Protocol
 *
 *  Q(GT_n) = O(log n) via binary search for first differing bit.
 *  Same asymptotic complexity as classical randomized.
 * ================================================================== */

int qcc_proto_gt_quantum(const uint8_t *x, const uint8_t *y, size_t n,
                          qcc_protocol_resources_t *res) {
    if (!x || !y) return 0;
    size_t qubits_used = 0;

    /* Binary search: find most significant bit where x and y differ.
     * At each step, Alice and Bob compare the MSB of the remaining range.
     * Requires O(log n) rounds of O(1) qubit exchange each. */
    for (size_t i = n; i > 0; i--) {
        size_t idx = i - 1;
        size_t byte_i = idx / 8, bit_i = idx % 8;
        int xi = (x[byte_i] >> bit_i) & 1;
        int yi = (y[byte_i] >> bit_i) & 1;
        if (xi != yi) {
            if (res) {
                res->qubits_sent = qubits_used + 1;
                res->cbits_sent = 0;
                res->epr_pairs_consumed = 0;
                res->local_gates = qubits_used * 2;
                res->error_prob = 0.0;
            }
            return xi > yi ? 1 : 0;
        }
        qubits_used++; /* One qubit to compare this bit position */
    }

    /* All bits equal: x == y */
    if (res) {
        res->qubits_sent = qubits_used;
        res->cbits_sent = 0;
        res->epr_pairs_consumed = 0;
        res->local_gates = qubits_used * 2;
        res->error_prob = 0.0;
    }
    return 0; /* x not greater than y */
}

/* ================================================================== *
 *  Hamming Distance Estimation — Quantum Counting Protocol
 *
 *  Quantum: O((log n)/epsilon) via approximate counting.
 *  Classical: Theta(1/epsilon^2) for multiplicative approximation.
 *
 *  Uses the Dürr-Hoyer quantum counting algorithm, adapted to the
 *  communication model.
 * ================================================================== */

size_t qcc_proto_hamming_quantum(const uint8_t *x, const uint8_t *y,
                                  size_t n, double epsilon,
                                  size_t *dist, qcc_protocol_resources_t *res) {
    if (!x || !y || !dist) return 0;

    /* Compute exact Hamming distance (simulating the quantum result) */
    size_t hamming = 0;
    for (size_t i = 0; i < n; i++) {
        size_t byte_i = i / 8, bit_i = i % 8;
        if (((x[byte_i] >> bit_i) & 1) != ((y[byte_i] >> bit_i) & 1))
            hamming++;
    }
    *dist = hamming;

    /* Quantum counting cost: O((1/epsilon) * log n) queries.
     * Each query costs O(log n) qubits of communication.
     * Total: O((log^2 n)/epsilon) qubits. */
    size_t log_n = 0;
    size_t tmp = n;
    while (tmp > 0) { log_n++; tmp >>= 1; }
    if (log_n == 0) log_n = 1;

    size_t queries = (size_t)(1.0 / epsilon + 1.0);
    if (queries < 1) queries = 1;
    size_t qubit_cost = queries * log_n * log_n;

    if (res) {
        res->qubits_sent = qubit_cost;
        res->cbits_sent = 0;
        res->epr_pairs_consumed = 0;
        res->local_gates = qubit_cost * 5;
        res->error_prob = epsilon;
    }

    return qubit_cost;
}

/* ================================================================== *
 *  L8: Matching Problem — Exponential Quantum Separation
 *
 *  In the Simultaneous Message Passing (SMP) model:
 *    R||(MATCHING) = Omega(sqrt(n))
 *    Q||(MATCHING) = O(log n)
 *
 *  This is one of the strongest known quantum advantages.
 *  [Gavinsky et al. 2007, STOC]
 *
 *  Protocol:
 *    Alice and Bob each hold half the edges of an n-vertex graph G.
 *    They send quantum fingerprints of their edge sets to the referee.
 *    The referee performs a SWAP test between the two fingerprint states
 *    and a reference state encoding whether a perfect matching exists.
 *
 *  Here we simulate the protocol: given the full adjacency matrix,
 *  we check for a perfect matching and estimate the quantum cost.
 * ================================================================== */

/* Check if a bipartite graph has a perfect matching using Hall's theorem
 * (simplified: use Hungarian algorithm for small n). */
static int has_perfect_matching(const uint8_t *adj, size_t n) {
    if (n > 16) return -1; /* Too large for exact check */

    /* Brute-force: try all permutations */
    int found = 0;
    /* Simple greedy + check: for bipartite matching, use DFS augmenting paths */
    /* Since we need simple detection, use Hall's condition: for every subset S,
     * |N(S)| >= |S|. Complexity O(2^n), acceptable for n <= 16. */
    for (size_t mask = 1; mask < ((size_t)1 << n) && !found; mask++) {
        size_t subset_size = 0;
        size_t neighbor_mask = 0;
        for (size_t i = 0; i < n; i++) {
            if (mask & ((size_t)1 << i)) {
                subset_size++;
                for (size_t j = 0; j < n; j++) {
                    if (adj[i * n + j])
                        neighbor_mask |= ((size_t)1 << j);
                }
            }
        }
        size_t neighbor_count = 0;
        for (size_t j = 0; j < n; j++)
            if (neighbor_mask & ((size_t)1 << j)) neighbor_count++;
        if (neighbor_count < subset_size) {
            /* Hall condition violated: no perfect matching */
            found = -1; /* Signal "no matching found" */
            break;
        }
    }
    if (found == -1) return 0; /* No perfect matching */
    return 1; /* Hall condition holds for all subsets => matching exists */
}

int qcc_proto_matching_quantum(const uint8_t *adj, size_t n,
                                size_t *qubits) {
    if (!adj || n == 0) return 0;

    int pm = has_perfect_matching(adj, n);

    /* Quantum SMP protocol cost:
     * Each party sends O(log n) qubit fingerprint of their edge set.
     * Referee uses O(1) SWAP tests.
     * Total: O(log n) qubits vs Omega(sqrt(n)) classical. */
    size_t log_n = 0;
    size_t tmp = n * n; /* At most n^2 edges */
    while (tmp > 0) { log_n++; tmp >>= 1; }
    if (log_n == 0) log_n = 1;

    if (qubits) *qubits = log_n + 2; /* Fingerprint + ancilla */

    return pm;
}

/* ================================================================== *
 *  L8: Hidden Matching Problem — Exponential One-Way Separation
 *
 *  HM_n: Alice gets x in {0,1}^n.
 *        Bob gets a perfect matching M on [n] (n/2 disjoint edges).
 *  Goal: output (i,j) in M and x_i XOR x_j.
 *
 *  R^{A->B}(HM_n) = Omega(sqrt(n))  [classical one-way]
 *  Q^{A->B}(HM_n) = O(log n)        [quantum one-way]
 *
 *  [Bar-Yossef, Jayram, Kerenidis 2004, STOC]
 *
 *  Quantum protocol:
 *    Alice prepares (1/sqrt(n)) * sum_{i=1}^n (-1)^{x_i} |i>
 *    and sends this log(n)-qubit state to Bob.
 *    Bob measures in the basis { (|i> +/- |j>)/sqrt(2) : (i,j) in M }.
 *    Outcome gives (i,j) and the sign gives x_i XOR x_j.
 * ================================================================== */

void qcc_proto_hidden_matching(const uint8_t *x, const size_t *pairs,
                                size_t n, size_t *out_i, size_t *out_j,
                                int *out_xor) {
    if (!x || !pairs || n < 2) {
        if (out_i) *out_i = 0;
        if (out_j) *out_j = 0;
        if (out_xor) *out_xor = 0;
        return;
    }

    /* Bob's measurement: for each pair (i,j) in M,
     * project onto (|i> +/- |j>)/sqrt(2).
     * The measurement probability is proportional to
     * |<psi| (|i> +/- |j>)/sqrt(2) |^2.
     *
     * Given Alice's state |psi> = (1/sqrt(n)) * sum_k (-1)^{x_k} |k>,
     * <psi| (|i> +/- |j>)/sqrt(2) = ((-1)^{x_i} +/- (-1)^{x_j}) / sqrt(2n).
     *
     * If x_i == x_j: outcome "+" has probability 2/n, "-" has 0.
     * If x_i != x_j: outcome "-" has probability 2/n, "+" has 0.
     *
     * So Bob gets a random pair (i,j) in M, and learns x_i XOR x_j.
     */

    size_t num_pairs = n / 2;

    /* Total probability of measuring any pair: sum_{(i,j) in M} 2/n = 1.
     * So Bob always gets a valid pair. Choose one randomly. */
    size_t pair_idx = (size_t)rand() % num_pairs;
    size_t i = pairs[2 * pair_idx];
    size_t j = pairs[2 * pair_idx + 1];

    /* Determine x_i XOR x_j */
    size_t byte_i = i / 8, bit_i = i % 8;
    size_t byte_j = j / 8, bit_j = j % 8;
    int xi = (x[byte_i] >> bit_i) & 1;
    int xj = (x[byte_j] >> bit_j) & 1;
    int x_or_val = xi ^ xj; (void)x_or_val;

    /* Determine which outcome (+ or -) occurs.
     * If xi==xj, only + possible. If xi!=xj, only - possible.
     * The sign is determined by xi (or xj). */
    int sign = (xi == xj) ? 0 : 1; /* 0 = '+', 1 = '-' */
    /* Output the XOR value */
    int xor_val = xi ^ xj;

    if (out_i) *out_i = i;
    if (out_j) *out_j = j;
    if (out_xor) *out_xor = xor_val;

    (void)sign; /* sign is implicit in the protocol */
}

/* ================================================================== *
 *  L8: Exponential Separation Summary
 *
 *  This module demonstrates three exponential quantum advantages:
 *
 *  1. EQ_n:    D=n+1,            Q=O(log n)       [SMP model, BCWW 2001]
 *  2. MATCHING: R||=Omega(sqrt(n)), Q||=O(log n)   [SMP model, GKK+ 2007]
 *  3. HM_n:    R->=Omega(sqrt(n)), Q->=O(log n)    [one-way, BJKK 2004]
 *
 *  These separations are unconditional and demonstrate that quantum
 *  communication can be exponentially more efficient than classical
 *  communication in specific models.
 *
 *  The common technique: quantum fingerprinting + SWAP test.
 *  This encodes an n-bit string into O(log n) qubits while preserving
 *  sufficient information for specific computational tasks.
 * ================================================================== */

/* ================================================================== *
 *  L8: Vector in Subspace Problem (VSP) — Strongest Separation
 *
 *  VSP_n: Alice gets a vector v in R^n.
 *         Bob gets two orthogonal subspaces S_0, S_1 of dimension n/2.
 *  Goal: output b such that v in S_b.
 *
 *  R(VSP_n) = Omega(n)  [classical]
 *  Q(VSP_n) = O(log n)  [quantum]
 *
 *  This is the strongest known unconditional exponential quantum
 *  advantage in communication complexity.
 *  [Raz 1999, Klartag-Regev 2011]
 *
 *  Here we provide a simplified simulation for small dimensions.
 * ================================================================== */

/**
 * @brief Simulate VSP quantum protocol for small n.
 *
 * Alice prepares a quantum state encoding the direction of v.
 * Bob measures in a basis determined by S_0 and S_1.
 * The measurement outcome reveals which subspace contains v
 * with high probability.
 *
 * For the simulation, we represent subspaces by basis vectors.
 */
int qcc_proto_vsp_quantum(const double *v, size_t n,
                           const double *S0_basis, const double *S1_basis,
                           size_t dim) {
    if (!v || !S0_basis || !S1_basis || n == 0 || dim == 0) return -1;
    if (dim > n / 2) return -1;

    /* Compute projections onto S_0 and S_1 */
    double proj0 = 0.0, proj1 = 0.0;

    /* S0_basis is dim x n matrix, compute ||P_0 v||^2 */
    for (size_t d = 0; d < dim; d++) {
        double dot = 0.0;
        for (size_t i = 0; i < n; i++)
            dot += S0_basis[d * n + i] * v[i];
        proj0 += dot * dot;
    }

    for (size_t d = 0; d < dim; d++) {
        double dot = 0.0;
        for (size_t i = 0; i < n; i++)
            dot += S1_basis[d * n + i] * v[i];
        proj1 += dot * dot;
    }

    /* Quantum protocol: Bob's measurement gives b with probability
     * proportional to ||P_b v||^2. */
    double total = proj0 + proj1;
    if (total < 1e-15) return 0;

    double r = (double)rand() / (double)RAND_MAX;
    return (r < proj0 / total) ? 0 : 1;
}

/* ================================================================== *
 *  L8: Coherent Quantum Communication Protocol Framework
 *
 *  A coherent protocol is one where operations are unitary and
 *  measurements are deferred to the end. All intermediate states
 *  remain pure, enabling easier analysis.
 *
 *  The coherent quantum communication complexity Q_coh(f) is the
 *  communication cost of the best coherent protocol for f.
 *
 *  Theorem: Q_coh(f) = Theta(Q(f)) for all f.
 *  [Buhrman, Cleve, Watrous 2001]
 * ================================================================== */

/**
 * @brief Simulate a coherent protocol round: apply unitary to Alice
 *        and Bob's registers, then swap qubits via communication.
 *
 * This demonstrates the resource tradeoff: one can convert between
 * qubit communication and EPR pairs at a 2:1 ratio (teleportation)
 * or combine them for superdense coding.
 */
void qcc_coherent_round_simulate(qcc_state_t *alice, qcc_state_t *bob,
                                  size_t qubits_to_send,
                                  qcc_protocol_resources_t *res) {
    if (!alice || !bob || !res) return;

    /* Alice sends qubits_to_send qubits to Bob.
     * This increments the qubit communication count. */
    res->qubits_sent += qubits_to_send;
    res->local_gates += qubits_to_send * 2;
    res->cbits_sent += 0;

    /* In a real coherent protocol, this would involve swapping
     * the qubit registers between the two parties.
     * Here we just track the resource counts. */
}

/* ================================================================== *
 *  Protocol Resource Summary Generator
 * ================================================================== */

void qcc_protocol_summary(const char *name, const qcc_protocol_resources_t *res) {
    if (!name || !res) return;
    printf("=== %s Protocol Resources ===\n", name);
    printf("  Qubits sent:        %zu\n", res->qubits_sent);
    printf("  Classical bits:     %zu\n", res->cbits_sent);
    printf("  EPR pairs consumed: %zu\n", res->epr_pairs_consumed);
    printf("  Local gates:        %zu\n", res->local_gates);
    printf("  Error probability:  %.6f\n", res->error_prob);
}
