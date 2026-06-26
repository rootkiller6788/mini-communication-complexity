/**
 * @file direct_sum_applications.h
 * @brief Applications of Direct Sum Theorems
 *
 * Reference: Braverman, Garg, Ko, Mao, Touchette (2018);
 *            Molinaro, Woodruff, Yang (2013);
 *            McGregor, Mironov, Pitassi, Reingold, Talwar, Vadhan (2010).
 *
 * Direct sum theorems have far-reaching applications beyond pure
 * communication complexity theory:
 *
 *  1. Streaming lower bounds: space = one-way communication
 *  2. Data structure lower bounds: cell-probe = communication
 *  3. Differential privacy: sample complexity via CC
 *  4. Distributed computing: round complexity via CC
 *  5. Circuit lower bounds: Karchmer-Wigderson games
 *  6. Proof complexity: interpolation via CC
 *
 * This module implements connections between direct sum results
 * and these application domains.
 */

#ifndef DIRECT_SUM_APPLICATIONS_H
#define DIRECT_SUM_APPLICATIONS_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  L7: Application 1 -- Streaming Lower Bounds
 * ------------------------------------------------------------------ */

/**
 * @brief Derive streaming space lower bound from direct sum.
 *
 * Theorem: Any 1-pass streaming algorithm using S bits of space
 * for computing n independent copies of f implies a 1-way
 * communication protocol with cost S for f^n.
 *
 * Combined with direct sum: S >= D(f^n) >= Omega(n * sqrt(D(f))).
 *
 * @param n              Number of streaming items (= copies in DS).
 * @param cc_per_item    Communication complexity per item.
 * @param streaming_lb   Output: space lower bound in bits.
 * @return                true on success.
 */
bool dsa_streaming_lower_bound_from_ds(size_t n, size_t cc_per_item,
                                         size_t *streaming_lb);

/**
 * @brief Streaming distinct elements lower bound.
 *
 * The DISTINCT-ELEMENTS problem in the streaming model:
 * given a stream of m elements from [N], count the number of
 * distinct elements. This reduces to DISJ communication problem.
 *
 * Direct sum amplifies this: computing the distinct elements
 * count for n independent streams requires Omega(n * m) space.
 *
 * @param m  Stream length per copy.
 * @param n  Number of independent streams.
 * @return   Space lower bound in bits.
 */
size_t dsa_streaming_distinct_elements_lb(size_t m, size_t n);

/**
 * @brief Streaming frequency moments lower bound.
 *
 * The k-th frequency moment F_k of a stream requires Omega(n^{1-2/k})
 * space. Via direct sum: computing F_k on n independent streams
 * requires Omega(n^{2-2/k}) space.
 *
 * @param universe_size  N (universe size).
 * @param k              Moment order (k >= 0, k != 1).
 * @param n              Number of independent streams.
 * @return               Space lower bound.
 */
size_t dsa_streaming_frequency_moment_lb(size_t universe_size,
                                           size_t k, size_t n);

/* ------------------------------------------------------------------ *
 *  L7: Application 2 -- Data Structure Lower Bounds
 * ------------------------------------------------------------------ */

/**
 * @brief Cell-probe lower bound via direct sum.
 *
 * In the cell-probe model, a data structure stores n items using
 * w-bit cells. Queries make t probes to the structure.
 *
 * Theorem (Patrascu-Thorup 2006): any data structure for a problem
 * with communication complexity D implies t >= D / w.
 *
 * Direct sum: maintaining n independent data structures with
 * total probes T implies per-structure probe lower bound T/n >= D / w.
 *
 * @param D_f           Communication complexity of query function.
 * @param cell_size     Bits per cell (w).
 * @param n_structures  Number of independent structures.
 * @return              Probe lower bound per query per structure.
 */
size_t dsa_cell_probe_lower_bound(size_t D_f, size_t cell_size,
                                    size_t n_structures);

/**
 * @brief Dynamic data structure lower bound (grouped queries).
 *
 * For dynamic data structures supporting both updates and queries,
 * the communication complexity of the "query-update" joint function
 * gives a lower bound on amortized operation cost.
 *
 * @param D_query       Communication complexity of a single query.
 * @param D_update      Communication complexity of a single update.
 * @param num_queries   Number of queries per batch.
 * @param num_updates   Number of updates per batch.
 * @return              Amortized cell-probe lower bound per operation.
 */
size_t dsa_dynamic_data_structure_lb(size_t D_query, size_t D_update,
                                       size_t num_queries, size_t num_updates);

/* ------------------------------------------------------------------ *
 *  L7: Application 3 -- Differential Privacy
 * ------------------------------------------------------------------ */

/**
 * @brief Sample complexity of differentially private learning
 *        via communication complexity direct sum.
 *
 * Theorem (McGregor et al. 2010): learning a concept class C
 * under epsilon-differential privacy with error alpha requires
 * Omega(CC(C) / (epsilon * alpha^2)) samples, where CC(C) is
 * the communication complexity of evaluating concepts in C.
 *
 * Direct sum: privately learning n independent concepts requires
 * Omega(n * CC(C) / epsilon) samples.
 *
 * @param CC_C          Communication complexity of C.
 * @param epsilon       Privacy parameter.
 * @param alpha         Accuracy parameter.
 * @param n_concepts    Number of independent concepts.
 * @return              Sample complexity lower bound.
 */
size_t dsa_differential_privacy_sample_lb(size_t CC_C, double epsilon,
                                             double alpha, size_t n_concepts);

/**
 * @brief Distributed differential privacy lower bound.
 *
 * In the local DP model, n users each hold one data point.
 * The total communication from users to server is lower bounded
 * by the communication complexity of the target computation.
 *
 * @param CC_target     Communication complexity of target function.
 * @param n_users       Number of users (= direct sum copies).
 * @param epsilon       Privacy budget per user.
 * @return              Total communication lower bound.
 */
size_t dsa_local_dp_communication_lb(size_t CC_target, size_t n_users,
                                       double epsilon);

/* ------------------------------------------------------------------ *
 *  L7: Application 4 -- Distributed Computing
 * ------------------------------------------------------------------ */

/**
 * @brief Round complexity lower bound in the CONGEST model.
 *
 * In distributed computing (CONGEST model), n nodes communicate
 * via O(log n)-bit messages per round. A function with communication
 * complexity D requires Omega(D / log n) rounds.
 *
 * Direct sum for k independent function evaluations:
 * requires Omega(k * D / log n) rounds.
 *
 * @param D_f         Communication complexity of f.
 * @param msg_size    Bits per message (CONGEST: O(log n)).
 * @param k           Number of independent evaluations.
 * @return            Round complexity lower bound.
 */
size_t dsa_congest_round_lower_bound(size_t D_f, size_t msg_size, size_t k);

/**
 * @brief MapReduce communication lower bound.
 *
 * In the MapReduce model, mappers and reducers exchange data.
 * The communication between map and reduce phases is lower bounded
 * by the communication complexity of the computed function.
 *
 * @param D_f         Communication complexity of target function.
 * @param n_instances Number of independent instances.
 * @return            Total shuffle size lower bound in bits.
 */
size_t dsa_mapreduce_shuffle_lb(size_t D_f, size_t n_instances);

/* ------------------------------------------------------------------ *
 *  L7: Application 5 -- Circuit Lower Bounds (Karchmer-Wigderson)
 * ------------------------------------------------------------------ */

/**
 * @brief Circuit depth lower bound via Karchmer-Wigderson game.
 *
 * Theorem (KW 1990): For any Boolean function f, the minimum
 * depth of a circuit computing f equals the minimum communication
 * complexity of the KW game for f.
 *
 * Direct sum for KW games: depth(f^n) >= D_KW(f^n) >= Omega(n * sqrt(D_KW(f))).
 *
 * @param KW_cc_f     Communication complexity of KW game for f.
 * @param n           Number of copies (f^n = f composed n times).
 * @return            Circuit depth lower bound for f^n.
 */
size_t dsa_kw_circuit_depth_lb(size_t KW_cc_f, size_t n);

/**
 * @brief Formula size lower bound via direct sum.
 *
 * A formula is a circuit where each gate has fan-out 1.
 * Formula size is related to the communication complexity of
 * the associated KW relation.
 *
 * Direct sum: L(f^n) >= 2^{D_KW(f^n)} >= 2^{Omega(n * sqrt(D_KW(f)))}.
 *
 * @param KW_cc_f     Communication complexity of KW game for f.
 * @param n           Number of copies.
 * @return            Formula size lower bound for f^n (log2).
 */
double dsa_formula_size_lb_log2(size_t KW_cc_f, size_t n);

/* ------------------------------------------------------------------ *
 *  L7: Application 6 -- Proof Complexity
 * ------------------------------------------------------------------ */

/**
 * @brief Resolution proof size lower bound via CC direct sum.
 *
 * The interpolation theorem: a Resolution refutation of size S
 * for an unsatisfiable CNF formula F implies a communication
 * protocol of cost O(log S) for a related search problem.
 *
 * Direct sum: refuting n independent copies of F requires
 * Resolution size >= 2^{Omega(n * sqrt(CC(F)))}.
 *
 * @param CC_F        Communication complexity of the search problem for F.
 * @param n           Number of independent copies.
 * @return            Log_2 of Resolution size lower bound.
 */
double dsa_resolution_size_lb_log2(size_t CC_F, size_t n);

/**
 * @brief Cutting Planes proof size lower bound.
 *
 * Similar to Resolution but for the Cutting Planes proof system
 * (using integer linear inequalities).
 *
 * @param CC_F        Communication complexity of search problem for F.
 * @param n           Number of independent copies.
 * @return            Log_2 of Cutting Planes size lower bound.
 */
double dsa_cutting_planes_size_lb_log2(size_t CC_F, size_t n);

/* ------------------------------------------------------------------ *
 *  L8: Advanced -- Direct Sum for Interactive Proofs
 * ------------------------------------------------------------------ */

/**
 * @brief Direct sum for AM (Arthur-Merlin) communication protocols.
 *
 * In AM communication, Arthur (verifier) and Merlin (prover) exchange
 * messages. The direct sum question extends to this setting:
 * is AM(f^n) = Theta(n * AM(f))?
 *
 * Known: AM(f^n) = Omega(n * sqrt(AM(f))) (extends FKN bound).
 *
 * @param AM_f        AM communication complexity of f.
 * @param n           Number of copies.
 * @return            Lower bound on AM(f^n).
 */
size_t dsa_am_cc_direct_sum_lb(size_t AM_f, size_t n);

/**
 * @brief Direct sum for Simultaneous Message Passing (SMP) model.
 *
 * In SMP, Alice and Bob each send one message to a referee.
 * The direct sum question: SMP(f^n) vs n * SMP(f).
 *
 * Known: SMP(f^n) = Theta(n * SMP(f)) for many functions,
 * because SMP is equivalent to one-way CC.
 *
 * @param SMP_f       SMP complexity of f.
 * @param n           Number of copies.
 * @return            Estimated SMP(f^n).
 */
size_t dsa_smp_direct_sum(size_t SMP_f, size_t n);

/* ------------------------------------------------------------------ *
 *  L8: Advanced -- Direct Sum under Resource Constraints
 * ------------------------------------------------------------------ */

/**
 * @brief Direct sum with bounded rounds.
 *
 * For r-round protocols: does restricting to r rounds affect
 * the direct sum property?
 *
 * Known: for r = 1 (one-way), D^1(f^n) = n * D^1(f) (exact equality).
 * For r > 1, the FKN sqrt loss reappears.
 *
 * @param D_r_f       r-round deterministic CC of f.
 * @param n           Number of copies.
 * @param rounds      Number of rounds allowed.
 * @return            Estimated r-round D(f^n).
 */
size_t dsa_bounded_round_direct_sum(size_t D_r_f, size_t n, size_t rounds);

/**
 * @brief Direct sum with bounded error (randomized).
 *
 * How does the error parameter epsilon scale under direct sum?
 * To achieve overall error <= eps for f^n, each copy needs
 * error <= eps/n (by union bound). This gives:
 *   R_{eps}(f^n) <= n * R_{eps/n}(f).
 *
 * @param R_eps_f     Randomized CC of f with error eps/n.
 * @param n           Number of copies.
 * @param eps         Target overall error.
 * @return            Upper bound on R_eps(f^n).
 */
size_t dsa_bounded_error_direct_sum(size_t R_eps_f, size_t n, double eps);

/* ------------------------------------------------------------------ *
 *  L9: Research Frontiers
 * ------------------------------------------------------------------ */

/**
 * @brief Direct sum for quantum communication complexity.
 *
 * Is Q(f^n) = Theta(n * Q(f))? Open in general.
 * Known: Q(f^n) >= Omega(n * sqrt(Q(f))) (extends FKN via
 * the quantum information complexity framework of Touchette 2015).
 *
 * @param Q_f         Quantum communication complexity of f.
 * @param n           Number of copies.
 * @return            Lower bound on Q(f^n).
 */
size_t dsa_quantum_direct_sum_lb(size_t Q_f, size_t n);

/**
 * @brief Strong direct sum conjecture status.
 *
 * Returns the best known exponent alpha such that
 * D(f^n) >= Omega(n^alpha * D(f)) for all f.
 *
 * Current state: alpha = 1/2 (FKN 1995).
 * Conjecture: alpha = 1 (open).
 *
 * @return The best known exponent (currently 0.5).
 */
double dsa_strong_direct_sum_best_exponent(void);

#ifdef __cplusplus
}
#endif

#endif /* DIRECT_SUM_APPLICATIONS_H */
