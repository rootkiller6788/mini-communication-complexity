/**
 * @file qcc_lower_bounds.h
 * @brief Quantum Communication — Lower Bound Methods
 *
 * Reference: Kremer (1995), Nayak (1999), Razborov (2002),
 *            Sherstov (2008), de Wolf (2002)
 *
 * Knowledge: L4 (Theorems), L8 (Advanced), L9 (Research Frontiers)
 *
 * Methods:
 *   Log-rank:   Q(f) >= (1/2)*log rank(M_f)
 *   Discrepancy: Q(f) >= (1/2)*log(1/disc(f))
 *   Pattern matrix: Q(F o g^n) = Theta(sqrt(deg_eps(F))*log rank(g))
 *   Holevo:      m qubits carry at most m bits
 */

#ifndef QCC_LOWER_BOUNDS_H
#define QCC_LOWER_BOUNDS_H

#include "qcc_core.h"
#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef uint8_t (*qcc_func_index_t)(size_t x, size_t y, void *ctx);

size_t qcc_lb_log_rank(const uint8_t *mat, size_t nrows, size_t ncols,
                        double epsilon);
double qcc_lb_discrepancy_uniform(qcc_func_index_t f,
                                   size_t nrows, size_t ncols, void *ctx);
size_t qcc_lb_discrepancy_bound(double discrepancy);
size_t qcc_lb_pattern_matrix_quantum(double deg_eps_F, size_t log_rank_g);
size_t qcc_approximate_degree(const uint8_t *truth_table, size_t n,
                               double epsilon);
double qcc_and_approx_degree(size_t n, double epsilon);
bool qcc_lb_holevo_check(size_t qubits_sent, double accessible_info);
double qcc_lb_quantum_information_complexity(
    const double *alice_dist, const double *bob_dist,
    qcc_density_matrix_t ***transcript_states,
    size_t nrows, size_t ncols);

#ifdef __cplusplus
}
#endif

/* Additional lower bound methods */
double qcc_lb_rectangle_bound_monochrome(const uint8_t *mat,
                                          size_t nrows, size_t ncols,
                                          double epsilon);
size_t qcc_known_complexity(int problem, size_t n, int model);
size_t qcc_eacc_cost_estimate(int problem, size_t n);

/* Quantum vs classical cost estimator */
typedef struct {
    double det_cost;
    double rand_cost;
    double quantum_cost;
    double advantage_ratio;
    const char *description;
} qcc_cost_estimate_t;

qcc_cost_estimate_t qcc_estimate_costs(int problem, size_t n);
void qcc_logrank_conjecture_bounds(size_t n, size_t *lower, size_t *upper);
double qcc_quantum_classical_ratio(int problem, size_t n);

void qcc_lb_summary_table(int problem, size_t n);

#endif /* QCC_LOWER_BOUNDS_H */
