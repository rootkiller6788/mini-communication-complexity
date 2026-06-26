/**
 * @file discrepancy.h
 * @brief Discrepancy Method for Communication Complexity Lower Bounds
 *
 * Reference: Chor & Goldreich (1988), Babai, Frankl, Simon (1986),
 *            Razborov (1990), Sherstov (2008), Linial & Shraibman (2007).
 *
 * The discrepancy of a function f under distribution mu is defined as:
 *   disc_mu(f) = max_{rectangle R} |mu(R cap f^{-1}(1)) - mu(R cap f^{-1}(0))|
 *
 * For the sign matrix M[x][y] = (-1)^{f(x,y)}:
 *   disc_mu(M) = max_R | sum_{(x,y) in R} mu(x,y) * M[x][y] |
 *
 * Theorem (Chor-Goldreich 1988):
 *   R_eps^{pub}(f) >= log_2((1 - 2*eps) / disc(M_f)) - 1
 *
 * The discrepancy method is one of the most powerful tools for proving
 * randomized communication lower bounds:
 *   - R_pub(DISJ) = Omega(n)    (Kalyanasundaram & Schnitger 1987)
 *   - R_pub(IP)   = Omega(n)    (Chor & Goldreich 1988)
 *   - Pattern Matrix Method     (Sherstov 2008)
 *   - gamma_2 norm connection   (Linial & Shraibman 2007)
 */

#ifndef DISCREPANCY_H
#define DISCREPANCY_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================== *
 *  L1: Core Type Definitions
 * ================================================================== */

/**
 * A +/-1 communication matrix M in {+1, -1}^{rows x cols}.
 * For a Boolean function f: X x Y -> {0,1}, M[x][y] = (-1)^{f(x,y)}.
 */
typedef struct {
    size_t nrows, ncols;
    int8_t *data;  /**< row-major, entries in {+1, -1} */
} disc_matrix_t;

/**
 * A probability distribution mu over the cells X x Y.
 * Entries are non-negative and sum to 1 (or <= 1 for sub-distributions).
 */
typedef struct {
    size_t nrows, ncols;
    double *probs;  /**< row-major, non-negative */
} disc_distribution_t;

/**
 * A combinatorial rectangle R = A x B where A subset X, B subset Y.
 * This is the fundamental geometric object in communication complexity.
 */
typedef struct {
    size_t *row_set;  /**< indices of rows in A */
    size_t nrows;     /**< |A| */
    size_t *col_set;  /**< indices of columns in B */
    size_t ncols;     /**< |B| */
} disc_rectangle_t;

/**
 * Result bundle from a discrepancy computation:
 * the value, the witnessing distribution, and the max-deviation rectangle.
 */
typedef struct {
    double disc;              /**< discrepancy value */
    disc_distribution_t *mu;  /**< distribution achieving the value */
    disc_rectangle_t *rect;   /**< max-deviation rectangle */
} disc_result_t;

/* ================================================================== *
 *  L1-L2: Constructors, Destructors, Accessors
 * ================================================================== */

disc_matrix_t *disc_matrix_create(size_t nrows, size_t ncols);
void disc_matrix_destroy(disc_matrix_t *mat);
void disc_matrix_set(disc_matrix_t *mat, size_t row, size_t col, int8_t val);
int8_t disc_matrix_get(const disc_matrix_t *mat, size_t row, size_t col);
void disc_matrix_fill(disc_matrix_t *mat, int8_t val);
disc_matrix_t *disc_matrix_submatrix(const disc_matrix_t *mat,
                                      size_t r_start, size_t r_end,
                                      size_t c_start, size_t c_end);
disc_matrix_t *disc_matrix_copy(const disc_matrix_t *mat);
disc_matrix_t *disc_matrix_hadamard_product(const disc_matrix_t *a,
                                              const disc_matrix_t *b);

disc_distribution_t *disc_dist_create(size_t nrows, size_t ncols);
void disc_dist_destroy(disc_distribution_t *dist);
void disc_dist_uniform(disc_distribution_t *dist);
void disc_dist_product(disc_distribution_t *dist,
                        const double *row_marginals,
                        const double *col_marginals);
bool disc_dist_normalize(disc_distribution_t *dist);
double disc_dist_entropy(const disc_distribution_t *dist);
double disc_dist_tv_distance(const disc_distribution_t *d1,
                              const disc_distribution_t *d2);

disc_rectangle_t *disc_rect_create(size_t nrows, size_t ncols);
void disc_rect_destroy(disc_rectangle_t *rect);
bool disc_rect_contains(const disc_rectangle_t *rect, size_t row, size_t col);
size_t disc_rect_size(const disc_rectangle_t *rect);
double disc_rect_density(const disc_matrix_t *mat, const disc_rectangle_t *rect);

/* ================================================================== *
 *  L3: Discrepancy Computation
 * ================================================================== */

/**
 * @brief Discrepancy of a rectangle R under distribution mu:
 *   disc_mu(R) = | sum_{(x,y) in R} mu(x,y) * M[x][y] | / mu(R)
 *
 * Uses the weighted sum normalized by the rectangle's total probability mass.
 */
double disc_rect(const disc_matrix_t *mat, const disc_rectangle_t *rect,
                 const disc_distribution_t *dist);

/**
 * @brief Unnormalized discrepancy: disc_mu'(R) = |sum_R mu(x,y) * M[x][y]|
 *
 * Without normalization. Useful for comparing rectangles of different sizes.
 */
double disc_rect_unnormalized(const disc_matrix_t *mat,
                               const disc_rectangle_t *rect,
                               const disc_distribution_t *dist);

/**
 * @brief Matrix discrepancy under mu: disc_mu(M) = max_R disc_mu(R).
 *
 * Searches over contiguous rectangles to approximate the maximum.
 * @param max_rects  Limit on number of rectangles to examine.
 */
double disc_matrix(const disc_matrix_t *mat, const disc_distribution_t *dist,
                   size_t max_rects);

/**
 * @brief Optimal discrepancy: disc(M) = min_mu disc_mu(M).
 *
 * By Yao's minimax principle, the best distribution gives the strongest bound.
 * Searches over candidate distributions (uniform + diagonal-heavy variants).
 */
double disc_optimal(const disc_matrix_t *mat, size_t num_dists);

/**
 * @brief Marginal discrepancy: max row or column deviation.
 * Always <= disc(M) and provides a quick lower bound.
 */
double disc_row_discrepancy(const disc_matrix_t *mat,
                             const disc_distribution_t *dist, size_t row);
double disc_col_discrepancy(const disc_matrix_t *mat,
                             const disc_distribution_t *dist, size_t col);
double disc_max_marginal(const disc_matrix_t *mat, const disc_distribution_t *dist);

/* ================================================================== *
 *  L4: Discrepancy Lower Bounds on Communication Complexity
 * ================================================================== */

/**
 * @brief Chor-Goldreich discrepancy bound:
 *   R_eps^{pub}(f) >= log_2((1 - 2*eps) / disc(M_f))
 *
 * @param mat      The +/-1 sign matrix
 * @param epsilon  Error probability (e.g., 0.333)
 * @return Lower bound on R_eps^{pub}(f) in bits
 */
size_t disc_lower_bound(const disc_matrix_t *mat, double epsilon);

/**
 * @brief Rank-based lower bound on deterministic CC:
 *   D(f) >= log_2(rank(M_f))
 *
 * Included as complementary to the discrepancy method.
 */
size_t disc_rank_lower_bound(const disc_matrix_t *mat);

/**
 * @brief Forster margin bound: R_pub(f) >= log_2(1 / margin(M_f)).
 *
 * The margin of a sign matrix relates to discrepancy and sign-rank.
 */
double disc_margin_bound(const disc_matrix_t *mat);

/**
 * @brief Best discrepancy lower bound: combines disc, determinant, herdisc.
 */
size_t disc_best_lower_bound(const disc_matrix_t *mat, double epsilon);

/**
 * @brief Full analysis returning which method gave the strongest bound.
 */
size_t disc_cc_lower_bound(const disc_matrix_t *mat, double epsilon,
                            size_t *lb, int *method);

/* ================================================================== *
 *  L4: Canonical Discrepancy Values
 * ================================================================== */

/**
 * @brief DISJ_n discrepancy: disc <= 2^{-Omega(n)}.
 *
 * Kalyanasundaram & Schnitger (1987). Gives R_pub(DISJ) = Omega(n).
 */
double disc_disj(size_t n);

/**
 * @brief IP_n discrepancy: disc = 2^{-n/2} (Hadamard property).
 *
 * Chor & Goldreich (1988). Gives D(IP) >= n/2, R_pub(IP) = Omega(n).
 */
double disc_ip2(size_t n);

/**
 * @brief GT_n discrepancy: disc = Theta(1/sqrt(2^n)).
 *
 * Gives R_pub(GT) = Theta(log n), which is tight!
 * A celebrated application of the discrepancy method.
 */
double disc_gt(size_t n);

/**
 * @brief EQ_n discrepancy: disc ~ 2^{-n} for the identity matrix.
 *
 * But R_pub(EQ) = O(1) with public coins — classic failure of the method.
 */
double disc_eq(size_t n);

/* ================================================================== *
 *  L5: Pattern Matrix and Lifting
 * ================================================================== */

/**
 * @brief Pattern matrix discrepancy (Sherstov 2008):
 *   disc(F comp g^n) <= disc(g)^{Omega(n / approxdeg(F))}
 *
 * @param base_discrepancy  disc(g) of the inner gadget
 * @param n                 number of gadget copies
 * @param approx_degree     approximate degree of outer function F
 */
double disc_pattern_matrix(double base_discrepancy, size_t n,
                            size_t approx_degree);

/**
 * @brief Discrepancy of AND composed with DISJ gadget.
 */
double disc_and_disj(size_t n);

/* ================================================================== *
 *  L6: Hereditary Discrepancy and Determinant Bound
 * ================================================================== */

/**
 * @brief Hereditary discrepancy: max over all submatrices.
 *
 * herdisc(M) >= disc(M). More robust and relates to randomized CC.
 */
double herdisc(const disc_matrix_t *mat, size_t num_subsamples);

/**
 * @brief Exact herdisc for small matrices via enumeration.
 */
double herdisc_exact(const disc_matrix_t *mat);

/**
 * @brief Determinant lower bound (Lovasz-Spencer-Vesztergombi 1986):
 *   disc(M) >= 2^{-n} * max_k |det(M_k)|^{1/k}
 *
 * @param mat  The sign matrix
 * @return Lower bound on discrepancy via determinants
 */
double disc_determinant_bound(const disc_matrix_t *mat);

/**
 * @brief Compute determinant of a double matrix (Gaussian elimination).
 */
double disc_determinant(const double *data, size_t n);

/* ================================================================== *
 *  L7-L8: Advanced — L2 Discrepancy and gamma_2
 * ================================================================== */

/**
 * @brief L2 discrepancy: sqrt of sum of squared rectangle discrepancies.
 *
 * L2 disc is smoother and relates to singular values.
 */
double disc_l2_discrepancy(const disc_matrix_t *mat, const disc_distribution_t *dist);

/**
 * @brief gamma_2 norm lower bound on discrepancy.
 *
 * gamma_2(M) is an SDP relaxation. disc(M) <= gamma_2(M) / sqrt(N).
 * So 1/gamma_2 also gives a randomized CC lower bound.
 */
double disc_gamma2_norm(const disc_matrix_t *mat);

#ifdef __cplusplus
}
#endif

#endif /* DISCREPANCY_H */
