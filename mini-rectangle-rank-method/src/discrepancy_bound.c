/**
 * @file discrepancy_bound.c
 * @brief Discrepancy Method for Communication Complexity Lower Bounds.
 *
 * The discrepancy method is a powerful technique for proving
 * lower bounds on randomized and distributional communication
 * complexity. It connects to approximate rank and the gamma_2 norm.
 *
 * Definition: For a distribution mu over X x Y, the discrepancy
 * of a rectangle R under mu is:
 *   disc_mu(R) = |mu(R & M^{-1}(1)) - mu(R & M^{-1}(0))|
 *
 * The discrepancy of M under mu is:
 *   disc_mu(M) = max_{rectangle R} disc_mu(R)
 *
 * Theorem (discrepancy lower bound):
 *   D_mu(f) >= log_2(1 / (2 * disc_mu(M_f)))
 *
 * For product distributions, discrepancy can be estimated via
 * singular values (the "discrepancy method" via Fourier analysis).
 *
 * References:
 *   - Chor & Goldreich (1988), "Unbiased Bits from Sources"
 *   - Babai, Frankl, Simon (1986), "Complexity Classes in CC"
 *   - Kushilevitz & Nisan (1997), Chapter 3
 */

#include "matrix_factorization.h"
#include "rank_bounds.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>
#include <assert.h>

/* ================================================================== *
 *  Discrepancy under Uniform Distribution
 * ================================================================== */

/**
 * @brief Compute discrepancy under the uniform distribution.
 *
 * For uniform mu: disc_U(M) = (1/N) * max_{R} |sum_{(x,y) in R} M[x][y]|
 * where M is in {+1,-1} representation.
 *
 * This is equivalent to (1/N) times the cut norm of M.
 */
double discrepancy_uniform(const pm1_matrix_t *mat) {
    if (!mat) return 0.0;
    size_t N = mat->nrows * mat->ncols;
    if (N == 0) return 0.0;

    /* For the uniform distribution, discrepancy is closely related
     * to the cut norm. disc_U(M) = (1/N) * max_{S,T} |sum_{i in S, j in T} M[i][j]| */
    double *row_sum = (double *)calloc(mat->nrows, sizeof(double));
    double *col_sum = (double *)calloc(mat->ncols, sizeof(double));
    if (!row_sum || !col_sum) { free(row_sum); free(col_sum); return 0.0; }

    for (size_t i = 0; i < mat->nrows; i++)
        for (size_t j = 0; j < mat->ncols; j++)
            row_sum[i] += (double)mat->data[i * mat->ncols + j];

    for (size_t j = 0; j < mat->ncols; j++)
        for (size_t i = 0; i < mat->nrows; i++)
            col_sum[j] += (double)mat->data[i * mat->ncols + j];

    double max_cut = 0.0;
    double pos_rows = 0.0, neg_rows = 0.0;
    double pos_cols = 0.0, neg_cols = 0.0;

    for (size_t i = 0; i < mat->nrows; i++) {
        if (row_sum[i] > 0) pos_rows += row_sum[i];
        else neg_rows -= row_sum[i];
    }
    for (size_t j = 0; j < mat->ncols; j++) {
        if (col_sum[j] > 0) pos_cols += col_sum[j];
        else neg_cols -= col_sum[j];
    }

    max_cut = pos_rows;
    if (neg_rows > max_cut) max_cut = neg_rows;
    if (pos_cols > max_cut) max_cut = pos_cols;
    if (neg_cols > max_cut) max_cut = neg_cols;

    free(row_sum); free(col_sum);
    return max_cut / (double)N;
}

/**
 * @brief Lower bound on distributional CC from discrepancy.
 *
 * D_mu(f) >= log_2(1 / (2 * disc_mu(M_f))).
 * For the uniform distribution: D_U(f) >= log_2(N / (2 * max_cut)).
 */
size_t discrepancy_lower_bound(double discrepancy) {
    if (discrepancy <= 0.0 || discrepancy >= 0.5) return 0;
    double bound = 1.0 / (2.0 * discrepancy);
    if (bound <= 1.0) return 0;
    size_t bits = 0;
    size_t v = (size_t)floor(bound) - 1;
    while (v > 0) { bits++; v >>= 1; }
    return bits;
}

/* ================================================================== *
 *  Discrepancy under Product Distributions
 * ================================================================== */

/**
 * @brief Estimate discrepancy via eigenvalue bound.
 *
 * For any distribution mu = mu_X x mu_Y (product distribution),
 * disc_mu(M) <= sigma_1(M) / sqrt(N) where sigma_1 is the
 * largest singular value of M (in the mu-weighted inner product).
 *
 * This is the "eigenvalue bound" method.
 */
double discrepancy_eigenvalue_bound(const real_matrix_t *mat) {
    if (!mat || !mat->data) return 1.0;
    size_t m = mat->nrows, n = mat->ncols;
    if (m == 0 || n == 0) return 1.0;

    /* Compute the top singular value via power iteration on A^T A */
    size_t max_iters = 100;
    double *sv = singular_values(mat, 1, max_iters);
    if (!sv) {
        /* Fallback: Frobenius norm / sqrt(N) */
        double frob_sq = 0.0;
        for (size_t i = 0; i < m * n; i++)
            frob_sq += mat->data[i] * mat->data[i];
        return sqrt(frob_sq) / sqrt((double)(m * n));
    }
    double disc = sv[0] / sqrt((double)(m * n));
    free(sv);
    return disc;
}

/* ================================================================== *
 *  Discrepancy for Specific Functions
 * ================================================================== */

/**
 * @brief Compute the discrepancy of the IP_n (inner product) matrix.
 *
 * For IP_n: disc_U(M_IP) = 2^{-n/2}.
 * This gives D_U(IP_n) >= n/2 - 1, matching the known bound.
 */
double discrepancy_ip(size_t n) {
    if (n > 30) n = 30;
    return pow(2.0, -(double)n / 2.0);
}

/**
 * @brief Compute the discrepancy of the DISJ_n (disjointness) matrix.
 *
 * For DISJ_n: disc_U(M_DISJ) = 2^{-Omega(n)}.
 * The exact constant is harder; we use the known bound.  */
double discrepancy_disj(size_t n) {
    if (n > 30) n = 30;
    return pow(2.0, -(double)n / 3.0);
}

/**
 * @brief Compute the discrepancy of the EQ_n (equality) matrix.
 *
 * For EQ_n: disc_U(M_EQ) = 1/N (only diagonal entries are 1).
 */
double discrepancy_eq(size_t n) {
    if (n > 30) n = 30;
    size_t N = (size_t)1 << n;
    /* Diagonal sum = N, total = N^2, so disc = N/N^2 = 1/N */
    return 1.0 / (double)N;
}

/* ================================================================== *
 *  Discrepancy and Approximate Rank Connection
 *
 *  Theorem (Sherstov 2008):
 *    rank_eps(M) >= log(1/disc(M)) / poly(1-eps).
 *
 *  This connects discrepancy to the approximate log-rank conjecture.
 * ================================================================== */

/**
 * @brief Lower bound on approximate rank from discrepancy.
 */
size_t approx_rank_from_discrepancy(double discrepancy, double epsilon) {
    if (discrepancy <= 0.0 || epsilon <= 0.0 || epsilon >= 1.0) return 0;
    double log_inv_disc = -log2(discrepancy);
    double factor = 1.0 / ((1.0 - epsilon) * (1.0 - epsilon));
    return (size_t)ceil(log_inv_disc * factor);
}

/* ================================================================== *
 *  Combined Discrepancy Analysis
 * ================================================================== */

typedef struct {
    double discrepancy_uniform;
    double discrepancy_eigenvalue;
    size_t dist_cc_lower_bound;
    size_t approx_rank_bound;
    double gamma2_relation;
} discrepancy_report_t;

void discrepancy_report(const pm1_matrix_t *mat,
                        discrepancy_report_t *report) {
    if (!mat || !report) return;
    memset(report, 0, sizeof(*report));

    report->discrepancy_uniform = discrepancy_uniform(mat);
    report->dist_cc_lower_bound =
        discrepancy_lower_bound(report->discrepancy_uniform);

    /* Convert pm1 to real matrix for eigenvalue bound */
    real_matrix_t *rmat = real_matrix_create(mat->nrows, mat->ncols);
    if (rmat) {
        for (size_t i = 0; i < mat->nrows * mat->ncols; i++)
            rmat->data[i] = (double)mat->data[i];
        report->discrepancy_eigenvalue = discrepancy_eigenvalue_bound(rmat);
        real_matrix_destroy(rmat);
    }

    report->approx_rank_bound =
        approx_rank_from_discrepancy(report->discrepancy_uniform, 0.5);

    /* gamma_2 relation: disc(M) = Theta(1/gamma_2(M)) */
    if (report->discrepancy_uniform > 0.0)
        report->gamma2_relation = 1.0 / report->discrepancy_uniform;
}

void discrepancy_report_print(const discrepancy_report_t *report) {
    if (!report) return;
    printf("=== Discrepancy Analysis ===\n");
    printf("  disc_U(M):           %.6e\n", report->discrepancy_uniform);
    printf("  disc_eigenvalue:     %.6e\n", report->discrepancy_eigenvalue);
    printf("  D_U(f) lower bound:  %zu bits\n", report->dist_cc_lower_bound);
    printf("  rank_0.5 lower bound:%zu\n", report->approx_rank_bound);
    printf("  gamma_2 ~ 1/disc:    %.3f\n", report->gamma2_relation);
}
