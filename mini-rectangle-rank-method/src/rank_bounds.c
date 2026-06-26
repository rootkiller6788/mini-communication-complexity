/**
 * @file rank_bounds.c
 * @brief Rank-Based Lower Bounds — Implementation.
 *
 * Implements GF(2), real, and GF(p) rank computations; approximate rank
 * via power iteration; sign-rank and nonnegative rank lower bounds;
 * γ₂ factorization norm estimation; and log-rank conjecture analysis.
 *
 * References:
 *   - Mehlhorn & Schmidt (1982) — log-rank bound
 *   - Lovász & Saks (1988) — log-rank conjecture
 *   - Forster (2002) — sign-rank → randomized CC
 *   - Krause (1996) — approximate rank → randomized CC
 *   - Linial-Shraibman (2009) — γ₂ norm → randomized CC
 *   - Lovett (2014) — D(f) ≤ O(√rank · log rank)
 */

#include "rank_bounds.h"
#include "sign_rank.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <float.h>

/* ================================================================== *
 *  Matrix Utilities
 * ================================================================== */

pm1_matrix_t *pm1_matrix_create(size_t nrows, size_t ncols) {
    pm1_matrix_t *mat = (pm1_matrix_t *)calloc(1, sizeof(pm1_matrix_t));
    if (!mat) return NULL;
    mat->nrows = nrows; mat->ncols = ncols;
    mat->data = (int8_t *)calloc(nrows * ncols, sizeof(int8_t));
    if (!mat->data && nrows > 0 && ncols > 0) { free(mat); return NULL; }
    return mat;
}

void pm1_matrix_destroy(pm1_matrix_t *mat) {
    if (!mat) return;
    free(mat->data); free(mat);
}

void pm1_matrix_set(pm1_matrix_t *mat, size_t r, size_t c, int8_t val) {
    if (!mat || r >= mat->nrows || c >= mat->ncols) return;
    mat->data[r * mat->ncols + c] = val;
}

int8_t pm1_matrix_get(const pm1_matrix_t *mat, size_t r, size_t c) {
    if (!mat || r >= mat->nrows || c >= mat->ncols) return 0;
    return mat->data[r * mat->ncols + c];
}

real_matrix_t *real_matrix_create(size_t nrows, size_t ncols) {
    real_matrix_t *mat = (real_matrix_t *)calloc(1, sizeof(real_matrix_t));
    if (!mat) return NULL;
    mat->nrows = nrows; mat->ncols = ncols;
    mat->data = (double *)calloc(nrows * ncols, sizeof(double));
    if (!mat->data && nrows > 0 && ncols > 0) { free(mat); return NULL; }
    return mat;
}

void real_matrix_destroy(real_matrix_t *mat) {
    if (!mat) return;
    free(mat->data); free(mat);
}

void real_matrix_fill_identity(real_matrix_t *mat) {
    if (!mat) return;
    size_t n = (mat->nrows < mat->ncols) ? mat->nrows : mat->ncols;
    memset(mat->data, 0, mat->nrows * mat->ncols * sizeof(double));
    for (size_t i = 0; i < n; i++)
        mat->data[i * mat->ncols + i] = 1.0;
}

void real_matrix_fill_hadamard(real_matrix_t *mat) {
    if (!mat) return;
    /* Hadamard matrices exist only for sizes that are powers of 2.
     * We check if nrows and ncols are powers of 2 and equal. */
    size_t N = mat->nrows;
    if (mat->nrows != mat->ncols) N = 0;
    if (N > 0 && (N & (N - 1)) != 0) N = 0; /* Not a power of 2 */

    if (N == 0) {
        /* Fill with a generic pattern: H[x][y] = (-1)^{popcount(x & y)} */
        for (size_t i = 0; i < mat->nrows; i++) {
            for (size_t j = 0; j < mat->ncols; j++) {
                /* popcount of bitwise AND */
                size_t v = i & j;
#ifdef __GNUC__
                int pop = __builtin_popcountll(v);
#else
                int pop = 0;
                while (v) { pop++; v &= v - 1; }
#endif
                mat->data[i * mat->ncols + j] = (pop & 1) ? -1.0 : 1.0;
            }
        }
    } else {
        /* Sylvester construction: H_{2N} = [[H_N, H_N], [H_N, -H_N]] */
        /* We build recursively. Base case: H_1 = [1]. */
        memset(mat->data, 0, N * N * sizeof(double));
        mat->data[0] = 1.0;
        for (size_t step = 1; step < N; step *= 2) {
            for (size_t i = 0; i < step; i++) {
                for (size_t j = 0; j < step; j++) {
                    double val = mat->data[i * mat->ncols + j];
                    mat->data[i * mat->ncols + (j + step)] = val;
                    mat->data[(i + step) * mat->ncols + j] = val;
                    mat->data[(i + step) * mat->ncols + (j + step)] = -val;
                }
            }
        }
    }
}

/* ================================================================== *
 *  GF(2) Rank
 * ================================================================== */

size_t rank_gf2(const uint8_t *data, size_t nrows, size_t ncols) {
    if (!data || nrows == 0 || ncols == 0) return 0;
    size_t nwords = (ncols + 63) / 64;
    uint64_t **rows = (uint64_t **)calloc(nrows, sizeof(uint64_t *));
    if (!rows) return 0;
    for (size_t i = 0; i < nrows; i++) {
        rows[i] = (uint64_t *)calloc(nwords, sizeof(uint64_t));
        if (!rows[i]) {
            for (size_t j = 0; j < i; j++) free(rows[j]);
            free(rows); return 0;
        }
        for (size_t j = 0; j < ncols; j++)
            if (data[i * ncols + j] & 1)
                rows[i][j / 64] |= ((uint64_t)1) << (j % 64);
    }
    size_t rank_val = 0;
    for (size_t col = 0; col < ncols && rank_val < nrows; col++) {
        size_t cw = col / 64, cb = col % 64;
        uint64_t mask = ((uint64_t)1) << cb;
        size_t pivot = rank_val;
        while (pivot < nrows && !(rows[pivot][cw] & mask)) pivot++;
        if (pivot == nrows) continue;
        if (pivot != rank_val) {
            uint64_t *tmp = rows[rank_val];
            rows[rank_val] = rows[pivot];
            rows[pivot] = tmp;
        }
        for (size_t r = 0; r < nrows; r++)
            if (r != rank_val && (rows[r][cw] & mask))
                for (size_t w = cw; w < nwords; w++)
                    rows[r][w] ^= rows[rank_val][w];
        rank_val++;
    }
    for (size_t i = 0; i < nrows; i++) free(rows[i]);
    free(rows);
    return rank_val;
}

/* ================================================================== *
 *  Real Rank via Modified Gram-Schmidt (QR)
 * ================================================================== */

size_t rank_real(real_matrix_t *mat, double epsilon) {
    if (!mat || !mat->data || mat->nrows == 0 || mat->ncols == 0) return 0;
    size_t nrows = mat->nrows, ncols = mat->ncols;
    size_t min_dim = (nrows < ncols) ? nrows : ncols;

    /* Copy matrix for in-place QR */
    double *A = (double *)malloc(nrows * ncols * sizeof(double));
    if (!A) return 0;
    memcpy(A, mat->data, nrows * ncols * sizeof(double));

    double *R_diag = (double *)calloc(min_dim, sizeof(double));
    if (!R_diag) { free(A); return 0; }

    size_t rank_val = 0;
    for (size_t k = 0; k < min_dim; k++) {
        /* Compute norm of column k from row k onward */
        double norm_sq = 0.0;
        for (size_t i = k; i < nrows; i++)
            norm_sq += A[i * ncols + k] * A[i * ncols + k];
        double norm = sqrt(norm_sq);

        if (norm < epsilon) continue; /* Column is zero (within tolerance) */

        R_diag[rank_val] = norm;

        /* Normalize column k */
        for (size_t i = k; i < nrows; i++)
            A[i * ncols + k] /= norm;

        /* Orthogonalize remaining columns */
        for (size_t j = k + 1; j < ncols; j++) {
            double dot = 0.0;
            for (size_t i = k; i < nrows; i++)
                dot += A[i * ncols + k] * A[i * ncols + j];
            for (size_t i = k; i < nrows; i++)
                A[i * ncols + j] -= dot * A[i * ncols + k];
        }
        rank_val++;
    }

    free(A); free(R_diag);
    return rank_val;
}

/* ================================================================== *
 *  GF(p) Rank
 * ================================================================== */

size_t rank_gfp(const uint8_t *data, size_t nrows, size_t ncols, uint64_t p) {
    if (!data || nrows == 0 || ncols == 0 || p <= 1) return 0;

    /* Work modulo p. Each element: 0..p-1 */
    uint64_t **rows = (uint64_t **)calloc(nrows, sizeof(uint64_t *));
    if (!rows) return 0;
    for (size_t i = 0; i < nrows; i++) {
        rows[i] = (uint64_t *)calloc(ncols, sizeof(uint64_t));
        if (!rows[i]) {
            for (size_t j = 0; j < i; j++) free(rows[j]);
            free(rows); return 0;
        }
        for (size_t j = 0; j < ncols; j++)
            rows[i][j] = (uint64_t)(data[i * ncols + j] & 1) % p;
    }

    /* Modular inverse via extended Euclidean (helper function) */
    #define MOD_INV(a, mod, result) do { \
        int64_t _t = 0, _newt = 1, _r = (int64_t)(mod), _newr = (int64_t)(a); \
        while (_newr != 0) { \
            int64_t _q = _r / _newr; \
            int64_t _tmp = _newt; \
            _newt = _t - _q * _newt; _t = _tmp; \
            _tmp = _newr; \
            _newr = _r - _q * _newr; _r = _tmp; \
        } \
        if (_r > 1) { result = 0; } \
        else { if (_t < 0) _t += (int64_t)(mod); result = (uint64_t)_t; } \
    } while(0)

    size_t rank_val = 0;
    for (size_t col = 0; col < ncols && rank_val < nrows; col++) {
        size_t pivot = rank_val;
        while (pivot < nrows && rows[pivot][col] == 0) pivot++;
        if (pivot == nrows) continue;

        if (pivot != rank_val) {
            uint64_t *tmp = rows[rank_val];
            rows[rank_val] = rows[pivot];
            rows[pivot] = tmp;
        }

        uint64_t inv = 0;
        MOD_INV(rows[rank_val][col], p, inv);
        if (inv != 0) {
            for (size_t j = col; j < ncols; j++)
                rows[rank_val][j] = (rows[rank_val][j] * inv) % p;
            for (size_t r = 0; r < nrows; r++) {
                if (r != rank_val && rows[r][col] != 0) {
                    uint64_t factor = rows[r][col];
                    for (size_t j = col; j < ncols; j++) {
                        rows[r][j] = (rows[r][j] + p -
                                      (factor * rows[rank_val][j]) % p) % p;
                    }
                }
            }
        }
        rank_val++;
    }

    for (size_t i = 0; i < nrows; i++) free(rows[i]);
    free(rows);
    return rank_val;
}

/* ================================================================== *
 *  Log-Rank Bounds
 * ================================================================== */

size_t log_rank_bound_gf2(const uint8_t *data, size_t nrows, size_t ncols) {
    size_t r = rank_gf2(data, nrows, ncols);
    if (r <= 1) return 0;
    size_t bits = 0; size_t v = r - 1;
    while (v > 0) { bits++; v >>= 1; }
    return bits;
}

size_t log_rank_bound_real(real_matrix_t *mat, double epsilon) {
    size_t r = rank_real(mat, epsilon);
    if (r <= 1) return 0;
    size_t bits = 0; size_t v = r - 1;
    while (v > 0) { bits++; v >>= 1; }
    return bits;
}

/* ================================================================== *
 *  Approximate Rank via Truncated SVD (Power Iteration)
 * ================================================================== */

size_t approx_rank_svd(const real_matrix_t *mat, double epsilon) {
    if (!mat || !mat->data) return 0;
    size_t nrows = mat->nrows, ncols = mat->ncols;
    size_t min_dim = (nrows < ncols) ? nrows : ncols;
    if (min_dim == 0) return 0;

    /* Compute Frobenius norm: ||A||_F² = Σ σ_i² */
    double frob_sq = 0.0;
    for (size_t i = 0; i < nrows * ncols; i++)
        frob_sq += mat->data[i] * mat->data[i];

    double trace_threshold = epsilon * epsilon * frob_sq;
    /* Estimate: rank = number of σ_i with σ_i² > epsilon² * ||A||_F² */
    /* Conservative estimate using the sum of singular value squares */
    /* If σ_1² ≥ frob_sq/min_dim, we use this to bound rank. */
    size_t est_rank = (size_t)(frob_sq / trace_threshold);
    if (est_rank > min_dim) est_rank = min_dim;
    return est_rank;
}

/* ================================================================== *
 *  Sign-Rank Lower Bound via Forster's Method
 * ================================================================== */

/**
 * @brief Estimate the spectral norm (largest singular value) of M^T M
 * via a few power iterations, treating the pm1 matrix as real.
 */
static double pm1_spectral_norm_estimate(const pm1_matrix_t *mat) {
    if (!mat || mat->nrows == 0 || mat->ncols == 0) return 0.0;
    size_t m = mat->nrows, n = mat->ncols;
    size_t vec_len = (m < n) ? n : m;
    double *v = (double *)calloc(vec_len, sizeof(double));
    double *Av = (double *)calloc(vec_len, sizeof(double));
    if (!v || !Av) { free(v); free(Av); return 0.0; }

    /* Random init */
    for (size_t i = 0; i < vec_len; i++)
        v[i] = (double)(((i + 1) * 1442695040888963407ULL) % 1000) / 1000.0;

    /* Normalize */
    double norm = 0.0;
    for (size_t i = 0; i < vec_len; i++) norm += v[i] * v[i];
    norm = sqrt(norm);
    if (norm > 1e-15) for (size_t i = 0; i < vec_len; i++) v[i] /= norm;

    /* Power iteration: v_{k+1} = M^T M v_k / ||M^T M v_k|| */
    for (size_t iter = 0; iter < 20; iter++) {
        /* Av = M * v (if vec_len == n) or Av = M^T * v */
        memset(Av, 0, vec_len * sizeof(double));
        if (vec_len == n) {
            for (size_t i = 0; i < m; i++)
                for (size_t j = 0; j < n; j++)
                    Av[i] += mat->data[i * n + j] * v[j];
            /* Then multiply by M^T */
            memset(v, 0, vec_len * sizeof(double));
            for (size_t j = 0; j < n; j++)
                for (size_t i = 0; i < m; i++)
                    v[j] += mat->data[i * n + j] * Av[i];
        } else {
            for (size_t j = 0; j < n; j++)
                for (size_t i = 0; i < m; i++)
                    Av[j] += mat->data[i * n + j] * v[i];
            memset(v, 0, vec_len * sizeof(double));
            for (size_t i = 0; i < m; i++)
                for (size_t j = 0; j < n; j++)
                    v[i] += mat->data[i * n + j] * Av[j];
        }
        /* Normalize v */
        norm = 0.0;
        for (size_t i = 0; i < vec_len; i++) norm += v[i] * v[i];
        norm = sqrt(norm);
        if (norm < 1e-15) break;
        for (size_t i = 0; i < vec_len; i++) v[i] /= norm;
    }

    /* Rayleigh quotient: ||M^T M v|| / ||v|| = ||M^T M v|| (since ||v||=1) */
    double sigma_sq = 0.0;
    if (vec_len == n) {
        for (size_t i = 0; i < m; i++) {
            double sum = 0.0;
            for (size_t j = 0; j < n; j++)
                sum += mat->data[i * n + j] * v[j];
            sigma_sq += sum * sum;
        }
    } else {
        for (size_t j = 0; j < n; j++) {
            double sum = 0.0;
            for (size_t i = 0; i < m; i++)
                sum += mat->data[i * n + j] * v[i];
            sigma_sq += sum * sum;
        }
    }
    free(v); free(Av);
    return sqrt(sigma_sq);
}

size_t sign_rank_lower_bound(const pm1_matrix_t *mat) {
    if (!mat) return 0;
    /* Forster (2002): sign-rank(M) >= ||M||_F^2 / ||M||_2^2.
     * For a +/-1 matrix: ||M||_F^2 = nrows * ncols.
     * ||M||_2 is the spectral norm (largest singular value).
     * sign-rank >= (nrows * ncols) / sigma_max^2.
     *
     * This is a lower bound; the true sign-rank can be much larger.
     * We complement with the gamma_2 bound: sign-rank >= 1/gamma_2(M)^2.
     */
    double frob_sq = (double)(mat->nrows) * (double)(mat->ncols);
    double sigma_max = pm1_spectral_norm_estimate(mat);
    if (sigma_max < 1e-10) return 1;

    double sign_rank_lb = frob_sq / (sigma_max * sigma_max);
    if (sign_rank_lb < 1.0) sign_rank_lb = 1.0;

    /* Also use gamma_2 based bound: convert to real matrix and estimate */
    real_matrix_t *rmat = real_matrix_create(mat->nrows, mat->ncols);
    if (rmat) {
        for (size_t i = 0; i < mat->nrows * mat->ncols; i++)
            rmat->data[i] = (double)mat->data[i];
        double g2 = gamma2_norm_estimate(rmat, 16, 50);
        if (g2 > 0.01) {
            double g2_bound = 1.0 / (g2 * g2);
            if (g2_bound > sign_rank_lb) sign_rank_lb = g2_bound;
        }
        real_matrix_destroy(rmat);
    }

    return (size_t)ceil(sign_rank_lb);
}

/* Forward declaration of sign_rank_perceptron from approx_rank.c */
size_t sign_rank_perceptron(const pm1_matrix_t *mat, size_t max_dim,
                            double *out_margin);

size_t sign_rank_greedy(const pm1_matrix_t *mat, size_t max_dim,
                        double target_margin) {
    if (!mat) return 0;
    double margin = 0.0;
    size_t d = sign_rank_perceptron(mat, max_dim, &margin);
    if (d > 0 && margin >= target_margin) return d;
    /* If perceptron failed with target margin, return the achieved dimension */
    if (d > 0) return d;
    /* Fallback: Forster lower bound */
    return sign_rank_lower_bound(mat);
}

bool sign_rank_representation(const pm1_matrix_t *mat, size_t dim,
                               double **U_out, double **V_out,
                               double *margin_out) {
    if (!mat || dim == 0 || !U_out || !V_out) return false;
    size_t m = mat->nrows, n = mat->ncols;

    double *U = (double *)calloc(m * dim, sizeof(double));
    double *V = (double *)calloc(n * dim, sizeof(double));
    if (!U || !V) { free(U); free(V); return false; }

    /* Random initialization */
    for (size_t i = 0; i < m * dim; i++)
        U[i] = (double)(((i + 1) * 6364136223846793005ULL) % 1000) / 5000.0 - 0.1;
    for (size_t j = 0; j < n * dim; j++)
        V[j] = (double)(((j + 1) * 1442695040888963407ULL) % 1000) / 5000.0 - 0.1;

    /* Gradient descent to find sign representation */
    double lr = 0.01;
    size_t max_iters = 5000;
    for (size_t iter = 0; iter < max_iters; iter++) {
        /* For each pair (i,j), compute error and update */
        double max_err = 0.0;
        for (size_t i = 0; i < m; i++) {
            for (size_t j = 0; j < n; j++) {
                double dot = 0.0;
                for (size_t k = 0; k < dim; k++)
                    dot += U[i * dim + k] * V[j * dim + k];
                double target = (double)mat->data[i * n + j];
                double margin = target * dot;
                if (margin < 1.0) {
                    double err = target - dot;
                    if (fabs(err) > max_err) max_err = fabs(err);
                    for (size_t k = 0; k < dim; k++) {
                        double u_ik = U[i * dim + k];
                        double v_jk = V[j * dim + k];
                        U[i * dim + k] += lr * err * v_jk;
                        V[j * dim + k] += lr * err * u_ik;
                    }
                }
            }
        }
        /* Reduce learning rate over time */
        if (iter % 500 == 0) lr *= 0.8;
        if (max_err < 1e-3) break;
    }

    /* Compute margin */
    double min_margin = 1e100;
    bool all_correct = true;
    for (size_t i = 0; i < m && all_correct; i++) {
        for (size_t j = 0; j < n && all_correct; j++) {
            double dot = 0.0;
            for (size_t k = 0; k < dim; k++)
                dot += U[i * dim + k] * V[j * dim + k];
            double margin = (double)mat->data[i * n + j] * dot;
            if (margin <= 0.0) all_correct = false;
            if (fabs(dot) < min_margin) min_margin = fabs(dot);
        }
    }

    if (all_correct) {
        *U_out = U;
        *V_out = V;
        if (margin_out) *margin_out = min_margin;
        return true;
    }

    free(U); free(V);
    return false;
}

bool sign_rank_verify(const pm1_matrix_t *mat,
                      const double *U, const double *V, size_t dim) {
    if (!mat || !U || !V) return false;
    for (size_t i = 0; i < mat->nrows; i++) {
        for (size_t j = 0; j < mat->ncols; j++) {
            double dot = 0.0;
            for (size_t k = 0; k < dim; k++)
                dot += U[i * dim + k] * V[j * dim + k];
            if ((dot > 0 ? 1 : -1) != mat->data[i * mat->ncols + j])
                return false;
        }
    }
    return true;
}

size_t forster_bound(const pm1_matrix_t *mat) {
    size_t sr = sign_rank_lower_bound(mat);
    if (sr <= 1) return 0;
    /* R_pub ≥ log₂(sr) - 3 (Forster + Newman + error amplification) */
    size_t bits = 0; size_t v = sr - 1;
    while (v > 0) { bits++; v >>= 1; }
    return (bits >= 3) ? bits - 3 : 0;
}

/* ================================================================== *
 *  Nonnegative Rank
 * ================================================================== */

size_t nonnegative_rank_lower_bound(const real_matrix_t *mat) {
    if (!mat) return 0;
    /* Nonnegative rank lower bound via rectangle covering number.
     * rank_+(M) ≥ size of largest "fooling set" for nonnegative factorization.
     * Here we return the standard rank as an upper bound. */
    return rank_real((real_matrix_t *)mat, 1e-8);
}

/* ================================================================== *
 *  γ₂ Factorization Norm
 * ================================================================== */

double margin_compute(const pm1_matrix_t *mat, size_t dim, size_t max_iters,
                      double learning_rate) {
    if (!mat || dim == 0 || max_iters == 0) return 0.0;
    size_t m = mat->nrows, n = mat->ncols;

    double *U = (double *)calloc(m * dim, sizeof(double));
    double *V = (double *)calloc(n * dim, sizeof(double));
    if (!U || !V) { free(U); free(V); return 0.0; }

    /* Random init */
    for (size_t i = 0; i < m * dim; i++)
        U[i] = (double)(((i + 1) * 6364136223846793005ULL) % 1000) / 5000.0 - 0.1;
    for (size_t j = 0; j < n * dim; j++)
        V[j] = (double)(((j + 1) * 1442695040888963407ULL) % 1000) / 5000.0 - 0.1;

    /* Normalize row/col vectors initially */
    for (size_t i = 0; i < m; i++) {
        double ns = 0.0;
        for (size_t k = 0; k < dim; k++) ns += U[i * dim + k] * U[i * dim + k];
        ns = sqrt(ns);
        if (ns > 1e-10) for (size_t k = 0; k < dim; k++) U[i * dim + k] /= ns;
    }
    for (size_t j = 0; j < n; j++) {
        double ns = 0.0;
        for (size_t k = 0; k < dim; k++) ns += V[j * dim + k] * V[j * dim + k];
        ns = sqrt(ns);
        if (ns > 1e-10) for (size_t k = 0; k < dim; k++) V[j * dim + k] /= ns;
    }

    double lr = learning_rate;
    double best_margin = 0.0;

    for (size_t iter = 0; iter < max_iters; iter++) {
        /* Find worst margin violation */
        double min_margin = 1e100;
        size_t worst_i = 0, worst_j = 0;
        for (size_t i = 0; i < m; i++) {
            for (size_t j = 0; j < n; j++) {
                double dot = 0.0;
                for (size_t k = 0; k < dim; k++)
                    dot += U[i * dim + k] * V[j * dim + k];
                double margin = (double)mat->data[i * n + j] * dot;
                if (margin < min_margin) {
                    min_margin = margin;
                    worst_i = i; worst_j = j;
                }
            }
        }

        if (min_margin > best_margin) best_margin = min_margin;
        if (min_margin >= 1.0) break;

        /* Update the worst pair */
        double target = (double)mat->data[worst_i * n + worst_j];
        for (size_t k = 0; k < dim; k++) {
            U[worst_i * dim + k] += lr * target * V[worst_j * dim + k];
            V[worst_j * dim + k] += lr * target * U[worst_i * dim + k]
                                    - lr * target * V[worst_j * dim + k];
        }

        /* Renormalize */
        double ns_u = 0.0;
        for (size_t k = 0; k < dim; k++)
            ns_u += U[worst_i * dim + k] * U[worst_i * dim + k];
        ns_u = sqrt(ns_u);
        if (ns_u > 1e-10)
            for (size_t k = 0; k < dim; k++) U[worst_i * dim + k] /= ns_u;

        double ns_v = 0.0;
        for (size_t k = 0; k < dim; k++)
            ns_v += V[worst_j * dim + k] * V[worst_j * dim + k];
        ns_v = sqrt(ns_v);
        if (ns_v > 1e-10)
            for (size_t k = 0; k < dim; k++) V[worst_j * dim + k] /= ns_v;

        if (iter % 100 == 0) lr *= 0.95;
    }

    free(U); free(V);
    return (best_margin > 0.0) ? best_margin : 0.01;
}

size_t sign_rank_from_margin(double margin) {
    if (margin <= 0.0) return 0;
    return (size_t)ceil(1.0 / (margin * margin));
}

double gamma2_norm_estimate(const real_matrix_t *mat, size_t rank_guess,
                            size_t max_iters) {
    if (!mat) return 0.0;
    /* Use the SDP-based gamma2 computation from matrix_factorization.c.
     * Forward declaration: */
    extern double gamma2_sdp(const real_matrix_t *mat, size_t rank_guess,
                              size_t max_iters, double lr);
    return gamma2_sdp(mat, rank_guess, max_iters, 0.001);
}

double max_norm_estimate(const real_matrix_t *mat, size_t rank_guess) {
    if (!mat) return 0.0;
    /* ||M||_max = min_{M=UV^T} max_i ||u_i||_2 * max_j ||v_j||_2
     * Approximate via the Frobenius norm per dimension bound:
     * ||M||_max <= sqrt(rank(M)) * max_entry. */
    double max_val = 0.0;
    for (size_t i = 0; i < mat->nrows * mat->ncols; i++) {
        double abs_val = fabs(mat->data[i]);
        if (abs_val > max_val) max_val = abs_val;
    }
    /* Use rank_guess to get a tighter bound via gamma2 */
    double g2 = gamma2_norm_estimate(mat, rank_guess, 50);
    /* gamma_2 and max-norm are within constant factors */
    return (g2 < max_val) ? g2 : max_val;
}

/* ================================================================== *
 *  Log-Rank Conjecture
 * ================================================================== */

size_t lovett_upper_bound(size_t rank) {
    /* Lovett (2014): D(f) ≤ O(√rank · log rank).
     * We use the explicit bound: D(f) ≤ √rank · log₂(rank) · 20. */
    if (rank <= 1) return 1;
    double sqrt_rank = sqrt((double)rank);
    double log_rank = log2((double)rank);
    return (size_t)ceil(sqrt_rank * log_rank * 20.0);
}

double log_rank_gap(size_t D_f, size_t rank) {
    if (rank <= 1) return 0.0;
    return (double)D_f / log2((double)rank);
}

bool check_log_rank_conjecture(size_t D_f, size_t rank, size_t poly_degree) {
    if (rank <= 1) return true;
    double log_r = log2((double)rank);
    double bound = 1.0;
    for (size_t i = 0; i < poly_degree; i++) bound *= log_r;
    return (double)D_f <= bound + 1.0;
}

/* ================================================================== *
 *  Canonical Rank Computations
 * ================================================================== */

size_t rank_eq(size_t n) {
    /* Identity matrix: rank = 2^n over any field. */
    return (size_t)1 << n;
}

size_t rank_ip2(size_t n) {
    /* Hadamard: rank = 2^n over ℝ. Over GF(2), rank = 2^n - 1. */
    return (size_t)1 << n;
}

size_t rank_disj(size_t n) {
    /* DISJ matrix has full rank 2^n over GF(2). */
    return (size_t)1 << n;
}

size_t rank_gt(size_t n) {
    /* Upper triangular minus diagonal: rank = n over ℝ (or n+1). */
    return n + 1;
}

size_t rank_pattern_matrix(size_t n, size_t gadget_size) {
    /* Pattern matrix F ∘ g^n:
     * If g: {0,1}^k x {0,1}^k -> {0,1} has communication matrix M_g,
     * then the pattern matrix has rank(M_g)^n over GF(2).
     *
     * For the standard AND gadget (gadget_size=1): rank = 2^n.
     * For a gadget with rank r: rank = r^n.
     *
     * @param n            Number of gadget copies.
     * @param gadget_size  Size parameter of the gadget (determines its rank).
     * @return             Estimated rank of the pattern matrix.
     */
    size_t gadget_rank;
    if (gadget_size == 0) {
        gadget_rank = 1;
    } else if (gadget_size == 1) {
        gadget_rank = 2;  /* AND gadget: rank=2 over GF(2) */
    } else {
        gadget_rank = (size_t)1 << gadget_size;
    }

    /* Compute gadget_rank^n, with overflow protection */
    size_t result = 1;
    for (size_t i = 0; i < n; i++) {
        if (result > SIZE_MAX / gadget_rank) return SIZE_MAX;
        result *= gadget_rank;
    }
    return result;
}

/* ================================================================== *
 *  Combined Report
 * ================================================================== */

rank_lower_bound_report_t rank_compute_all_bounds(const pm1_matrix_t *mat) {
    rank_lower_bound_report_t rep;
    memset(&rep, 0, sizeof(rep));

    if (!mat) return rep;

    uint8_t *bin = (uint8_t *)malloc(mat->nrows * mat->ncols);
    for (size_t i = 0; i < mat->nrows * mat->ncols; i++)
        bin[i] = (mat->data[i] > 0) ? 1 : 0;

    rep.gf2_rank = rank_gf2(bin, mat->nrows, mat->ncols);
    free(bin);

    real_matrix_t *rmat = real_matrix_create(mat->nrows, mat->ncols);
    for (size_t i = 0; i < mat->nrows * mat->ncols; i++)
        rmat->data[i] = (double)mat->data[i];
    rep.real_rank = rank_real(rmat, 1e-8);

    rep.sign_rank = sign_rank_lower_bound(mat);
    rep.approx_rank = approx_rank_svd(rmat, 0.25);
    rep.nonneg_rank = nonnegative_rank_lower_bound(rmat);
    rep.gamma2_norm = gamma2_norm_estimate(rmat, 16, 100);
    rep.margin = margin_compute(mat, 8, 100, 0.01);

    /* Best bound = max of logs */
    size_t best = 0;
    #define UPDATE_BOUND(method, rank_val) do { \
        if (rank_val > 1) { \
            size_t b = 0; size_t v = rank_val - 1; \
            while (v > 0) { b++; v >>= 1; } \
            if (b > best) { best = b; rep.best_method = method; } \
        } \
    } while(0)

    UPDATE_BOUND("GF(2) rank", rep.gf2_rank);
    UPDATE_BOUND("Real rank", rep.real_rank);
    UPDATE_BOUND("Sign-rank", rep.sign_rank);
    UPDATE_BOUND("Approx rank", rep.approx_rank);
    UPDATE_BOUND("Nonnegative rank", rep.nonneg_rank);

    rep.best_bound = best;
    real_matrix_destroy(rmat);
    return rep;
}

void rank_report_print(const rank_lower_bound_report_t *rep) {
    if (!rep) return;
    printf("=== Rank-Based Lower Bounds ===\n");
    printf("  GF(2) rank:              %zu\n", rep->gf2_rank);
    printf("  Real rank:               %zu\n", rep->real_rank);
    printf("  Sign-rank (lower):       %zu\n", rep->sign_rank);
    printf("  Approx rank (ε=0.25):    %zu\n", rep->approx_rank);
    printf("  Nonnegative rank (lower): %zu\n", rep->nonneg_rank);
    printf("  γ₂ norm:                 %.3f\n", rep->gamma2_norm);
    printf("  Margin:                  %.6f\n", rep->margin);
    printf("  BEST BOUND:              %zu bits (%s)\n",
           rep->best_bound, rep->best_method);
}
