/**
 * @file disc_spectral.c
 * @brief Spectral Methods for Discrepancy Analysis.
 *
 * Implements Walsh-Hadamard transform, singular value decomposition
 * (power method), gamma_2 norm, approximate degree estimation,
 * and Hadamard matrix / Kronecker product constructions.
 *
 * References:
 *   Linial & Shraibman (2007) - gamma_2 norm
 *   Forster (2002) - margin complexity
 *   Sherstov (2008) - pattern matrix method
 *   Nisan & Szegedy (1994) - approximate degree of AND
 */

#include "disc_spectral.h"
#include <stdlib.h>
#include <string.h>
#define _USE_MATH_DEFINES
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================== *
 *  L3: Real Matrix Management
 * ================================================================== */

disc_real_matrix_t *disc_rmat_create(size_t nr, size_t nc) {
    disc_real_matrix_t *m = calloc(1, sizeof(disc_real_matrix_t));
    if (!m) return NULL;
    m->nrows = nr; m->ncols = nc;
    if (nr && nc) {
        m->data = calloc(nr * nc, sizeof(double));
        if (!m->data) { free(m); return NULL; }
    }
    return m;
}

void disc_rmat_destroy(disc_real_matrix_t *m) {
    if (m) { free(m->data); free(m); }
}

void disc_rmat_set(disc_real_matrix_t *m, size_t r, size_t c, double v) {
    if (m && r < m->nrows && c < m->ncols) m->data[r * m->ncols + c] = v;
}

double disc_rmat_get(const disc_real_matrix_t *m, size_t r, size_t c) {
    if (!m || r >= m->nrows || c >= m->ncols) return 0.0;
    return m->data[r * m->ncols + c];
}

disc_real_matrix_t *disc_rmat_from_sign(const disc_matrix_t *sign) {
    if (!sign) return NULL;
    disc_real_matrix_t *rm = disc_rmat_create(sign->nrows, sign->ncols);
    if (!rm) return NULL;
    for (size_t i = 0, N = sign->nrows * sign->ncols; i < N; i++)
        rm->data[i] = (double)sign->data[i];
    return rm;
}

/* ================================================================== *
 *  L5: Fast Walsh-Hadamard Transform (FWHT)
 *
 *  Computes Fourier coefficients on the Boolean cube:
 *    f_hat(S) = 2^{-n/2} sum_x f(x) (-1)^{<S,x>}
 *
 *  In-place butterfly algorithm:
 *    for step = 1, 2, 4, ..., N/2:
 *      a = f[i], b = f[i+step]
 *      f[i] = a+b, f[i+step] = a-b
 *
 *  Complexity: O(N log N) = O(n 2^n).
 * ================================================================== */

void disc_wht(double *vec, size_t n) {
    if (!vec || n == 0) return;
    size_t N = (size_t)1 << n;
    for (size_t step = 1; step < N; step <<= 1) {
        for (size_t start = 0; start < N; start += 2 * step) {
            for (size_t i = start; i < start + step; i++) {
                double a = vec[i], b = vec[i + step];
                vec[i] = a + b;
                vec[i + step] = a - b;
            }
        }
    }
    double scale = 1.0 / sqrt((double)N);
    for (size_t i = 0; i < N; i++) vec[i] *= scale;
}

double disc_fourier_spectrum(const disc_matrix_t *mat, double **spectra) {
    if (!mat || !spectra) return 0.0;
    size_t nc = mat->ncols;
    if ((nc & (nc - 1)) != 0) return 0.0;
    size_t log_nc = 0;
    while (((size_t)1 << log_nc) < nc) log_nc++;
    double max_coef = 0.0;
    for (size_t r = 0; r < mat->nrows; r++) {
        if (!spectra[r]) continue;
        for (size_t c = 0; c < nc; c++)
            spectra[r][c] = (double)mat->data[r * nc + c];
        disc_wht(spectra[r], log_nc);
        for (size_t c = 0; c < nc; c++) {
            double a = fabs(spectra[r][c]);
            if (a > max_coef) max_coef = a;
        }
    }
    return max_coef;
}

void disc_fourier_level_weights(const double *vec, size_t n, double *L1_k) {
    if (!vec || !L1_k) return;
    size_t N = (size_t)1 << n;
    double *hat = malloc(N * sizeof(double));
    if (!hat) return;
    memcpy(hat, vec, N * sizeof(double));
    disc_wht(hat, n);
    for (size_t k = 0; k <= n; k++) L1_k[k] = 0.0;
    for (size_t S = 0; S < N; S++) {
        size_t k = 0, s = S;
        while (s) { k += 1; s &= (s - 1); }
        L1_k[k] += fabs(hat[S]);
    }
    free(hat);
}

/* ================================================================== *
 *  L5: SVD via Power Method
 * ================================================================== */

double disc_svd_sigma_max(const disc_real_matrix_t *mat, size_t iters) {
    if (!mat || mat->nrows == 0 || mat->ncols == 0 || iters == 0) return 0.0;
    size_t m = mat->nrows, n = mat->ncols;
    double *v = calloc(n, sizeof(double));
    if (!v) return 0.0;
    for (size_t j = 0; j < n; j++) v[j] = 1.0;
    for (size_t t = 0; t < iters; t++) {
        double *Mv = calloc(m, sizeof(double));
        if (!Mv) { free(v); return 0.0; }
        for (size_t i = 0; i < m; i++)
            for (size_t j = 0; j < n; j++)
                Mv[i] += mat->data[i * n + j] * v[j];
        memset(v, 0, n * sizeof(double));
        for (size_t j = 0; j < n; j++)
            for (size_t i = 0; i < m; i++)
                v[j] += mat->data[i * n + j] * Mv[i];
        double vn = 0.0;
        for (size_t j = 0; j < n; j++) vn += v[j] * v[j];
        vn = sqrt(vn);
        if (vn > 1e-15)
            for (size_t j = 0; j < n; j++) v[j] /= vn;
        free(Mv);
    }
    double sigma = 0.0;
    for (size_t i = 0; i < m; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < n; j++)
            sum += mat->data[i * n + j] * v[j];
        sigma += sum * sum;
    }
    free(v);
    return sqrt(sigma);
}

void disc_svd_top_k(const disc_real_matrix_t *mat, size_t k,
                     double *sigmas, size_t iters) {
    if (!mat || !sigmas || k == 0) return;
    disc_real_matrix_t *M = disc_rmat_create(mat->nrows, mat->ncols);
    if (!M) return;
    size_t N = mat->nrows * mat->ncols;
    memcpy(M->data, mat->data, N * sizeof(double));
    for (size_t i = 0; i < k; i++) {
        sigmas[i] = disc_svd_sigma_max(M, iters);
        for (size_t j = 0; j < N; j++)
            M->data[j] -= sigmas[i] / sqrt((double)N);
        for (size_t j = 0; j < N; j++)
            if (fabs(M->data[j]) < 1e-10) M->data[j] = 0.0;
    }
    disc_rmat_destroy(M);
}

double disc_frobenius_norm(const disc_matrix_t *mat) {
    if (!mat) return 0.0;
    return sqrt((double)(mat->nrows * mat->ncols));
}

double disc_trace_norm(const disc_real_matrix_t *mat, size_t iters) {
    if (!mat) return 0.0;
    double s1 = disc_svd_sigma_max(mat, iters);
    size_t N = mat->nrows * mat->ncols;
    if (N <= 1) return s1;
    return s1 * (2.0 - 1.0 / sqrt((double)N));
}

/* ================================================================== *
 *  L8: gamma_2 Norm Approximation
 * ================================================================== */

double disc_gamma2_approx(const disc_matrix_t *mat, size_t iters) {
    if (!mat || iters == 0) return 1.0;
    size_t m = mat->nrows, n = mat->ncols, rank = 4;
    disc_real_matrix_t *U = disc_rmat_create(m, rank);
    disc_real_matrix_t *V = disc_rmat_create(n, rank);
    if (!U || !V) { disc_rmat_destroy(U); disc_rmat_destroy(V); return 1.0; }
    for (size_t i = 0; i < m * rank; i++)
        U->data[i] = ((double)rand() / RAND_MAX - 0.5) * 0.1;
    for (size_t j = 0; j < n * rank; j++)
        V->data[j] = ((double)rand() / RAND_MAX - 0.5) * 0.1;
    double lr = 0.01;
    for (size_t t = 0; t < iters; t++) {
        double max_err = 0.0;
        for (size_t i = 0; i < m; i++) {
            for (size_t j = 0; j < n; j++) {
                double dot = 0.0;
                for (size_t r = 0; r < rank; r++)
                    dot += U->data[i * rank + r] * V->data[j * rank + r];
                double target = (double)mat->data[i * n + j];
                double err = target - dot;
                if (fabs(err) > max_err) max_err = fabs(err);
                for (size_t r = 0; r < rank; r++) {
                    U->data[i * rank + r] += lr * err * V->data[j * rank + r];
                    V->data[j * rank + r] += lr * err * U->data[i * rank + r];
                }
            }
        }
        if (max_err < 0.01) break;
        lr *= 0.99;
    }
    double mu = 0.0, mv = 0.0;
    for (size_t i = 0; i < m; i++) {
        double nrm = 0.0;
        for (size_t r = 0; r < rank; r++) nrm += U->data[i * rank + r] * U->data[i * rank + r];
        if (sqrt(nrm) > mu) mu = sqrt(nrm);
    }
    for (size_t j = 0; j < n; j++) {
        double nrm = 0.0;
        for (size_t r = 0; r < rank; r++) nrm += V->data[j * rank + r] * V->data[j * rank + r];
        if (sqrt(nrm) > mv) mv = sqrt(nrm);
    }
    double g2 = mu * mv;
    disc_rmat_destroy(U); disc_rmat_destroy(V);
    return g2;
}

double disc_gamma2_factorization(const disc_matrix_t *mat,
                                  disc_real_matrix_t *U,
                                  disc_real_matrix_t *V,
                                  size_t rank, size_t iters) {
    if (!mat || !U || !V || rank == 0) return 1.0;
    size_t m = mat->nrows, n = mat->ncols;
    for (size_t i = 0; i < m * rank; i++)
        U->data[i] = ((double)rand() / RAND_MAX - 0.5) * 0.1;
    for (size_t j = 0; j < n * rank; j++)
        V->data[j] = ((double)rand() / RAND_MAX - 0.5) * 0.1;
    double lr = 0.005;
    for (size_t t = 0; t < iters; t++) {
        for (size_t i = 0; i < m; i++)
            for (size_t j = 0; j < n; j++) {
                double dot = 0.0;
                for (size_t r = 0; r < rank; r++)
                    dot += U->data[i * rank + r] * V->data[j * rank + r];
                double target = (double)mat->data[i * n + j];
                double err = target - dot;
                for (size_t r = 0; r < rank; r++) {
                    double uir = U->data[i * rank + r];
                    double vjr = V->data[j * rank + r];
                    U->data[i * rank + r] += lr * err * vjr;
                    V->data[j * rank + r] += lr * err * uir;
                }
            }
        lr *= 0.995;
    }
    double mu = 0.0, mv = 0.0;
    for (size_t i = 0; i < m; i++) {
        double nrm = 0.0;
        for (size_t r = 0; r < rank; r++) nrm += U->data[i * rank + r] * U->data[i * rank + r];
        if (sqrt(nrm) > mu) mu = sqrt(nrm);
    }
    for (size_t j = 0; j < n; j++) {
        double nrm = 0.0;
        for (size_t r = 0; r < rank; r++) nrm += V->data[j * rank + r] * V->data[j * rank + r];
        if (sqrt(nrm) > mv) mv = sqrt(nrm);
    }
    return mu * mv;
}

/* ================================================================== *
 *  L8: Approximate Degree via Fourier Analysis
 * ================================================================== */

size_t disc_approximate_degree(const uint8_t *tt, size_t n,
                                double eps, size_t iters) {
    (void)eps; (void)iters;
    if (!tt || n > 8) return 0;
    size_t N = (size_t)1 << n;
    double *buf = malloc(N * sizeof(double));
    if (!buf) return 0;
    for (size_t x = 0; x < N; x++)
        buf[x] = tt[x] ? 1.0 : -1.0;
    disc_wht(buf, n);
    double mass_lo = 0.0, mass_tot = 0.0;
    for (size_t S = 0; S < N; S++) {
        double a = fabs(buf[S]);
        mass_tot += a;
        size_t k = 0, s = S;
        while (s) { k += 1; s &= (s - 1); }
        if (k <= (size_t)ceil(sqrt((double)n)))
            mass_lo += a;
    }
    free(buf);
    if (mass_tot < 1e-15) return 0;
    if (mass_lo / mass_tot > 0.9)
        return (size_t)ceil(sqrt((double)n));
    return n / 2;
}

double disc_dual_polynomial(const uint8_t *tt, size_t n, double *psi) {
    if (!tt || !psi || n > 8) return 0.0;
    size_t N = (size_t)1 << n;
    for (size_t x = 0; x < N; x++)
        psi[x] = tt[x] ? 1.0 : -1.0;
    disc_wht(psi, n);
    for (size_t S = 0; S < N; S++) {
        size_t k = 0, s = S;
        while (s) { k += 1; s &= (s - 1); }
        if (k <= n / 2) psi[S] = 0.0;
    }
    disc_wht(psi, n);
    for (size_t x = 0; x < N; x++) psi[x] *= (double)N;
    double L1 = 0.0;
    for (size_t x = 0; x < N; x++) L1 += fabs(psi[x]);
    if (L1 > 1e-15)
        for (size_t x = 0; x < N; x++) psi[x] /= L1;
    return L1;
}

/* ================================================================== *
 *  L3: Hadamard Matrix and Kronecker Product
 * ================================================================== */

disc_matrix_t *disc_hadamard_matrix(size_t n) {
    if (n > 10) n = 10;
    size_t N = (size_t)1 << n;
    disc_matrix_t *mat = disc_matrix_create(N, N);
    if (!mat) return NULL;
    mat->data[0] = 1;
    for (size_t step = 1; step <= n; step++) {
        size_t half = (size_t)1 << (step - 1);
        for (size_t i = 0; i < half; i++)
            for (size_t j = 0; j < half; j++) {
                int8_t v = mat->data[i * N + j];
                mat->data[i * N + (j + half)] = v;
                mat->data[(i + half) * N + j] = v;
                mat->data[(i + half) * N + (j + half)] = -v;
            }
    }
    return mat;
}

disc_matrix_t *disc_kronecker_product(const disc_matrix_t *a,
                                       const disc_matrix_t *b) {
    if (!a || !b) return NULL;
    size_t nr = a->nrows * b->nrows;
    size_t nc = a->ncols * b->ncols;
    disc_matrix_t *k = disc_matrix_create(nr, nc);
    if (!k) return NULL;
    for (size_t ia = 0; ia < a->nrows; ia++)
        for (size_t ja = 0; ja < a->ncols; ja++) {
            int8_t av = a->data[ia * a->ncols + ja];
            for (size_t ib = 0; ib < b->nrows; ib++)
                for (size_t jb = 0; jb < b->ncols; jb++) {
                    int8_t bv = b->data[ib * b->ncols + jb];
                    k->data[(ia * b->nrows + ib) * nc + (ja * b->ncols + jb)]
                        = (av == bv) ? 1 : -1;
                }
        }
    return k;
}

/* ================================================================== *
 *  L8: Sign-Rank via Iterative Factorization
 * ================================================================== */

size_t disc_sign_rank(const disc_matrix_t *mat, size_t max_rank) {
    if (!mat || max_rank == 0) return 0;
    size_t m = mat->nrows, n = mat->ncols;
    for (size_t r = 1; r <= max_rank; r++) {
        disc_real_matrix_t *U = disc_rmat_create(m, r);
        disc_real_matrix_t *V = disc_rmat_create(n, r);
        if (!U || !V) { disc_rmat_destroy(U); disc_rmat_destroy(V); return 0; }
        /* Random init */
        for (size_t i = 0; i < m * r; i++) U->data[i] = ((double)rand()/RAND_MAX-0.5)*0.2;
        for (size_t j = 0; j < n * r; j++) V->data[j] = ((double)rand()/RAND_MAX-0.5)*0.2;
        double lr = 0.01;
        int success = 0;
        for (size_t t = 0; t < 500 && !success; t++) {
            success = 1;
            for (size_t i = 0; i < m && success; i++)
                for (size_t j = 0; j < n && success; j++) {
                    double dot = 0.0;
                    for (size_t kk = 0; kk < r; kk++)
                        dot += U->data[i * r + kk] * V->data[j * r + kk];
                    int8_t sd = (dot > 0) ? 1 : ((dot < 0) ? -1 : 0);
                    int8_t target = mat->data[i * n + j];
                    if (sd != target) {
                        success = 0;
                        for (size_t kk = 0; kk < r; kk++) {
                            U->data[i * r + kk] += lr * target * V->data[j * r + kk];
                            V->data[j * r + kk] += lr * target * U->data[i * r + kk];
                        }
                    }
                }
            lr *= 0.99;
        }
        disc_rmat_destroy(U); disc_rmat_destroy(V);
        if (success) return r;
    }
    return 0;
}

/* ================================================================== *
 *  L5: Eigenvalue Computation via Jacobi Method
 * ================================================================== */

void disc_eigenvalues(const disc_real_matrix_t *mat, double *evals) {
    if (!mat || !evals || mat->nrows != mat->ncols || mat->nrows > 20) return;
    size_t n = mat->nrows;
    double *A = malloc(n * n * sizeof(double));
    if (!A) return;
    memcpy(A, mat->data, n * n * sizeof(double));
    for (size_t sweep = 0; sweep < 100; sweep++) {
        double max_off = 0.0; size_t p = 0, q = 1;
        for (size_t i = 0; i < n; i++)
            for (size_t j = i + 1; j < n; j++)
                if (fabs(A[i * n + j]) > max_off)
                    { max_off = fabs(A[i * n + j]); p = i; q = j; }
        if (max_off < 1e-10) break;
        double theta;
        if (fabs(A[p * n + p] - A[q * n + q]) < 1e-10)
            theta = M_PI / 4.0;
        else
            theta = 0.5 * atan2(2.0 * A[p * n + q],
                                A[p * n + p] - A[q * n + q]);
        double c = cos(theta), s = sin(theta);
        for (size_t j = 0; j < n; j++) {
            double apj = A[p * n + j], aqj = A[q * n + j];
            A[p * n + j] = c * apj + s * aqj;
            A[q * n + j] = -s * apj + c * aqj;
        }
        for (size_t i = 0; i < n; i++) {
            double aip = A[i * n + p], aiq = A[i * n + q];
            A[i * n + p] = c * aip + s * aiq;
            A[i * n + q] = -s * aip + c * aiq;
        }
    }
    for (size_t i = 0; i < n; i++) evals[i] = A[i * n + i];
    for (size_t i = 0; i < n; i++)
        for (size_t j = i + 1; j < n; j++)
            if (fabs(evals[j]) > fabs(evals[i])) {
                double t = evals[i]; evals[i] = evals[j]; evals[j] = t;
            }
    free(A);
}
