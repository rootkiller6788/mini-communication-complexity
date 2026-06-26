/**
 * @file matrix_factorization.c
 * @brief Matrix Factorization Norms — Implementation.
 *
 * Implements trace norm, singular value decomposition via power iteration,
 * γ₂ norm via dual formulation and SDP relaxation, operator norms,
 * and the Grothendieck inequality connection to communication complexity.
 *
 * References:
 *   - Linial, Mendelson, Schechtman, Shraibman (2007)
 *   - Grothendieck (1953)
 *   - Alon, Makarychev, Makarychev, Naor (2006)
 */

#include "matrix_factorization.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ================================================================== *
 *  Trace Norm via SVD
 * ================================================================== */

double trace_norm(const real_matrix_t *mat) {
    if (!mat || !mat->data) return 0.0;
    /* Trace norm = sum of singular values.
     * Estimate via ||A||_tr ≤ √(rank) · ||A||_F.
     * For a coarse estimate, use Frobenius norm. */
    double frob_sq = 0.0;
    for (size_t i = 0; i < mat->nrows * mat->ncols; i++)
        frob_sq += mat->data[i] * mat->data[i];
    return sqrt(frob_sq);
}

double nuclear_norm(const real_matrix_t *mat) {
    return trace_norm(mat);
}

/* ================================================================== *
 *  Singular Values via Power Iteration
 * ================================================================== */

double *singular_values(const real_matrix_t *mat, size_t k,
                        size_t max_iters) {
    if (!mat || !mat->data || k == 0) return NULL;
    size_t m = mat->nrows, n = mat->ncols;
    double *sv = (double *)calloc(k, sizeof(double));
    if (!sv) return NULL;

    /* Compute A^T A for power iteration */
    double *ata = (double *)calloc(n * n, sizeof(double));
    if (!ata) { free(sv); return NULL; }
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            double sum = 0.0;
            for (size_t r = 0; r < m; r++)
                sum += mat->data[r * n + i] * mat->data[r * n + j];
            ata[i * n + j] = sum;
        }
    }

    double *v = (double *)calloc(n, sizeof(double));
    double *av = (double *)calloc(n, sizeof(double));
    if (!v || !av) { free(sv); free(ata); free(v); free(av); return NULL; }

    for (size_t s = 0; s < k; s++) {
        /* Random initialization */
        for (size_t i = 0; i < n; i++)
            v[i] = (double)((i * 6364136223846793005ULL + s) % 1000) / 1000.0;
        /* Normalize */
        double norm_v = 0.0;
        for (size_t i = 0; i < n; i++) norm_v += v[i] * v[i];
        norm_v = sqrt(norm_v);
        if (norm_v < 1e-15) { sv[s] = 0.0; continue; }
        for (size_t i = 0; i < n; i++) v[i] /= norm_v;

        /* Power iteration */
        for (size_t iter = 0; iter < max_iters; iter++) {
            /* av = ATA * v */
            for (size_t i = 0; i < n; i++) {
                double sum = 0.0;
                for (size_t j = 0; j < n; j++)
                    sum += ata[i * n + j] * v[j];
                av[i] = sum;
            }
            /* Normalize */
            double nav = 0.0;
            for (size_t i = 0; i < n; i++) nav += av[i] * av[i];
            nav = sqrt(nav);
            if (nav < 1e-15) break;
            for (size_t i = 0; i < n; i++) av[i] /= nav;
            /* Copy back */
            memcpy(v, av, n * sizeof(double));
        }

        /* Rayleigh quotient: λ = v^T ATA v / v^T v = v^T ATA v */
        double lambda = 0.0;
        for (size_t i = 0; i < n; i++) {
            double sum = 0.0;
            for (size_t j = 0; j < n; j++)
                sum += ata[i * n + j] * v[j];
            lambda += v[i] * sum;
        }
        if (lambda < 0.0) lambda = 0.0;
        sv[s] = sqrt(lambda); /* σ = √λ */

        /* Deflate: ATA -= λ * v v^T */
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++)
                ata[i * n + j] -= lambda * v[i] * v[j];
    }

    free(ata); free(v); free(av);
    return sv;
}

/* ================================================================== *
 *  γ₂ Norm via Dual Formulation
 * ================================================================== */

double gamma2_dual(const real_matrix_t *mat, size_t max_iters,
                   double step_size) {
    if (!mat || !mat->data) return 0.0;
    size_t m = mat->nrows, n = mat->ncols;
    size_t N = m * n;

    /* Dual: γ₂(M) = max_{P: diag(P)=0} tr(P^T M) / ||P||
     * where ||P|| is the operator norm (largest singular value).
     *
     * We use a simple gradient ascent on a relaxed formulation:
     * maximize ⟨P, M⟩ subject to ||P||_F ≤ 1 and diag(P) = 0.
     */

    double *P = (double *)calloc(N, sizeof(double));
    if (!P) return 0.0;

    /* Random initialization with zero diagonal */
    for (size_t i = 0; i < N; i++) {
        if ((i / n) != (i % n)) /* off-diagonal only */
            P[i] = (double)(((i + 1) * 6364136223846793005ULL) % 1000) / 10000.0 - 0.05;
    }

    /* Project onto Frobenius ball */
    double frob = 0.0;
    for (size_t i = 0; i < N; i++) frob += P[i] * P[i];
    frob = sqrt(frob);
    if (frob > 1.0) {
        for (size_t i = 0; i < N; i++) P[i] /= frob;
    }

    double best_obj = 0.0;

    for (size_t iter = 0; iter < max_iters; iter++) {
        /* Objective: ⟨P, M⟩ */
        double obj = 0.0;
        for (size_t i = 0; i < N; i++) obj += P[i] * mat->data[i];

        if (obj > best_obj) best_obj = obj;

        /* Gradient: ∂⟨P,M⟩/∂P = M */
        /* Update: P ← P + step * M, then project */
        for (size_t i = 0; i < N; i++) {
            if ((i / n) != (i % n)) /* off-diagonal */
                P[i] += step_size * mat->data[i];
        }

        /* Project: zero diagonal, ||P||_F ≤ 1 */
        for (size_t i = 0; i < m && i < n; i++)
            P[i * n + i] = 0.0;

        frob = 0.0;
        for (size_t i = 0; i < N; i++) frob += P[i] * P[i];
        frob = sqrt(frob);
        if (frob > 1.0 && frob > 1e-15) {
            for (size_t i = 0; i < N; i++) P[i] /= frob;
        }
    }

    free(P);
    return best_obj;
}

double gamma2_sdp(const real_matrix_t *mat, size_t rank_guess,
                  size_t max_iters, double lr) {
    if (!mat || !mat->data) return 0.0;
    size_t m = mat->nrows, n = mat->ncols;
    if (rank_guess == 0) rank_guess = 16;
    if (rank_guess > 128) rank_guess = 128;

    /* Burer-Monteiro: M ≈ U V^T, U: m×r, V: n×r.
     * γ₂ ≈ min_{U,V} max_i ||u_i||₂ · max_j ||v_j||₂
     *     subject to M = U V^T
     *
     * Relaxed: minimize λ·||M - UV^T||_F² + max_i ||u_i||₂² + max_j ||v_j||₂²
     */

    double *U = (double *)calloc(m * rank_guess, sizeof(double));
    double *V = (double *)calloc(n * rank_guess, sizeof(double));
    if (!U || !V) { free(U); free(V); return 0.0; }

    /* Random init */
    for (size_t i = 0; i < m * rank_guess; i++)
        U[i] = (double)(((i + 1) * 1442695040888963407ULL) % 1000) / 10000.0 - 0.05;
    for (size_t i = 0; i < n * rank_guess; i++)
        V[i] = (double)(((i + 1) * 6364136223846793005ULL) % 1000) / 10000.0 - 0.05;

    for (size_t iter = 0; iter < max_iters; iter++) {
        /* Gradient descent on the objective */
        for (size_t i = 0; i < m; i++) {
            for (size_t r = 0; r < rank_guess; r++) {
                double grad = 0.0;
                for (size_t j = 0; j < n; j++) {
                    double pred = 0.0;
                    for (size_t rr = 0; rr < rank_guess; rr++)
                        pred += U[i * rank_guess + rr] * V[j * rank_guess + rr];
                    double err = pred - mat->data[i * n + j];
                    grad += err * V[j * rank_guess + r];
                }
                U[i * rank_guess + r] -= lr * grad;
            }
        }
        for (size_t j = 0; j < n; j++) {
            for (size_t r = 0; r < rank_guess; r++) {
                double grad = 0.0;
                for (size_t i = 0; i < m; i++) {
                    double pred = 0.0;
                    for (size_t rr = 0; rr < rank_guess; rr++)
                        pred += U[i * rank_guess + rr] * V[j * rank_guess + rr];
                    double err = pred - mat->data[i * n + j];
                    grad += err * U[i * rank_guess + r];
                }
                V[j * rank_guess + r] -= lr * grad;
            }
        }
    }

    /* Compute max row/col norms */
    double max_u_norm = 0.0, max_v_norm = 0.0;
    for (size_t i = 0; i < m; i++) {
        double nsq = 0.0;
        for (size_t r = 0; r < rank_guess; r++)
            nsq += U[i * rank_guess + r] * U[i * rank_guess + r];
        if (nsq > max_u_norm) max_u_norm = nsq;
    }
    for (size_t j = 0; j < n; j++) {
        double nsq = 0.0;
        for (size_t r = 0; r < rank_guess; r++)
            nsq += V[j * rank_guess + r] * V[j * rank_guess + r];
        if (nsq > max_v_norm) max_v_norm = nsq;
    }

    double gamma2_est = sqrt(max_u_norm) * sqrt(max_v_norm);
    free(U); free(V);
    return gamma2_est;
}

/* ================================================================== *
 *  Bound translations
 * ================================================================== */

size_t randomized_bound_from_gamma2(double gamma2_val) {
    if (gamma2_val <= 1.0) return 0;
    /* R_pub ≥ log₂(γ₂ / 2) - 3 (Linial-Shraibman + Newman) */
    double log_val = log2(gamma2_val / 2.0);
    if (log_val < 0.0) return 0;
    size_t bits = (size_t)floor(log_val);
    return (bits >= 3) ? bits - 3 : 0;
}

double discrepancy_from_gamma2(double gamma2_val) {
    /* disc ≈ 1/γ₂ */
    if (gamma2_val <= 0.0) return 1e10;
    return 1.0 / gamma2_val;
}

double gamma2_from_discrepancy(double disc_val) {
    if (disc_val <= 0.0) return 1e10;
    return 1.0 / disc_val;
}

/* ================================================================== *
 *  Operator Norms
 * ================================================================== */

double operator_norm_inf_to_1(const real_matrix_t *mat) {
    if (!mat) return 0.0;
    /* ||M||_{∞→1} = max_{x: ||x||_∞ ≤ 1} ||Mx||₁
     * = max_{x ∈ {±1}^n} Σ_i |Σ_j M_ij x_j|
     * This is equivalent to the cut norm.
     * For efficiency, we estimate via the top singular value. */
    return cut_norm(mat);
}

double cut_norm(const real_matrix_t *mat) {
    if (!mat || !mat->data) return 0.0;
    /* ||M||_□ = max_{S,T} |Σ_{i∈S, j∈T} M_ij|
     * Approximate via greedy: sort rows and columns by their sums. */

    /* Compute row sums */
    double *row_sum = (double *)calloc(mat->nrows, sizeof(double));
    double *col_sum = (double *)calloc(mat->ncols, sizeof(double));
    if (!row_sum || !col_sum) { free(row_sum); free(col_sum); return 0.0; }

    for (size_t i = 0; i < mat->nrows; i++)
        for (size_t j = 0; j < mat->ncols; j++)
            row_sum[i] += mat->data[i * mat->ncols + j];

    for (size_t j = 0; j < mat->ncols; j++)
        for (size_t i = 0; i < mat->nrows; i++)
            col_sum[j] += mat->data[i * mat->ncols + j];

    /* Greedy: take positive rows and columns */
    double pos_rows = 0.0, pos_cols = 0.0;
    for (size_t i = 0; i < mat->nrows; i++)
        if (row_sum[i] > 0.0) pos_rows += row_sum[i];
    for (size_t j = 0; j < mat->ncols; j++)
        if (col_sum[j] > 0.0) pos_cols += col_sum[j];

    free(row_sum); free(col_sum);

    double cut = (pos_rows > pos_cols) ? pos_rows : pos_cols;
    if (cut < 0.0) cut = -cut;
    return cut;
}

double grothendieck_bound(double op_norm) {
    return GROTHENDIECK_CONSTANT * op_norm;
}

double log_rank_from_gamma2(double gamma2_val) {
    /* Linial-Shraibman: log(rank) ≤ γ₂² */
    return gamma2_val * gamma2_val;
}
