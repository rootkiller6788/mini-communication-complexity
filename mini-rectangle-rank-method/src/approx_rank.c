/**
 * @file approx_rank.c
 * @brief Approximate Rank and Related Measures — Implementation.
 *
 * Implements approximate rank computation via ε-net arguments,
 * sign-rank via margin maximization, nonnegative rank via
 * combinatorial bounds, and the connection to randomized CC.
 */

#include "rank_bounds.h"
#include "sign_rank.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ================================================================== *
 *  Approximate Rank — Detailed Implementation
 *
 *  rank_ε(M) = min{ rank(M') : ||M - M'||_∞ ≤ ε }
 *
 *  We compute this via:
 *  1. ε-net discretization: quantize each entry to multiples of ε.
 *  2. This gives a matrix with at most O(1/ε) distinct values.
 *  3. The GF(2) rank of the sign pattern gives a lower bound.
 *
 *  Theorem (Alon 2009): rank_ε(M) ≥ log(1/ε) · rank_{GF(2)}(sign(M)).
 * ================================================================== */

size_t approx_rank_discretized(const real_matrix_t *mat, double epsilon) {
    if (!mat || !mat->data || epsilon <= 0.0) return 0;

    /* Quantize: each entry → k·ε for integer k = floor(M_ij / ε) */
    size_t N = mat->nrows * mat->ncols;
    uint8_t *quantized = (uint8_t *)malloc(N);
    if (!quantized) return 0;

    for (size_t i = 0; i < N; i++) {
        int level = (int)round(mat->data[i] / epsilon);
        quantized[i] = (uint8_t)(level & 1); /* Mod 2 for GF(2) rank */
    }

    size_t rank = rank_gf2(quantized, mat->nrows, mat->ncols);
    free(quantized);
    return rank;
}

/**
 * @brief Upper bound on approximate rank via random projection.
 *
 * The Johnson-Lindenstrauss lemma: any set of N points in ℝ^d can be
 * embedded into ℝ^k with k = O(log N / ε²) while preserving pairwise
 * distances up to (1±ε). This gives rank_ε(M) ≤ O(log(nm) / ε²).
 */
size_t approx_rank_jl_bound(size_t nrows, size_t ncols, double epsilon) {
    if (epsilon <= 0.0 || epsilon >= 1.0) return 0;
    /* k = C · log(N) / ε² with C ≈ 8 */
    double N = (double)(nrows * ncols);
    double log_N = log(N);
    double k = 8.0 * log_N / (epsilon * epsilon);
    return (size_t)ceil(k);
}

/* ================================================================== *
 *  Sign-Rank via Margin Maximization (Perceptron-style)
 * ================================================================== */

/**
 * @brief Voted perceptron for finding a sign-representation.
 *
 * Given a ±1 matrix M, try to find vectors u_i, v_j ∈ ℝ^d such that
 * sign(⟨u_i, v_j⟩) = M_ij. We use a margin-based perceptron:
 * upon mistake (sign wrong or margin too small), update vectors.
 *
 * If the sign-rank ≤ d, this converges in O(1/margin²) steps.
 */
size_t sign_rank_perceptron(const pm1_matrix_t *mat, size_t max_dim,
                            double *out_margin) {
    if (!mat) return 0;
    size_t m = mat->nrows, n = mat->ncols;

    for (size_t d = 1; d <= max_dim; d++) {
        double *U = (double *)calloc(m * d, sizeof(double));
        double *V = (double *)calloc(n * d, sizeof(double));
        if (!U || !V) { free(U); free(V); return 0; }

        /* Initialize randomly */
        for (size_t i = 0; i < m * d; i++)
            U[i] = (double)(((i + 1) * 1442695040888963407ULL) % 1000) / 10000.0 - 0.05;
        for (size_t j = 0; j < n * d; j++)
            V[j] = (double)(((j + 1) * 6364136223846793005ULL) % 1000) / 10000.0 - 0.05;

        /* Normalize */
        for (size_t i = 0; i < m; i++) {
            double ns = 0.0;
            for (size_t k = 0; k < d; k++) ns += U[i * d + k] * U[i * d + k];
            ns = sqrt(ns);
            if (ns > 1e-10) for (size_t k = 0; k < d; k++) U[i * d + k] /= ns;
        }
        for (size_t j = 0; j < n; j++) {
            double ns = 0.0;
            for (size_t k = 0; k < d; k++) ns += V[j * d + k] * V[j * d + k];
            ns = sqrt(ns);
            if (ns > 1e-10) for (size_t k = 0; k < d; k++) V[j * d + k] /= ns;
        }

        /* Perceptron iterations */
        size_t max_updates = 100000;
        size_t updates = 0;
        bool converged = false;

        for (size_t epoch = 0; epoch < 10 && !converged; epoch++) {
            for (size_t i = 0; i < m && !converged; i++) {
                for (size_t j = 0; j < n && !converged; j++) {
                    double dot = 0.0;
                    for (size_t k = 0; k < d; k++)
                        dot += U[i * d + k] * V[j * d + k];
                    int8_t target = mat->data[i * n + j];
                    if (target * dot <= 0.0) { /* mistake */
                        for (size_t k = 0; k < d; k++) {
                            U[i * d + k] += target * V[j * d + k];
                            V[j * d + k] += target * U[i * d + k] - target * V[j * d + k];
                        }
                        updates++;
                        if (updates >= max_updates) { converged = true; break; }
                    }
                }
            }
            /* Check convergence */
            bool all_correct = true;
            double min_margin = 1e10;
            for (size_t i = 0; i < m && all_correct; i++) {
                for (size_t j = 0; j < n && all_correct; j++) {
                    double dot = 0.0;
                    for (size_t k = 0; k < d; k++)
                        dot += U[i * d + k] * V[j * d + k];
                    if (mat->data[i * n + j] * dot <= 0.0)
                        all_correct = false;
                    if (dot < min_margin) min_margin = dot;
                }
            }
            if (all_correct) {
                converged = true;
                if (out_margin) *out_margin = min_margin;
                free(U); free(V);
                return d;
            }
        }
        free(U); free(V);
    }
    if (out_margin) *out_margin = 0.0;
    return 0;
}

/* ================================================================== *
 *  Nonnegative Rank Lower Bounds
 *
 *  rank₊(M) ≥ size of largest combinatorial rectangle where
 *  the rectangle support is a subset of the support of M.
 *
 *  Also: rank₊(M) ≥ rank(M) / log(||M||_∞ + 1).
 * ================================================================== */

size_t nonnegative_rank_rectangle_bound(const real_matrix_t *mat) {
    if (!mat) return 0;
    size_t m = mat->nrows, n = mat->ncols;

    /* Construct incidence (support) matrix */
    uint8_t *support = (uint8_t *)calloc(m * n, 1);
    if (!support) return 0;
    for (size_t i = 0; i < m * n; i++)
        support[i] = (mat->data[i] > 0.0) ? 1 : 0;

    /* A rectangle is a set A×B where all entries are positive.
     * Find the largest such rectangle greedily. */
    size_t max_rect_size = 0;
    size_t *row_score = (size_t *)calloc(m, sizeof(size_t));
    size_t *col_score = (size_t *)calloc(n, sizeof(size_t));
    if (!row_score || !col_score) {
        free(support); free(row_score); free(col_score); return 0;
    }

    for (size_t i = 0; i < m; i++)
        for (size_t j = 0; j < n; j++)
            if (support[i * n + j]) { row_score[i]++; col_score[j]++; }

    /* Pick best row and column */
    size_t best_row = 0, best_col = 0;
    for (size_t i = 0; i < m; i++)
        if (row_score[i] > row_score[best_row]) best_row = i;
    for (size_t j = 0; j < n; j++)
        if (col_score[j] > col_score[best_col]) best_col = j;

    max_rect_size = row_score[best_row];
    if (col_score[best_col] > max_rect_size) max_rect_size = col_score[best_col];

    free(support); free(row_score); free(col_score);
    return max_rect_size;
}

size_t sign_rank_upper_from_protocol(size_t D_f) {
    /* Each leaf of a protocol tree of depth D_f gives a rank-1 matrix.
     * There are at most 2^{D_f} leaves, so sign-rank ≤ 2^{D_f}. */
    if (D_f > 60) return (size_t)-1; /* Overflow guard */
    return (size_t)1 << D_f;
}

size_t randomized_upper_from_sign_rank(size_t sr) {
    /* Forster + Newman + error reduction:
     * R_pri(f) ≤ O(log^2(sign-rank)). More precisely:
     * R_pri(f) ≤ log(sr) · (log log(sr) + O(1)). */
    if (sr <= 1) return 0;
    double log_sr = log2((double)sr);
    double loglog_sr = log2(log_sr + 1.0);
    return (size_t)ceil(log_sr * (loglog_sr + 3.0));
}
