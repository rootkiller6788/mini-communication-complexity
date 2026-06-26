/**
 * @file disc_yao.c
 * @brief Yao Minimax and Multiplicative Weights for Discrepancy.
 */
#include "disc_yao.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ================================================================== *
 *  L5: Multiplicative Weights Update (MWU) Algorithm
 * ================================================================== */

disc_mwu_state_t *disc_mwu_create(size_t n, double eta) {
    disc_mwu_state_t *s = calloc(1, sizeof(disc_mwu_state_t));
    if (!s) return NULL;
    s->n = n; s->eta = eta; s->round = 0; s->total_loss = 0.0;
    s->weights = malloc(n * sizeof(double));
    if (!s->weights) { free(s); return NULL; }
    double w = 1.0 / (double)n;
    for (size_t i = 0; i < n; i++) s->weights[i] = w;
    return s;
}

void disc_mwu_destroy(disc_mwu_state_t *s) {
    if (s) { free(s->weights); free(s); }
}

void disc_mwu_update(disc_mwu_state_t *s, const double *loss) {
    if (!s || !loss) return;
    double total = 0.0;
    for (size_t i = 0; i < s->n; i++) {
        s->weights[i] *= exp(-s->eta * loss[i]);
        total += s->weights[i];
    }
    if (total < 1e-15) {
        double w = 1.0 / (double)s->n;
        for (size_t i = 0; i < s->n; i++) s->weights[i] = w;
        total = 1.0;
    } else {
        for (size_t i = 0; i < s->n; i++) s->weights[i] /= total;
    }
    s->round++;
    for (size_t i = 0; i < s->n; i++)
        s->total_loss += s->weights[i] * loss[i];
}

void disc_mwu_get_distribution(const disc_mwu_state_t *s, double *dist) {
    if (!s || !dist) return;
    for (size_t i = 0; i < s->n; i++) dist[i] = s->weights[i];
}

double disc_mwu_average_loss(const disc_mwu_state_t *s) {
    if (!s || s->round == 0) return 0.0;
    return s->total_loss / (double)s->round;
}

/* ================================================================== *
 *  L5: Distribution Optimization via MWU
 * ================================================================== */

double disc_yao_optimize(const disc_matrix_t *mat, size_t rounds,
                          double eta, size_t max_rects) {
    if (!mat || rounds == 0) return 1.0;
    size_t N = mat->nrows * mat->ncols;
    disc_mwu_state_t *mwu = disc_mwu_create(N, eta);
    if (!mwu) return 1.0;
    double best_disc = 1.0;
    double *loss = malloc(N * sizeof(double));
    double *dist_arr = malloc(N * sizeof(double));
    if (!loss || !dist_arr) {
        free(loss); free(dist_arr); disc_mwu_destroy(mwu); return 1.0;
    }
    for (size_t t = 0; t < rounds; t++) {
        disc_mwu_get_distribution(mwu, dist_arr);
        disc_distribution_t d;
        d.nrows = mat->nrows; d.ncols = mat->ncols; d.probs = dist_arr;
        double disc = disc_matrix(mat, &d, max_rects);
        if (disc < best_disc) best_disc = disc;
        for (size_t i = 0; i < N; i++)
            loss[i] = (mat->data[i] > 0) ? 0.5 : -0.5;
        disc_mwu_update(mwu, loss);
    }
    free(loss); free(dist_arr);
    disc_mwu_destroy(mwu);
    return best_disc;
}

disc_distribution_t *disc_yao_hard_distribution(const disc_matrix_t *mat,
                                                  size_t rounds, double eta) {
    if (!mat) return NULL;
    size_t N = mat->nrows * mat->ncols;
    disc_distribution_t *dist = disc_dist_create(mat->nrows, mat->ncols);
    disc_mwu_state_t *mwu = disc_mwu_create(N, eta);
    if (!dist || !mwu) {
        disc_dist_destroy(dist); disc_mwu_destroy(mwu); return NULL;
    }
    double *loss = malloc(N * sizeof(double));
    double *da = malloc(N * sizeof(double));
    if (!loss || !da) {
        free(loss); free(da);
        disc_dist_destroy(dist); disc_mwu_destroy(mwu); return NULL;
    }
    for (size_t t = 0; t < rounds; t++) {
        disc_mwu_get_distribution(mwu, da);
        for (size_t i = 0; i < N; i++)
            loss[i] = (mat->data[i] > 0) ? 0.2 : -0.2;
        disc_mwu_update(mwu, loss);
    }
    disc_mwu_get_distribution(mwu, dist->probs);
    free(loss); free(da); disc_mwu_destroy(mwu);
    return dist;
}

/* ================================================================== *
 *  L4: Full Yao Minimax Lower Bound Pipeline
 * ================================================================== */

size_t disc_yao_lower_bound(const disc_matrix_t *mat, double epsilon,
                             size_t rounds) {
    if (!mat) return 0;
    double disc = disc_yao_optimize(mat, rounds, 0.1, 500);
    if (disc < 1e-15) disc = 1e-15;
    double lv = log2(1.0 / disc);
    if (epsilon > 0.0 && epsilon < 0.5) lv += log2(1.0 - 2.0 * epsilon);
    if (lv < 1.0) return 0;
    return (size_t)floor(lv);
}

size_t disc_distributional_cc(const disc_matrix_t *mat,
                               const disc_distribution_t *mu, double epsilon) {
    if (!mat || !mu) return 0;
    double H = disc_dist_entropy(mu);
    if (H < 1.0) return 0;
    size_t est = (size_t)ceil(exp2(H * (1.0 - epsilon)));
    return est > 1 ? (size_t)ceil(log2((double)est)) : 0;
}

/* ================================================================== *
 *  L5: Newman Simulation: Public to Private Coins
 * ================================================================== */

size_t disc_newman_simulation_cost(size_t n) {
    if (n == 0) return 0;
    return (size_t)ceil(log2((double)n)) + 3;
}

size_t disc_private_coin_lower_bound(const disc_matrix_t *mat,
                                      double epsilon, size_t rounds) {
    size_t pub_lb = disc_yao_lower_bound(mat, epsilon, rounds);
    if (pub_lb == 0) return 0;
    size_t n_bits = mat->nrows > 0 ? (size_t)ceil(log2((double)mat->nrows)) : 0;
    size_t overhead = disc_newman_simulation_cost(n_bits);
    return (pub_lb > overhead) ? (pub_lb - overhead) : 0;
}

/* ================================================================== *
 *  L6: Rectangle Covering and Fooling Sets
 * ================================================================== */

size_t disc_greedy_cover(const disc_matrix_t *mat, size_t max_rects) {
    if (!mat || max_rects == 0) return 0;
    size_t N = mat->nrows * mat->ncols;
    uint8_t *covered = calloc(N, sizeof(uint8_t));
    if (!covered) return 0;
    size_t n_rects = 0;
    for (size_t t = 0; t < max_rects; t++) {
        int found = 0; size_t sr = 0, sc = 0;
        for (size_t i = 0; i < N; i++) {
            if (!covered[i] && mat->data[i] > 0) {
                sr = i / mat->ncols; sc = i % mat->ncols;
                found = 1; break;
            }
        }
        if (!found) break;
        size_t r1 = sr, r2 = sr, c1 = sc, c2 = sc;
        /* Expand up */
        while (r1 > 0) {
            int ap = 1;
            for (size_t c = c1; c <= c2 && ap; c++)
                if (mat->data[(r1-1) * mat->ncols + c] <= 0) ap = 0;
            if (!ap) break; else r1--;
        }
        /* Expand down */
        while (r2 + 1 < mat->nrows) {
            int ap = 1;
            for (size_t c = c1; c <= c2 && ap; c++)
                if (mat->data[(r2+1) * mat->ncols + c] <= 0) ap = 0;
            if (!ap) break; else r2++;
        }
        /* Expand left */
        while (c1 > 0) {
            int ap = 1;
            for (size_t r = r1; r <= r2 && ap; r++)
                if (mat->data[r * mat->ncols + (c1-1)] <= 0) ap = 0;
            if (!ap) break; else c1--;
        }
        /* Expand right */
        while (c2 + 1 < mat->ncols) {
            int ap = 1;
            for (size_t r = r1; r <= r2 && ap; r++)
                if (mat->data[r * mat->ncols + (c2+1)] <= 0) ap = 0;
            if (!ap) break; else c2++;
        }
        for (size_t r = r1; r <= r2; r++)
            for (size_t c = c1; c <= c2; c++)
                covered[r * mat->ncols + c] = 1;
        n_rects++;
    }
    free(covered);
    return n_rects;
}

size_t disc_partition_lower_bound(const disc_matrix_t *mat) {
    if (!mat) return 0;
    size_t changes = 0;
    for (size_t r = 0; r < mat->nrows; r++)
        for (size_t c = 1; c < mat->ncols; c++)
            if (mat->data[r * mat->ncols + c] != mat->data[r * mat->ncols + (c-1)])
                changes++;
    for (size_t c = 0; c < mat->ncols; c++)
        for (size_t r = 1; r < mat->nrows; r++)
            if (mat->data[r * mat->ncols + c] != mat->data[(r-1) * mat->ncols + c])
                changes++;
    return changes > 0 ? (size_t)ceil(log2((double)changes + 1.0)) : 0;
}

size_t disc_fooling_set_size(const disc_matrix_t *mat) {
    if (!mat) return 0;
    size_t m = mat->nrows, n = mat->ncols, sz = 0;
    uint8_t *ur = calloc(m, sizeof(uint8_t));
    uint8_t *uc = calloc(n, sizeof(uint8_t));
    if (!ur || !uc) { free(ur); free(uc); return 0; }
    for (size_t r = 0; r < m; r++) {
        if (ur[r]) continue;
        for (size_t c = 0; c < n; c++) {
            if (uc[c]) continue;
            if (mat->data[r * n + c] <= 0) continue;
            int valid = 1;
            for (size_t rr = 0; rr < m && valid; rr++) {
                if (!ur[rr]) continue;
                for (size_t cc = 0; cc < n && valid; cc++) {
                    if (!uc[cc]) continue;
                    if (mat->data[rr * n + c] > 0 && mat->data[r * n + cc] > 0)
                        valid = 0;
                }
            }
            if (valid) { ur[r] = 1; uc[c] = 1; sz++; break; }
        }
    }
    free(ur); free(uc);
    return sz;
}
