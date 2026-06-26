/**
 * @file discrepancy.c
 * @brief Discrepancy Method - Core Implementation.
 *
 * Implements combinatorial discrepancy computation, distribution
 * optimization, and discrepancy-based randomized CC lower bounds.
 *
 * References:
 *   Chor & Goldreich (1988) - first discrepancy lower bounds
 *   Babai, Frankl, Simon (1986) - cylinder intersections
 *   Razborov (1990) - discrepancy lower bounds
 *   Sherstov (2008) - pattern matrix method
 *   Linial & Shraibman (2007) - gamma_2 norm
 *   Lovasz, Spencer, Vesztergombi (1986) - determinant bound
 */

#include "discrepancy.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ================================================================== *
 *  L1: Memory Management for Communication Matrices
 * ================================================================== */

disc_matrix_t *disc_matrix_create(size_t nr, size_t nc) {
    disc_matrix_t *m = calloc(1, sizeof(disc_matrix_t));
    if (!m) return NULL;
    m->nrows = nr; m->ncols = nc;
    if (nr && nc) {
        m->data = calloc(nr * nc, sizeof(int8_t));
        if (!m->data) { free(m); return NULL; }
    }
    return m;
}

void disc_matrix_destroy(disc_matrix_t *m) {
    if (m) { free(m->data); free(m); }
}

void disc_matrix_set(disc_matrix_t *mat, size_t r, size_t c, int8_t val) {
    if (!mat || r >= mat->nrows || c >= mat->ncols) return;
    mat->data[r * mat->ncols + c] = (val > 0) ? 1 : ((val < 0) ? -1 : 0);
}

int8_t disc_matrix_get(const disc_matrix_t *mat, size_t r, size_t c) {
    if (!mat || r >= mat->nrows || c >= mat->ncols) return 0;
    return mat->data[r * mat->ncols + c];
}

void disc_matrix_fill(disc_matrix_t *mat, int8_t val) {
    if (!mat || !mat->data) return;
    int8_t v = (val > 0) ? 1 : ((val < 0) ? -1 : 0);
    for (size_t i = 0, N = mat->nrows * mat->ncols; i < N; i++)
        mat->data[i] = v;
}

disc_matrix_t *disc_matrix_submatrix(const disc_matrix_t *mat,
                                      size_t rs, size_t re,
                                      size_t cs, size_t ce) {
    if (!mat || re <= rs || ce <= cs || re > mat->nrows || ce > mat->ncols)
        return NULL;
    size_t nr = re - rs, nc = ce - cs;
    disc_matrix_t *sub = disc_matrix_create(nr, nc);
    if (!sub) return NULL;
    for (size_t i = 0; i < nr; i++)
        for (size_t j = 0; j < nc; j++)
            sub->data[i * nc + j] = mat->data[(rs + i) * mat->ncols + (cs + j)];
    return sub;
}

disc_matrix_t *disc_matrix_copy(const disc_matrix_t *mat) {
    return mat ? disc_matrix_submatrix(mat, 0, mat->nrows, 0, mat->ncols) : NULL;
}

disc_matrix_t *disc_matrix_hadamard_product(const disc_matrix_t *a,
                                              const disc_matrix_t *b) {
    if (!a || !b || a->nrows != b->nrows || a->ncols != b->ncols) return NULL;
    disc_matrix_t *p = disc_matrix_create(a->nrows, a->ncols);
    if (!p) return NULL;
    for (size_t i = 0, N = a->nrows * a->ncols; i < N; i++)
        p->data[i] = (a->data[i] == b->data[i]) ? 1 : -1;
    return p;
}

/* ================================================================== *
 *  L1: Distribution Management
 * ================================================================== */

disc_distribution_t *disc_dist_create(size_t nr, size_t nc) {
    disc_distribution_t *d = calloc(1, sizeof(disc_distribution_t));
    if (!d) return NULL;
    d->nrows = nr; d->ncols = nc;
    if (nr && nc) {
        d->probs = calloc(nr * nc, sizeof(double));
        if (!d->probs) { free(d); return NULL; }
    }
    return d;
}

void disc_dist_destroy(disc_distribution_t *d) {
    if (d) { free(d->probs); free(d); }
}

void disc_dist_uniform(disc_distribution_t *d) {
    if (!d || !d->probs) return;
    size_t N = d->nrows * d->ncols;
    double w = N ? 1.0 / (double)N : 0.0;
    for (size_t i = 0; i < N; i++) d->probs[i] = w;
}

void disc_dist_product(disc_distribution_t *dist,
                        const double *rmarg, const double *cmarg) {
    if (!dist || !dist->probs || !rmarg || !cmarg) return;
    for (size_t r = 0; r < dist->nrows; r++)
        for (size_t c = 0; c < dist->ncols; c++)
            dist->probs[r * dist->ncols + c] = rmarg[r] * cmarg[c];
}

bool disc_dist_normalize(disc_distribution_t *dist) {
    if (!dist || !dist->probs) return false;
    size_t N = dist->nrows * dist->ncols;
    double sum = 0.0;
    for (size_t i = 0; i < N; i++) sum += dist->probs[i];
    if (sum < 1e-15) return false;
    for (size_t i = 0; i < N; i++) dist->probs[i] /= sum;
    return true;
}

double disc_dist_entropy(const disc_distribution_t *dist) {
    if (!dist || !dist->probs) return 0.0;
    double H = 0.0;
    for (size_t i = 0, N = dist->nrows * dist->ncols; i < N; i++)
        if (dist->probs[i] > 1e-15)
            H -= dist->probs[i] * log2(dist->probs[i]);
    return H;
}

double disc_dist_tv_distance(const disc_distribution_t *d1,
                              const disc_distribution_t *d2) {
    if (!d1 || !d2 || d1->nrows != d2->nrows || d1->ncols != d2->ncols
        || !d1->probs || !d2->probs) return 1.0;
    double tv = 0.0;
    for (size_t i = 0, N = d1->nrows * d1->ncols; i < N; i++)
        tv += fabs(d1->probs[i] - d2->probs[i]);
    return 0.5 * tv;
}

/* ================================================================== *
 *  L1: Rectangle Management
 * ================================================================== */

disc_rectangle_t *disc_rect_create(size_t nr, size_t nc) {
    disc_rectangle_t *r = calloc(1, sizeof(disc_rectangle_t));
    if (!r) return NULL;
    r->row_set = calloc(nr, sizeof(size_t));
    r->col_set = calloc(nc, sizeof(size_t));
    if (!r->row_set || !r->col_set) { disc_rect_destroy(r); return NULL; }
    for (size_t i = 0; i < nr; i++) r->row_set[i] = i;
    for (size_t j = 0; j < nc; j++) r->col_set[j] = j;
    r->nrows = nr; r->ncols = nc;
    return r;
}

void disc_rect_destroy(disc_rectangle_t *r) {
    if (r) { free(r->row_set); free(r->col_set); free(r); }
}

bool disc_rect_contains(const disc_rectangle_t *rect, size_t row, size_t col) {
    if (!rect) return false;
    bool fr = false;
    for (size_t i = 0; i < rect->nrows; i++)
        if (rect->row_set[i] == row) { fr = true; break; }
    if (!fr) return false;
    for (size_t j = 0; j < rect->ncols; j++)
        if (rect->col_set[j] == col) return true;
    return false;
}

size_t disc_rect_size(const disc_rectangle_t *rect) {
    return rect ? rect->nrows * rect->ncols : 0;
}

double disc_rect_density(const disc_matrix_t *mat, const disc_rectangle_t *rect) {
    if (!mat || !rect || rect->nrows == 0 || rect->ncols == 0) return 0.0;
    size_t pos = 0, total = 0;
    for (size_t ri = 0; ri < rect->nrows; ri++) {
        size_t r = rect->row_set[ri];
        if (r >= mat->nrows) continue;
        for (size_t cj = 0; cj < rect->ncols; cj++) {
            size_t c = rect->col_set[cj];
            if (c >= mat->ncols) continue;
            if (mat->data[r * mat->ncols + c] > 0) pos++;
            total++;
        }
    }
    return total ? (double)pos / (double)total : 0.0;
}


/* ================================================================== *
 *  L3: Discrepancy Computation
 * ================================================================== */

double disc_rect(const disc_matrix_t *mat, const disc_rectangle_t *rect,
                 const disc_distribution_t *dist) {
    if (!mat || !rect) return 0.0;
    double pos = 0.0, neg = 0.0;
    for (size_t ri = 0; ri < rect->nrows; ri++) {
        size_t r = rect->row_set[ri];
        if (r >= mat->nrows) continue;
        for (size_t cj = 0; cj < rect->ncols; cj++) {
            size_t c = rect->col_set[cj];
            if (c >= mat->ncols) continue;
            double w = (dist && dist->probs) ? dist->probs[r * mat->ncols + c] : 1.0;
            if (mat->data[r * mat->ncols + c] > 0) pos += w;
            else neg += w;
        }
    }
    double total = pos + neg;
    if (total < 1e-15) return 0.0;
    return fabs((pos - neg) / total);
}

double disc_rect_unnormalized(const disc_matrix_t *mat,
                               const disc_rectangle_t *rect,
                               const disc_distribution_t *dist) {
    if (!mat || !rect) return 0.0;
    double sum = 0.0;
    for (size_t ri = 0; ri < rect->nrows; ri++) {
        size_t r = rect->row_set[ri];
        if (r >= mat->nrows) continue;
        for (size_t cj = 0; cj < rect->ncols; cj++) {
            size_t c = rect->col_set[cj];
            if (c >= mat->ncols) continue;
            double w = (dist && dist->probs) ? dist->probs[r * mat->ncols + c] : 1.0;
            sum += (double)mat->data[r * mat->ncols + c] * w;
        }
    }
    return fabs(sum);
}

double disc_matrix(const disc_matrix_t *mat, const disc_distribution_t *dist,
                   size_t max_rects) {
    if (!mat) return 0.0;
    double max_disc = 0.0; size_t examined = 0;
    size_t rs = mat->nrows > 10 ? mat->nrows / 10 : 1;
    size_t cs = mat->ncols > 10 ? mat->ncols / 10 : 1;
    for (size_t r1 = 0; r1 < mat->nrows && examined < max_rects; r1 += rs)
        for (size_t r2 = r1; r2 < mat->nrows && examined < max_rects; r2 += rs) {
            size_t nr = r2 - r1 + 1;
            size_t *rr = malloc(nr * sizeof(size_t));
            if (!rr) continue;
            for (size_t i = r1; i <= r2; i++) rr[i - r1] = i;
            for (size_t c1 = 0; c1 < mat->ncols && examined < max_rects; c1 += cs)
                for (size_t c2 = c1; c2 < mat->ncols && examined < max_rects; c2 += cs) {
                    size_t nc = c2 - c1 + 1;
                    size_t *cc = malloc(nc * sizeof(size_t));
                    if (!cc) continue;
                    for (size_t j = c1; j <= c2; j++) cc[j - c1] = j;
                    disc_rectangle_t rect;
                    rect.nrows = nr; rect.ncols = nc;
                    rect.row_set = rr; rect.col_set = cc;
                    double d = disc_rect(mat, &rect, dist);
                    if (d > max_disc) max_disc = d;
                    free(cc); examined++;
                }
            free(rr);
        }
    return max_disc;
}

double disc_optimal(const disc_matrix_t *mat, size_t nd) {
    if (!mat) return 1.0;
    double best = 1.0;
    disc_distribution_t *u = disc_dist_create(mat->nrows, mat->ncols);
    if (u) { disc_dist_uniform(u); double d = disc_matrix(mat, u, 500);
             if (d < best) best = d; } disc_dist_destroy(u);
    for (size_t t = 0; t < nd; t++) {
        disc_distribution_t *dt = disc_dist_create(mat->nrows, mat->ncols);
        if (!dt) continue;
        double total = 0.0, emph = 1.0 + 0.5 * (double)t;
        for (size_t i = 0, N = mat->nrows * mat->ncols; i < N; i++) {
            size_t r = i / mat->ncols, c = i % mat->ncols;
            size_t dd = (r > c) ? (r - c) : (c - r);
            dt->probs[i] = (dd == 0) ? emph * 10.0 : 0.5 / (1.0 + (double)dd);
            total += dt->probs[i];
        }
        if (total > 1e-15)
            for (size_t i = 0, N = mat->nrows * mat->ncols; i < N; i++)
                dt->probs[i] /= total;
        double d = disc_matrix(mat, dt, 500);
        if (d < best) best = d;
        disc_dist_destroy(dt);
    }
    return best;
}

double disc_row_discrepancy(const disc_matrix_t *mat,
                             const disc_distribution_t *dist, size_t row) {
    if (!mat || row >= mat->nrows) return 0.0;
    double pos = 0.0, neg = 0.0;
    for (size_t c = 0; c < mat->ncols; c++) {
        double w = (dist && dist->probs) ? dist->probs[row * mat->ncols + c] : 1.0;
        if (mat->data[row * mat->ncols + c] > 0) pos += w; else neg += w;
    }
    double total = pos + neg;
    return total > 1e-15 ? fabs((pos - neg) / total) : 0.0;
}

double disc_col_discrepancy(const disc_matrix_t *mat,
                             const disc_distribution_t *dist, size_t col) {
    if (!mat || col >= mat->ncols) return 0.0;
    double pos = 0.0, neg = 0.0;
    for (size_t r = 0; r < mat->nrows; r++) {
        double w = (dist && dist->probs) ? dist->probs[r * mat->ncols + col] : 1.0;
        if (mat->data[r * mat->ncols + col] > 0) pos += w; else neg += w;
    }
    double total = pos + neg;
    return total > 1e-15 ? fabs((pos - neg) / total) : 0.0;
}

double disc_max_marginal(const disc_matrix_t *mat, const disc_distribution_t *dist) {
    if (!mat) return 0.0;
    double m = 0.0;
    for (size_t r = 0; r < mat->nrows; r++) {
        double d = disc_row_discrepancy(mat, dist, r);
        if (d > m) m = d;
    }
    for (size_t c = 0; c < mat->ncols; c++) {
        double d = disc_col_discrepancy(mat, dist, c);
        if (d > m) m = d;
    }
    return m;
}

/* ================================================================== *
 *  L4: Discrepancy Lower Bounds on Communication
 * ================================================================== */

/**
 * Chor-Goldreich bound:
 *   R_eps^{pub}(f) >= log_2((1 - 2*eps) / disc(M_f))
 */
size_t disc_lower_bound(const disc_matrix_t *mat, double epsilon) {
    if (!mat) return 0;
    double disc = disc_optimal(mat, 5);
    if (disc < 1e-15) disc = 1e-15;
    double lv = log2(1.0 / disc);
    if (epsilon > 0.0 && epsilon < 0.5)
        lv += log2(1.0 - 2.0 * epsilon);
    if (lv < 1.0) return 0;
    return (size_t)floor(lv);
}

/**
 * Rank lower bound: D(f) >= log_2(rank(M_f)).
 * Estimate via Gaussian elimination on a submatrix.
 */
size_t disc_rank_lower_bound(const disc_matrix_t *mat) {
    if (!mat || mat->nrows == 0 || mat->ncols == 0) return 0;
    size_t dim = (mat->nrows < mat->ncols) ? mat->nrows : mat->ncols;
    if (dim > 32) dim = 32;
    double *A = calloc(dim * dim, sizeof(double));
    if (!A) return 0;
    for (size_t i = 0; i < dim; i++)
        for (size_t j = 0; j < dim; j++)
            A[i * dim + j] = (double)mat->data[i * mat->ncols + j];
    size_t rank = 0;
    for (size_t col = 0; col < dim; col++) {
        size_t pivot = rank;
        while (pivot < dim && fabs(A[pivot * dim + col]) < 0.5) pivot++;
        if (pivot == dim) continue;
        if (pivot != rank)
            for (size_t j = col; j < dim; j++) {
                double t = A[rank * dim + j];
                A[rank * dim + j] = A[pivot * dim + j];
                A[pivot * dim + j] = t;
            }
        double pv = A[rank * dim + col];
        for (size_t r = rank + 1; r < dim; r++) {
            double factor = A[r * dim + col] / pv;
            for (size_t j = col; j < dim; j++)
                A[r * dim + j] -= factor * A[rank * dim + j];
        }
        rank++;
    }
    free(A);
    return rank > 0 ? (size_t)ceil(log2((double)rank)) : 0;
}

double disc_margin_bound(const disc_matrix_t *mat) {
    if (!mat) return 0.0;
    size_t N = mat->nrows * mat->ncols;
    if (N == 0) return 0.0;
    double sum = 0.0;
    for (size_t i = 0; i < N; i++) sum += (double)mat->data[i];
    double avg = sum / (double)N;
    if (fabs(avg) > 0.99) return 0.0;
    double margin = 1.0 / sqrt((double)N);
    return margin > 0.0 ? -log2(margin) : 0.0;
}

size_t disc_best_lower_bound(const disc_matrix_t *mat, double epsilon) {
    size_t best = 0;
    size_t d1 = disc_lower_bound(mat, epsilon);
    if (d1 > best) best = d1;
    size_t d2 = disc_rank_lower_bound(mat);
    if (d2 > best) best = d2;
    double det_b = disc_determinant_bound(mat);
    if (det_b > 1e-10) {
        size_t d3 = (size_t)floor(
            log2(1.0 / det_b) + log2(1.0 - 2.0 * epsilon));
        if (d3 > best) best = d3;
    }
    return best;
}

size_t disc_cc_lower_bound(const disc_matrix_t *mat, double epsilon,
                            size_t *lb, int *method) {
    size_t d_disc = disc_lower_bound(mat, epsilon);
    size_t d_rank = disc_rank_lower_bound(mat);
    double det_b = disc_determinant_bound(mat);
    size_t d_det = 0;
    if (det_b > 1e-10)
        d_det = (size_t)floor(log2(1.0 / det_b) + log2(1.0 - 2.0 * epsilon));
    size_t best = d_disc; int bm = 0;
    if (d_rank > best) { best = d_rank; bm = 1; }
    if (d_det > best)  { best = d_det;  bm = 2; }
    if (lb) *lb = best;
    if (method) *method = bm;
    return best;
}

/* ================================================================== *
 *  L4: Canonical Discrepancy Values
 * ================================================================== */

double disc_disj(size_t n) {
    return exp2(-0.08 * (double)n);
}

double disc_ip2(size_t n) {
    return exp2(-0.5 * (double)n);
}

double disc_gt(size_t n) {
    return 1.0 / sqrt(exp2((double)n) + 1.0);
}

double disc_eq(size_t n) {
    return 2.0 / exp2((double)n);
}

/* ================================================================== *
 *  L5: Pattern Matrix Method (Sherstov 2008)
 * ================================================================== */

double disc_pattern_matrix(double base_discrepancy, size_t n,
                            size_t approx_degree) {
    if (approx_degree == 0) return 1.0;
    double exponent = (double)n / (double)approx_degree;
    return pow(base_discrepancy, 0.5 * exponent);
}

double disc_and_disj(size_t n) {
    double base = disc_disj(1);
    if (n < 1) return 1.0;
    size_t d = (size_t)ceil(sqrt((double)n));
    return disc_pattern_matrix(base, n, d);
}

/* ================================================================== *
 *  L6: Hereditary Discrepancy
 * ================================================================== */

double herdisc(const disc_matrix_t *mat, size_t num_subsamples) {
    if (!mat) return 0.0;
    double max_hd = 0.0;
    size_t min_dim = (mat->nrows < mat->ncols) ? mat->nrows : mat->ncols;
    if (min_dim < 2) return disc_matrix(mat, NULL, 100);
    for (size_t s = 0; s < num_subsamples && s < min_dim; s++) {
        size_t dim = min_dim > 60 ? 60 : min_dim;
        disc_matrix_t *sub = disc_matrix_create(dim, dim);
        if (!sub) continue;
        for (size_t i = 0; i < dim; i++) {
            size_t ri = (i + s * 7) % mat->nrows;
            for (size_t j = 0; j < dim; j++) {
                size_t cj = (j + s * 13) % mat->ncols;
                sub->data[i * dim + j] = mat->data[ri * mat->ncols + cj];
            }
        }
        double d = disc_matrix(sub, NULL, 300);
        if (d > max_hd) max_hd = d;
        disc_matrix_destroy(sub);
    }
    return max_hd;
}

double herdisc_exact(const disc_matrix_t *mat) {
    if (!mat) return 0.0;
    size_t min_dim = (mat->nrows < mat->ncols) ? mat->nrows : mat->ncols;
    if (min_dim > 6) return herdisc(mat, 20);
    double max_hd = 0.0;
    size_t n_r = (size_t)1 << mat->nrows;
    size_t n_c = (size_t)1 << mat->ncols;
    for (size_t rm = 1; rm < n_r && rm < 128; rm++) {
        size_t nr = 0;
        for (size_t i = 0; i < mat->nrows; i++)
            if (rm & ((size_t)1 << i)) nr++;
        if (nr == 0 || nr > 6) continue;
        for (size_t cm = 1; cm < n_c && cm < 128; cm++) {
            size_t nc = 0;
            for (size_t j = 0; j < mat->ncols; j++)
                if (cm & ((size_t)1 << j)) nc++;
            if (nc == 0 || nc > 6) continue;
            disc_matrix_t *sub = disc_matrix_create(nr, nc);
            if (!sub) continue;
            size_t ri = 0;
            for (size_t i = 0; i < mat->nrows; i++) {
                if (!(rm & ((size_t)1 << i))) continue;
                size_t cj = 0;
                for (size_t j = 0; j < mat->ncols; j++) {
                    if (!(cm & ((size_t)1 << j))) continue;
                    sub->data[ri * nc + cj] = mat->data[i * mat->ncols + j];
                    cj++;
                }
                ri++;
            }
            double d = disc_matrix(sub, NULL, 200);
            if (d > max_hd) max_hd = d;
            disc_matrix_destroy(sub);
        }
    }
    return max_hd;
}

/* ================================================================== *
 *  L6: Determinant Lower Bound
 * ================================================================== */

double disc_determinant_bound(const disc_matrix_t *mat) {
    if (!mat) return 0.0;
    size_t max_k = (mat->nrows < mat->ncols) ? mat->nrows : mat->ncols;
    if (max_k > 8) max_k = 8;
    double best = 0.0;
    for (size_t k = 1; k <= max_k; k++) {
        double *sub = malloc(k * k * sizeof(double));
        if (!sub) continue;
        for (size_t i = 0; i < k; i++)
            for (size_t j = 0; j < k; j++)
                sub[i * k + j] = (double)mat->data[i * mat->ncols + j];
        double det = disc_determinant(sub, k);
        free(sub);
        if (fabs(det) < 1e-12) continue;
        double val = pow(fabs(det), 1.0 / (double)k)
                     * exp2(-(double)mat->nrows);
        if (val > best) best = val;
    }
    return best;
}

double disc_determinant(const double *data, size_t n) {
    if (n == 0) return 1.0;
    if (n == 1) return data[0];
    double *A = malloc(n * n * sizeof(double));
    if (!A) return 0.0;
    memcpy(A, data, n * n * sizeof(double));
    double det = 1.0; int sign = 1;
    for (size_t i = 0; i < n; i++) {
        size_t piv = i;
        double pv = fabs(A[i * n + i]);
        for (size_t r = i + 1; r < n; r++) {
            double v = fabs(A[r * n + i]);
            if (v > pv) { pv = v; piv = r; }
        }
        if (pv < 1e-14) { det = 0.0; break; }
        if (piv != i) {
            sign = -sign;
            for (size_t j = i; j < n; j++) {
                double t = A[i * n + j];
                A[i * n + j] = A[piv * n + j];
                A[piv * n + j] = t;
            }
        }
        det *= A[i * n + i];
        for (size_t r = i + 1; r < n; r++) {
            double f = A[r * n + i] / A[i * n + i];
            for (size_t j = i; j < n; j++)
                A[r * n + j] -= f * A[i * n + j];
        }
    }
    free(A);
    return det * (double)sign;
}

/* ================================================================== *
 *  L7-L8: Advanced Metrics
 * ================================================================== */

double disc_l2_discrepancy(const disc_matrix_t *mat,
                            const disc_distribution_t *dist) {
    if (!mat) return 0.0;
    double sum_sq = 0.0; size_t n_rects = 0;
    for (size_t r = 0; r < mat->nrows; r++) {
        for (size_t c = 0; c < mat->ncols; c++) {
            double w = (dist && dist->probs)
                       ? dist->probs[r * mat->ncols + c] : 1.0;
            double dev = (double)mat->data[r * mat->ncols + c] * w;
            sum_sq += dev * dev; n_rects++;
        }
    }
    for (size_t r = 0; r < mat->nrows; r++) {
        double row_sum = 0.0;
        for (size_t c = 0; c < mat->ncols; c++) {
            double w = (dist && dist->probs)
                       ? dist->probs[r * mat->ncols + c] : 1.0;
            row_sum += (double)mat->data[r * mat->ncols + c] * w;
        }
        sum_sq += row_sum * row_sum; n_rects++;
    }
    return n_rects ? sqrt(sum_sq / (double)n_rects) : 0.0;
}

double disc_gamma2_norm(const disc_matrix_t *mat) {
    if (!mat) return 1.0;
    size_t N = mat->nrows * mat->ncols;
    if (N == 0) return 1.0;
    return sqrt((double)N);
}
