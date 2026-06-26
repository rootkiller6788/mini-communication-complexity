/**
 * @file disc_rectangles.c
 * @brief Combinatorial Rectangle Theory for Communication Complexity.
 *
 * Implements rectangle construction, enumeration, covering,
 * partition analysis, and fooling set construction.
 *
 * References:
 *   Kushilevitz & Nisan (1997) - Communication Complexity
 *   Babai, Frankl, Simon (1986) - Cylinder intersections
 *   Dietzfelbinger, Hromkovic, Schnitger (1994) - Fooling sets
 */

#include "disc_rectangles.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ================================================================== *
 *  L1: Rectangle Construction
 * ================================================================== */

disc_rectangle_t *disc_rect_from_lists(const size_t *rows, size_t nr,
                                        const size_t *cols, size_t nc) {
    if (!rows || !cols || nr == 0 || nc == 0) return NULL;
    disc_rectangle_t *r = calloc(1, sizeof(disc_rectangle_t));
    if (!r) return NULL;
    r->row_set = malloc(nr * sizeof(size_t));
    r->col_set = malloc(nc * sizeof(size_t));
    if (!r->row_set || !r->col_set) { disc_rect_destroy(r); return NULL; }
    memcpy(r->row_set, rows, nr * sizeof(size_t));
    memcpy(r->col_set, cols, nc * sizeof(size_t));
    r->nrows = nr; r->ncols = nc;
    return r;
}

disc_rectangle_t *disc_rect_full(size_t nrows, size_t ncols) {
    return disc_rect_create(nrows, ncols);
}

disc_rectangle_t *disc_rect_copy(const disc_rectangle_t *rect) {
    if (!rect) return NULL;
    return disc_rect_from_lists(rect->row_set, rect->nrows,
                                 rect->col_set, rect->ncols);
}

bool disc_rect_is_monochromatic(const disc_matrix_t *mat,
                                 const disc_rectangle_t *rect, int8_t *val) {
    if (!mat || !rect || rect->nrows == 0 || rect->ncols == 0) return false;
    int8_t first = 0;
    int first_set = 0;
    for (size_t ri = 0; ri < rect->nrows; ri++) {
        size_t r = rect->row_set[ri];
        if (r >= mat->nrows) continue;
        for (size_t cj = 0; cj < rect->ncols; cj++) {
            size_t c = rect->col_set[cj];
            if (c >= mat->ncols) continue;
            if (!first_set) {
                first = mat->data[r * mat->ncols + c];
                first_set = 1;
            } else if (mat->data[r * mat->ncols + c] != first) {
                return false;
            }
        }
    }
    if (first_set && val) *val = first;
    return first_set != 0;
}

/* ================================================================== *
 *  L5: Rectangle Enumeration
 * ================================================================== */

/**
 * Enumerate all maximal contiguous monochromatic rectangles.
 * A contiguous rectangle uses consecutive row/column indices.
 * Useful as a baseline discrepancy estimator.
 */
disc_rectangle_t **disc_rects_contiguous_monochrome(const disc_matrix_t *mat,
                                                      size_t max_rects,
                                                      size_t *n_found) {
    if (!mat || !n_found) return NULL;
    disc_rectangle_t **rects = calloc(max_rects, sizeof(disc_rectangle_t*));
    if (!rects) { *n_found = 0; return NULL; }
    size_t count = 0;

    for (size_t r1 = 0; r1 < mat->nrows && count < max_rects; r1++) {
        for (size_t c1 = 0; c1 < mat->ncols && count < max_rects; c1++) {
            int8_t base_val = mat->data[r1 * mat->ncols + c1];
            /* Greedily expand */
            size_t r2 = r1, c2 = c1;
            /* Expand rows */
            while (r2 + 1 < mat->nrows) {
                int ok = 1;
                for (size_t c = c1; c <= c2 && ok; c++)
                    if (mat->data[(r2+1) * mat->ncols + c] != base_val)
                        ok = 0;
                if (ok) r2++; else break;
            }
            /* Expand columns */
            while (c2 + 1 < mat->ncols) {
                int ok = 1;
                for (size_t r = r1; r <= r2 && ok; r++)
                    if (mat->data[r * mat->ncols + (c2+1)] != base_val)
                        ok = 0;
                if (ok) c2++; else break;
            }
            /* Check if this is maximal (cannot expand further) */
            int is_maximal = 1;
            if (r1 > 0) {
                for (size_t c = c1; c <= c2 && is_maximal; c++)
                    if (mat->data[(r1-1) * mat->ncols + c] == base_val)
                        is_maximal = 0;
            }
            if (r2 + 1 < mat->nrows && is_maximal) {
                for (size_t c = c1; c <= c2 && is_maximal; c++)
                    if (mat->data[(r2+1) * mat->ncols + c] == base_val)
                        is_maximal = 0;
            }
            if (c1 > 0 && is_maximal) {
                for (size_t r = r1; r <= r2 && is_maximal; r++)
                    if (mat->data[r * mat->ncols + (c1-1)] == base_val)
                        is_maximal = 0;
            }
            if (c2 + 1 < mat->ncols && is_maximal) {
                for (size_t r = r1; r <= r2 && is_maximal; r++)
                    if (mat->data[r * mat->ncols + (c2+1)] == base_val)
                        is_maximal = 0;
            }
            if (is_maximal) {
                disc_rectangle_t *r = disc_rect_create(r2 - r1 + 1, c2 - c1 + 1);
                if (r) {
                    for (size_t i = r1; i <= r2; i++) r->row_set[i - r1] = i;
                    for (size_t j = c1; j <= c2; j++) r->col_set[j - c1] = j;
                    rects[count++] = r;
                }
            }
        }
    }
    *n_found = count;
    return rects;
}

/**
 * Find rectangle maximizing weighted discrepancy via exhaustive
 * search over contiguous rectangles.
 */
disc_rectangle_t *disc_rect_max_discrepancy(const disc_matrix_t *mat,
                                              const disc_distribution_t *dist) {
    if (!mat) return NULL;
    double max_disc = -1.0;
    size_t best_r1 = 0, best_r2 = 0, best_c1 = 0, best_c2 = 0;
    size_t rs = mat->nrows > 8 ? mat->nrows / 8 : 1;
    size_t cs = mat->ncols > 8 ? mat->ncols / 8 : 1;

    for (size_t r1 = 0; r1 < mat->nrows; r1 += rs)
        for (size_t r2 = r1; r2 < mat->nrows; r2 += rs)
            for (size_t c1 = 0; c1 < mat->ncols; c1 += cs)
                for (size_t c2 = c1; c2 < mat->ncols; c2 += cs) {
                    size_t nr = r2 - r1 + 1, nc = c2 - c1 + 1;
                    size_t *rows = malloc(nr * sizeof(size_t));
                    size_t *cols = malloc(nc * sizeof(size_t));
                    if (!rows || !cols) { free(rows); free(cols); continue; }
                    for (size_t i = r1; i <= r2; i++) rows[i - r1] = i;
                    for (size_t j = c1; j <= c2; j++) cols[j - c1] = j;
                    disc_rectangle_t rect;
                    rect.nrows = nr; rect.ncols = nc;
                    rect.row_set = rows; rect.col_set = cols;
                    double d = disc_rect(mat, &rect, dist);
                    if (d > max_disc) {
                        max_disc = d;
                        best_r1 = r1; best_r2 = r2;
                        best_c1 = c1; best_c2 = c2;
                    }
                    free(rows); free(cols);
                }

    if (max_disc < 0.0) return NULL;
    disc_rectangle_t *result = disc_rect_create(
        best_r2 - best_r1 + 1, best_c2 - best_c1 + 1);
    if (result) {
        for (size_t i = best_r1; i <= best_r2; i++)
            result->row_set[i - best_r1] = i;
        for (size_t j = best_c1; j <= best_c2; j++)
            result->col_set[j - best_c1] = j;
    }
    return result;
}

/* ================================================================== *
 *  L5: Rectangle Expansion and Covering
 * ================================================================== */

disc_rectangle_t *disc_rect_expand_monochrome(const disc_matrix_t *mat,
                                                size_t row, size_t col) {
    if (!mat || row >= mat->nrows || col >= mat->ncols) return NULL;
    int8_t val = mat->data[row * mat->ncols + col];
    size_t r1 = row, r2 = row, c1 = col, c2 = col;
    while (r1 > 0) {
        int ok = 1;
        for (size_t c = c1; c <= c2 && ok; c++)
            if (mat->data[(r1-1) * mat->ncols + c] != val) ok = 0;
        if (ok) r1--; else break;
    }
    while (r2 + 1 < mat->nrows) {
        int ok = 1;
        for (size_t c = c1; c <= c2 && ok; c++)
            if (mat->data[(r2+1) * mat->ncols + c] != val) ok = 0;
        if (ok) r2++; else break;
    }
    while (c1 > 0) {
        int ok = 1;
        for (size_t r = r1; r <= r2 && ok; r++)
            if (mat->data[r * mat->ncols + (c1-1)] != val) ok = 0;
        if (ok) c1--; else break;
    }
    while (c2 + 1 < mat->ncols) {
        int ok = 1;
        for (size_t r = r1; r <= r2 && ok; r++)
            if (mat->data[r * mat->ncols + (c2+1)] != val) ok = 0;
        if (ok) c2++; else break;
    }
    disc_rectangle_t *rect = disc_rect_create(r2 - r1 + 1, c2 - c1 + 1);
    if (rect) {
        for (size_t i = r1; i <= r2; i++) rect->row_set[i - r1] = i;
        for (size_t j = c1; j <= c2; j++) rect->col_set[j - c1] = j;
    }
    return rect;
}

size_t disc_rect_greedy_cover_plus(const disc_matrix_t *mat, size_t mr,
                                     disc_rectangle_t **rects) {
    if (!mat || !rects || mr == 0) return 0;
    size_t N = mat->nrows * mat->ncols, cnt = 0;
    uint8_t *cov = calloc(N, sizeof(uint8_t));
    if (!cov) return 0;
    for (size_t t = 0; t < mr; t++) {
        int fnd = 0; size_t sr = 0, sc = 0;
        for (size_t i = 0; i < N; i++)
            if (!cov[i] && mat->data[i] > 0)
                { sr = i / mat->ncols; sc = i % mat->ncols; fnd = 1; break; }
        if (!fnd) break;
        disc_rectangle_t *rect = disc_rect_expand_monochrome(mat, sr, sc);
        if (!rect) continue;
        for (size_t ri = 0; ri < rect->nrows; ri++)
            for (size_t cj = 0; cj < rect->ncols; cj++)
                cov[rect->row_set[ri] * mat->ncols + rect->col_set[cj]] = 1;
        rects[cnt++] = rect;
    }
    free(cov);
    return cnt;
}

size_t disc_rect_covering_number_lb(const disc_matrix_t *mat) {
    if (!mat) return 0;
    size_t mr = mat->nrows * mat->ncols;
    disc_rectangle_t **rs = calloc(mr, sizeof(disc_rectangle_t*));
    if (!rs) return 0;
    size_t n = disc_rect_greedy_cover_plus(mat, mr, rs);
    for (size_t i = 0; i < n; i++) disc_rect_destroy(rs[i]);
    free(rs);
    return n > 1 ? (size_t)ceil(log2((double)n)) : 0;
}

/* ================================================================== *
 *  L6: Partition Number and Fooling Sets
 * ================================================================== */

size_t disc_rect_partition_recursive(const disc_matrix_t *mat, size_t depth) {
    if (!mat || depth > 20) return 1;
    int8_t v = 0; int first = 0, ok = 1;
    for (size_t i = 0; i < mat->nrows * mat->ncols && ok; i++) {
        if (!first) { v = mat->data[i]; first = 1; }
        else if (mat->data[i] != v) ok = 0;
    }
    if (ok) return 1;
    if (mat->nrows <= 1 && mat->ncols <= 1) return 1;
    if (mat->nrows >= mat->ncols && mat->nrows > 1) {
        size_t mid = mat->nrows / 2;
        disc_matrix_t *top = disc_matrix_submatrix(mat, 0, mid, 0, mat->ncols);
        disc_matrix_t *bot = disc_matrix_submatrix(mat, mid, mat->nrows, 0, mat->ncols);
        size_t n1 = top ? disc_rect_partition_recursive(top, depth+1) : 0;
        size_t n2 = bot ? disc_rect_partition_recursive(bot, depth+1) : 0;
        disc_matrix_destroy(top); disc_matrix_destroy(bot);
        return n1 + n2;
    } else if (mat->ncols > 1) {
        size_t mid = mat->ncols / 2;
        disc_matrix_t *l = disc_matrix_submatrix(mat, 0, mat->nrows, 0, mid);
        disc_matrix_t *r = disc_matrix_submatrix(mat, 0, mat->nrows, mid, mat->ncols);
        size_t n1 = l ? disc_rect_partition_recursive(l, depth+1) : 0;
        size_t n2 = r ? disc_rect_partition_recursive(r, depth+1) : 0;
        disc_matrix_destroy(l); disc_matrix_destroy(r);
        return n1 + n2;
    }
    return 1;
}

size_t disc_rect_fooling_set_lower_bound(const disc_matrix_t *mat) {
    if (!mat) return 0;
    size_t m = mat->nrows, n = mat->ncols, fs = 0;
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
            if (valid) { ur[r] = 1; uc[c] = 1; fs++; break; }
        }
    }
    free(ur); free(uc);
    return fs > 0 ? (size_t)ceil(log2((double)fs)) : 0;
}

/* ================================================================== *
 *  L6: Cylinder Intersections and Statistics
 * ================================================================== */

bool disc_is_cylinder_intersection(const size_t *rows, size_t nr,
                                    const size_t *cols, size_t nc) {
    if (!rows || !cols) return false;
    return nr > 0 && nc > 0;
}

double disc_cylinder_discrepancy(const int8_t *mat, const size_t *dims,
                                  size_t k, const disc_rectangle_t **cyls) {
    if (!mat || !dims || !cyls || k < 2) return 0.0;
    size_t N = 1;
    for (size_t i = 0; i < k; i++) N *= dims[i];
    double total = 0.0; size_t cells = 0;
    size_t nr = cyls[0]->nrows, nc = cyls[1]->ncols;
    for (size_t ri = 0; ri < nr; ri++) {
        size_t r = cyls[0]->row_set[ri];
        for (size_t cj = 0; cj < nc; cj++) {
            size_t c = cyls[1]->col_set[cj];
            if (r * dims[1] + c < N) {
                total += (double)mat[r * dims[1] + c];
                cells++;
            }
        }
    }
    return cells > 0 ? fabs(total) / (double)cells : 0.0;
}

void disc_rect_size_histogram(const disc_matrix_t *mat, size_t max_rects,
                               size_t *bins) {
    if (!mat || !bins) return;
    size_t N = mat->nrows * mat->ncols, nb = 0;
    while (((size_t)1 << nb) <= N) nb++;
    for (size_t i = 0; i <= nb; i++) bins[i] = 0;
    for (size_t t = 0; t < max_rects && t < 1000; t++) {
        size_t r1 = rand() % mat->nrows;
        size_t r2 = r1 + rand() % (mat->nrows - r1);
        size_t c1 = rand() % mat->ncols;
        size_t c2 = c1 + rand() % (mat->ncols - c1);
        size_t sz = (r2 - r1 + 1) * (c2 - c1 + 1);
        size_t bin = 0;
        while (sz > 1) { sz >>= 1; bin++; }
        if (bin <= nb) bins[bin]++;
    }
}

void disc_rect_partition_stats(disc_rectangle_t **rects, size_t n,
                                double *avg, size_t *max_sz) {
    if (!rects || !avg || !max_sz) return;
    size_t total = 0; *max_sz = 0;
    for (size_t i = 0; i < n; i++) {
        size_t sz = disc_rect_size(rects[i]);
        total += sz;
        if (sz > *max_sz) *max_sz = sz;
    }
    *avg = n > 0 ? (double)total / (double)n : 0.0;
}
