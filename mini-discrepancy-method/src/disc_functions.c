/**
 * @file disc_functions.c
 * @brief Canonical Communication Function Matrix Generators.
 */
#include "disc_functions.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

static size_t popcount(size_t x) {
    size_t c = 0;
    while (x) { c += (x & 1); x >>= 1; }
    return c;
}

disc_matrix_t *disc_func_disj(size_t n) {
    if (n > 12) n = 12;
    size_t N = (size_t)1 << n;
    disc_matrix_t *mat = disc_matrix_create(N, N);
    if (!mat) return NULL;
    for (size_t x = 0; x < N; x++)
        for (size_t y = 0; y < N; y++)
            mat->data[x * N + y] = ((x & y) == 0) ? 1 : -1;
    return mat;
}

disc_matrix_t *disc_func_ip(size_t n) {
    if (n > 12) n = 12;
    size_t N = (size_t)1 << n;
    disc_matrix_t *mat = disc_matrix_create(N, N);
    if (!mat) return NULL;
    for (size_t x = 0; x < N; x++)
        for (size_t y = 0; y < N; y++)
            mat->data[x * N + y] = (popcount(x & y) & 1) ? -1 : 1;
    return mat;
}

disc_matrix_t *disc_func_gt(size_t n) {
    if (n > 12) n = 12;
    size_t N = (size_t)1 << n;
    disc_matrix_t *mat = disc_matrix_create(N, N);
    if (!mat) return NULL;
    for (size_t x = 0; x < N; x++)
        for (size_t y = 0; y < N; y++)
            mat->data[x * N + y] = (x > y) ? 1 : -1;
    return mat;
}

disc_matrix_t *disc_func_eq(size_t n) {
    if (n > 12) n = 12;
    size_t N = (size_t)1 << n;
    disc_matrix_t *mat = disc_matrix_create(N, N);
    if (!mat) return NULL;
    for (size_t x = 0; x < N; x++)
        for (size_t y = 0; y < N; y++)
            mat->data[x * N + y] = (x == y) ? 1 : -1;
    return mat;
}

disc_matrix_t *disc_func_xor(size_t n) {
    if (n > 12) n = 12;
    size_t N = (size_t)1 << n;
    disc_matrix_t *mat = disc_matrix_create(N, N);
    if (!mat) return NULL;
    for (size_t x = 0; x < N; x++)
        for (size_t y = 0; y < N; y++)
            mat->data[x * N + y] = (popcount(x ^ y) & 1) ? -1 : 1;
    return mat;
}

disc_matrix_t *disc_func_maj(size_t n) {
    if (n > 12) n = 12;
    size_t N = (size_t)1 << n;
    disc_matrix_t *mat = disc_matrix_create(N, N);
    if (!mat) return NULL;
    for (size_t x = 0; x < N; x++)
        for (size_t y = 0; y < N; y++)
            mat->data[x * N + y] = (popcount(x & y) >= n / 2) ? 1 : -1;
    return mat;
}

disc_matrix_t *disc_func_ghd(size_t n) {
    if (n > 12) n = 12;
    size_t N = (size_t)1 << n;
    disc_matrix_t *mat = disc_matrix_create(N, N);
    if (!mat) return NULL;
    size_t threshold = n / 2 + (size_t)floor(sqrt((double)n));
    for (size_t x = 0; x < N; x++)
        for (size_t y = 0; y < N; y++)
            mat->data[x * N + y] = (popcount(x ^ y) >= threshold) ? 1 : -1;
    return mat;
}

disc_matrix_t *disc_from_truth_table(const uint8_t *tt, size_t nr, size_t nc) {
    if (!tt || nr == 0 || nc == 0) return NULL;
    disc_matrix_t *mat = disc_matrix_create(nr, nc);
    if (!mat) return NULL;
    for (size_t i = 0, N = nr * nc; i < N; i++)
        mat->data[i] = tt[i] ? 1 : -1;
    return mat;
}

uint8_t *disc_to_truth_table(const disc_matrix_t *mat) {
    if (!mat) return NULL;
    size_t N = mat->nrows * mat->ncols;
    uint8_t *tt = malloc(N * sizeof(uint8_t));
    if (!tt) return NULL;
    for (size_t i = 0; i < N; i++)
        tt[i] = (mat->data[i] > 0) ? 1 : 0;
    return tt;
}

disc_matrix_t *disc_func_compose(const uint8_t *outer, size_t n,
                                  const disc_matrix_t *g) {
    if (!outer || !g || n > 4 || n == 0) return NULL;
    size_t gr = g->nrows, gc = g->ncols;
    size_t Nr = 1, Nc = 1;
    for (size_t i = 0; i < n; i++) { Nr *= gr; Nc *= gc; }
    disc_matrix_t *mat = disc_matrix_create(Nr, Nc);
    if (!mat) return NULL;
    for (size_t big_r = 0; big_r < Nr; big_r++) {
        size_t rd[4], tmp = big_r;
        for (size_t i = 0; i < n; i++) { rd[i] = tmp % gr; tmp /= gr; }
        for (size_t big_c = 0; big_c < Nc; big_c++) {
            size_t cd[4]; tmp = big_c;
            for (size_t i = 0; i < n; i++) { cd[i] = tmp % gc; tmp /= gc; }
            size_t idx = 0;
            for (size_t i = 0; i < n; i++) {
                int8_t gv = g->data[rd[i] * gc + cd[i]];
                if (gv > 0) idx |= ((size_t)1 << i);
            }
            mat->data[big_r * Nc + big_c] = outer[idx] ? 1 : -1;
        }
    }
    return mat;
}

disc_matrix_t *disc_func_andor_tree(size_t depth) {
    if (depth > 3) depth = 3;
    size_t n_leaves = (size_t)1 << depth;
    size_t N = (size_t)1 << n_leaves;
    disc_matrix_t *mat = disc_matrix_create(N, N);
    if (!mat) return NULL;
    for (size_t x = 0; x < N; x++) {
        for (size_t y = 0; y < N; y++) {
            uint8_t vals[8];
            for (size_t i = 0; i < n_leaves; i++)
                vals[i] = (((x >> i) & 1) && ((y >> i) & 1)) ? 1 : 0;
            size_t nv = n_leaves;
            int is_and = (depth % 2 == 0) ? 1 : 0;
            while (nv > 1) {
                for (size_t i = 0; i < nv / 2; i++) {
                    if (is_and) vals[i] = vals[2*i] && vals[2*i+1];
                    else        vals[i] = vals[2*i] || vals[2*i+1];
                }
                nv /= 2;
                is_and = !is_and;
            }
            mat->data[x * N + y] = vals[0] ? 1 : -1;
        }
    }
    return mat;
}

disc_distribution_t *disc_hard_dist_disj(size_t n) {
    if (n > 12) n = 12;
    size_t N = (size_t)1 << n;
    disc_distribution_t *d = disc_dist_create(N, N);
    if (!d) return NULL;
    for (size_t x = 0; x < N; x++) {
        size_t wx = popcount(x);
        double rw = (wx >= n/4 && wx <= 3*n/4) ? 2.0 : 0.1;
        for (size_t y = 0; y < N; y++) {
            size_t wy = popcount(y);
            size_t ov = popcount(x & y);
            double cw = (wy >= n/4 && wy <= 3*n/4) ? 2.0 : 0.1;
            double ow = (ov > 0 && ov <= n/4) ? 3.0 : 0.5;
            d->probs[x * N + y] = rw * cw * ow;
        }
    }
    disc_dist_normalize(d);
    return d;
}

disc_distribution_t *disc_hard_dist_ip(size_t n) {
    if (n > 12) n = 12;
    size_t N = (size_t)1 << n;
    disc_distribution_t *d = disc_dist_create(N, N);
    if (!d) return NULL;
    disc_dist_uniform(d);
    return d;
}

disc_distribution_t *disc_hard_dist_gt(size_t n) {
    if (n > 12) n = 12;
    size_t N = (size_t)1 << n;
    disc_distribution_t *d = disc_dist_create(N, N);
    if (!d) return NULL;
    for (size_t x = 0; x < N; x++)
        for (size_t y = 0; y < N; y++) {
            size_t diff = (x > y) ? (x - y) : (y - x);
            d->probs[x * N + y] = exp(-0.5 * (double)diff);
        }
    disc_dist_normalize(d);
    return d;
}
