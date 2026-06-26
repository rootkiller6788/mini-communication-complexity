/**
 * @file fooling_set.c
 * @brief Fooling Set Method -- Implementation.
 *
 * Implements fooling set construction, verification, and
 * bound computation for communication complexity lower bounds.
 *
 * References:
 *   - Yao (1979), "Some Complexity Questions"
 *   - Kushilevitz & Nisan (1997), Section 2.4
 */

#include "fooling_set.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>

/* ================================================================== *
 *  Fooling Set Core Operations
 * ================================================================== */

fooling_set_t *fooling_set_create(size_t capacity, int target_value) {
    fooling_set_t *fs = (fooling_set_t *)calloc(1, sizeof(fooling_set_t));
    if (!fs) return NULL;
    fs->capacity = capacity;
    fs->size = 0;
    fs->target_value = target_value;
    fs->pairs = (fooling_pair_t *)calloc(capacity, sizeof(fooling_pair_t));
    if (!fs->pairs && capacity > 0) { free(fs); return NULL; }
    return fs;
}

void fooling_set_destroy(fooling_set_t *fs) {
    if (!fs) return;
    free(fs->pairs);
    free(fs);
}

bool fooling_set_add(fooling_set_t *fs, size_t x, size_t y, int val) {
    if (!fs || fs->size >= fs->capacity) return false;
    if (val != fs->target_value) return false;
    fs->pairs[fs->size].x_index = x;
    fs->pairs[fs->size].y_index = y;
    fs->pairs[fs->size].value = val;
    fs->size++;
    return true;
}

bool fooling_set_verify(const fooling_set_t *fs, const pm1_matrix_t *mat) {
    if (!fs || !mat) return false;
    int b = fs->target_value;
    int b_pm1 = (b == 1) ? 1 : -1;

    for (size_t i = 0; i < fs->size; i++) {
        if (pm1_matrix_get(mat, fs->pairs[i].x_index,
                           fs->pairs[i].y_index) != b_pm1)
            return false;
    }

    for (size_t i = 0; i < fs->size; i++) {
        for (size_t j = i + 1; j < fs->size; j++) {
            int8_t c1 = pm1_matrix_get(mat, fs->pairs[i].x_index,
                                        fs->pairs[j].y_index);
            int8_t c2 = pm1_matrix_get(mat, fs->pairs[j].x_index,
                                        fs->pairs[i].y_index);
            if (c1 == b_pm1 && c2 == b_pm1)
                return false;
        }
    }
    return true;
}

size_t fooling_set_bound(const fooling_set_t *fs) {
    if (!fs || fs->size <= 1) return 0;
    size_t bits = 0;
    size_t v = fs->size - 1;
    while (v > 0) { bits++; v >>= 1; }
    return bits;
}

/* ================================================================== *
 *  Greedy Fooling Set Construction
 * ================================================================== */

fooling_set_t *fooling_set_find_greedy(const pm1_matrix_t *mat) {
    if (!mat) return NULL;
    size_t m = mat->nrows, n = mat->ncols;
    size_t max_size = (m < n) ? m : n;
    fooling_set_t *fs = fooling_set_create(max_size, 1);
    if (!fs) return NULL;

    bool *used_rows = (bool *)calloc(m, sizeof(bool));
    bool *used_cols = (bool *)calloc(n, sizeof(bool));
    if (!used_rows || !used_cols) {
        free(used_rows); free(used_cols);
        fooling_set_destroy(fs); return NULL;
    }

    for (size_t i = 0; i < m && fs->size < max_size; i++) {
        for (size_t j = 0; j < n && fs->size < max_size; j++) {
            if (pm1_matrix_get(mat, i, j) > 0) {
                if (!used_rows[i] && !used_cols[j]) {
                    fooling_set_add(fs, i, j, 1);
                    used_rows[i] = true;
                    used_cols[j] = true;
                }
            }
        }
    }

    free(used_rows); free(used_cols);

    if (fs->size == 0) {
        fs->target_value = 0;
        bool *urows2 = (bool *)calloc(m, sizeof(bool));
        bool *ucols2 = (bool *)calloc(n, sizeof(bool));
        if (urows2 && ucols2) {
            for (size_t i = 0; i < m && fs->size < max_size; i++) {
                for (size_t j = 0; j < n && fs->size < max_size; j++) {
                    if (pm1_matrix_get(mat, i, j) < 0) {
                        if (!urows2[i] && !ucols2[j]) {
                            fooling_set_add(fs, i, j, 0);
                            urows2[i] = true;
                            ucols2[j] = true;
                        }
                    }
                }
            }
        }
        free(urows2); free(ucols2);
    }
    return fs;
}

/* ================================================================== *
 *  Canonical Fooling Sets
 * ================================================================== */

fooling_set_t *fooling_set_eq(size_t n) {
    if (n > 16) n = 16;
    size_t N = (size_t)1 << n;
    fooling_set_t *fs = fooling_set_create(N, 1);
    if (!fs) return NULL;
    for (size_t i = 0; i < N; i++)
        fooling_set_add(fs, i, i, 1);
    return fs;
}

fooling_set_t *fooling_set_disj(size_t n) {
    if (n > 16) n = 16;
    size_t N = (size_t)1 << n;
    fooling_set_t *fs = fooling_set_create(N, 1);
    if (!fs) return NULL;
    for (size_t i = 0; i < N; i++) {
        size_t complement = (~i) & (N - 1);
        fooling_set_add(fs, i, complement, 1);
    }
    return fs;
}

fooling_set_t *fooling_set_ip(size_t n) {
    if (n > 16) n = 16;
    size_t N = (size_t)1 << n;
    fooling_set_t *fs = fooling_set_create(N, 1);
    if (!fs) return NULL;
    for (size_t i = 0; i < n && i < N; i++)
        fooling_set_add(fs, (size_t)1 << i, (size_t)1 << i, 1);
    return fs;
}

fooling_set_t *fooling_set_gt(size_t n) {
    fooling_set_t *fs = fooling_set_create(n + 1, 0);
    if (!fs) return NULL;
    for (size_t k = 0; k <= n && k <= 63; k++) {
        size_t val = (k == 0) ? 0 : (((size_t)1 << k) - 1);
        fooling_set_add(fs, val, val, 0);
    }
    return fs;
}

/* ================================================================== *
 *  k-Fooling Sets
 * ================================================================== */

k_fooling_set_t *k_fooling_set_create(size_t capacity, int target_value,
                                       size_t k) {
    k_fooling_set_t *kfs = (k_fooling_set_t *)calloc(1,
        sizeof(k_fooling_set_t));
    if (!kfs) return NULL;
    kfs->base.capacity = capacity;
    kfs->base.size = 0;
    kfs->base.target_value = target_value;
    kfs->base.pairs = (fooling_pair_t *)calloc(capacity,
        sizeof(fooling_pair_t));
    if (!kfs->base.pairs && capacity > 0) { free(kfs); return NULL; }
    kfs->k = k;
    return kfs;
}

void k_fooling_set_destroy(k_fooling_set_t *kfs) {
    if (!kfs) return;
    free(kfs->base.pairs);
    free(kfs);
}

size_t k_fooling_set_bound(const k_fooling_set_t *kfs) {
    if (!kfs || kfs->base.size == 0) return 0;
    size_t effective_size = kfs->base.size / (kfs->k + 1);
    if (effective_size <= 1) return 0;
    size_t bits = 0;
    size_t v = effective_size - 1;
    while (v > 0) { bits++; v >>= 1; }
    return bits;
}

/* ================================================================== *
 *  Fooling Set vs Rank Relationship
 * ================================================================== */

size_t fooling_set_rank_relation(size_t fooling_set_size, size_t rank) {
    if (rank + 1 >= fooling_set_size)
        return (rank + 1) - fooling_set_size;
    return 0;
}

fooling_rank_comparison_t fooling_rank_compare(size_t fooling_size,
                                                size_t gf2_rank) {
    fooling_rank_comparison_t cmp;
    memset(&cmp, 0, sizeof(cmp));
    cmp.fooling_set_size = fooling_size;
    cmp.gf2_rank = gf2_rank;

    if (fooling_size > 1) {
        size_t bits = 0;
        size_t v = fooling_size - 1;
        while (v > 0) { bits++; v >>= 1; }
        cmp.fooling_bound = bits;
    }
    if (gf2_rank > 1) {
        size_t bits = 0;
        size_t v = gf2_rank - 1;
        while (v > 0) { bits++; v >>= 1; }
        cmp.log_rank_bound = bits;
    }
    if (cmp.log_rank_bound > 0)
        cmp.fooling_vs_logrank = (double)cmp.fooling_bound
                              / (double)cmp.log_rank_bound;
    return cmp;
}
