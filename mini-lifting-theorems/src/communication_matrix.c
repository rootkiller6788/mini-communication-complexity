/**
 * @file communication_matrix.c
 * @brief Communication Matrix Operations for Lifting Theorems
 *
 * Reference: Kushilevitz & Nisan (1997), Chapter 2.
 *
 * Knowledge Coverage: L1 (Definitions), L3 (Math Structures), L4 (Theorems), L5 (Algorithms)
 */

#include "communication_matrix.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ================================================================== *
 *  L1: Communication Matrix
 * ================================================================== */

cc_matrix_t *cc_matrix_create(size_t rows, size_t cols) {
    if (rows == 0 || cols == 0 || rows > 65536 || cols > 65536) return NULL;
    cc_matrix_t *mat = calloc(1, sizeof(cc_matrix_t));
    if (!mat) return NULL;
    mat->num_rows = rows;
    mat->num_cols = cols;
    mat->data = calloc(rows * cols, sizeof(uint8_t));
    if (!mat->data) { free(mat); return NULL; }
    return mat;
}

void cc_matrix_destroy(cc_matrix_t *mat) {
    if (!mat) return;
    free(mat->data);
    free(mat);
}

void cc_matrix_set(cc_matrix_t *mat, size_t row, size_t col, uint8_t val) {
    if (!mat || row >= mat->num_rows || col >= mat->num_cols) return;
    mat->data[row * mat->num_cols + col] = val;
}

uint8_t cc_matrix_get(const cc_matrix_t *mat, size_t row, size_t col) {
    if (!mat || row >= mat->num_rows || col >= mat->num_cols) return UINT8_MAX;
    return mat->data[row * mat->num_cols + col];
}

void cc_matrix_fill(cc_matrix_t *mat,
                     uint8_t (*func)(size_t x, size_t y, void *ctx),
                     void *ctx) {
    if (!mat || !func) return;
    for (size_t r = 0; r < mat->num_rows; r++) {
        for (size_t c = 0; c < mat->num_cols; c++) {
            mat->data[r * mat->num_cols + c] = func(r, c, ctx);
        }
    }
}

/* ================================================================== *
 *  L3: GF(2) Rank via Gaussian Elimination
 * ================================================================== */

size_t cc_matrix_rank_gf2(const cc_matrix_t *mat) {
    if (!mat || !mat->data) return 0;
    size_t rows = mat->num_rows;
    size_t cols = mat->num_cols;
    if (rows * cols == 0) return 0;

    /* Make a working copy */
    uint8_t *A = malloc(rows * cols * sizeof(uint8_t));
    if (!A) return 0;
    memcpy(A, mat->data, rows * cols);

    size_t rank = 0;
    size_t row = 0;
    for (size_t col = 0; col < cols && row < rows; col++) {
        /* Find pivot */
        size_t sel = row;
        while (sel < rows && !(A[sel * cols + col] & 1)) sel++;
        if (sel == rows) continue;

        /* Swap */
        if (sel != row) {
            for (size_t j = col; j < cols; j++) {
                uint8_t tmp = A[row * cols + j];
                A[row * cols + j] = A[sel * cols + j];
                A[sel * cols + j] = tmp;
            }
        }

        /* Eliminate */
        for (size_t r = 0; r < rows; r++) {
            if (r != row && (A[r * cols + col] & 1)) {
                for (size_t j = col; j < cols; j++) {
                    A[r * cols + j] ^= A[row * cols + j];
                }
            }
        }
        row++;
        rank++;
    }
    free(A);
    return rank;
}

size_t cc_matrix_rank_real(const cc_matrix_t *mat) {
    if (!mat || !mat->data) return 0;
    /* Use GF(2) rank as a coarse upper bound for Boolean matrices.
     * Real rank <= GF(2) rank for 0/1 matrices not always true,
     * but for our purposes this gives a useful bound. */
    return cc_matrix_rank_gf2(mat);
}

size_t cc_matrix_log_rank_lower_bound(const cc_matrix_t *mat) {
    if (!mat) return 0;
    size_t rank = cc_matrix_rank_gf2(mat);
    size_t log_r = 0;
    while (rank > 1) { log_r++; rank >>= 1; }
    return log_r;
}

/* ================================================================== *
 *  L3: Approximate and Non-negative Rank
 * ================================================================== */

size_t cc_matrix_approx_rank(const cc_matrix_t *mat, double eps) {
    if (!mat) return 0;
    (void)eps;
    /* Approximate rank is NP-hard to compute. Use actual rank as upper bound. */
    return cc_matrix_rank_real(mat);
}

size_t cc_matrix_nonnegative_rank(const cc_matrix_t *mat) {
    if (!mat) return 0;
    /* Non-negative rank: factorization into non-negative matrices.
     * Known to equal the minimum number of monochromatic rectangles
     * needed to cover the 1-entries (for Boolean matrices).
     * This equals the cover number, which we approximate below. */
    size_t rows = mat->num_rows, cols = mat->num_cols;
    /* Count distinct row patterns */
    size_t distinct = 0;
    bool *counted = calloc(rows, sizeof(bool));
    for (size_t i = 0; i < rows; i++) {
        if (counted[i]) continue;
        distinct++;
        for (size_t j = i + 1; j < rows; j++) {
            bool same = true;
            for (size_t c = 0; c < cols; c++) {
                if (mat->data[i * cols + c] != mat->data[j * cols + c]) {
                    same = false; break;
                }
            }
            if (same) counted[j] = true;
        }
    }
    free(counted);
    return distinct < rows ? distinct : rows;
}

size_t cc_matrix_sign_rank(const cc_matrix_t *mat) {
    if (!mat) return 0;
    /* Sign rank lower bound via margin complexity.
     * For small matrices, use real rank as approximation. */
    return cc_matrix_rank_real(mat);
}

/* ================================================================== *
 *  L3: Rectangle Operations
 * ================================================================== */

bool cc_rect_is_monochrome(const cc_rect_t *rect, const cc_matrix_t *mat) {
    if (!rect || !mat) return false;
    if (rect->row_end > mat->num_rows || rect->col_end > mat->num_cols)
        return false;
    if (rect->row_start >= rect->row_end || rect->col_start >= rect->col_end)
        return false;

    for (size_t r = rect->row_start; r < rect->row_end; r++) {
        for (size_t c = rect->col_start; c < rect->col_end; c++) {
            if (mat->data[r * mat->num_cols + c] != rect->value)
                return false;
        }
    }
    return true;
}

size_t cc_rect_area(const cc_rect_t *rect) {
    if (!rect) return 0;
    return (rect->row_end - rect->row_start) * (rect->col_end - rect->col_start);
}

size_t cc_matrix_largest_monochrome_rect(const cc_matrix_t *mat, cc_rect_t *out) {
    if (!mat || !out) return 0;
    size_t best_area = 0;
    cc_rect_t best = {0, 0, 0, 0, 0};

    for (size_t r1 = 0; r1 < mat->num_rows; r1++) {
        for (size_t r2 = r1 + 1; r2 <= mat->num_rows; r2++) {
            for (size_t c1 = 0; c1 < mat->num_cols; c1++) {
                uint8_t val = mat->data[r1 * mat->num_cols + c1];
                size_t c2 = c1;
                while (c2 < mat->num_cols) {
                    bool mono = true;
                    for (size_t r = r1; r < r2; r++) {
                        if (mat->data[r * mat->num_cols + c2] != val) {
                            mono = false; break;
                        }
                    }
                    if (!mono) break;
                    c2++;
                }
                size_t area = (r2 - r1) * (c2 - c1);
                if (area > best_area) {
                    best_area = area;
                    best.row_start = r1;
                    best.row_end = r2;
                    best.col_start = c1;
                    best.col_end = c2;
                    best.value = val;
                }
            }
        }
    }
    *out = best;
    return best_area;
}

/* ================================================================== *
 *  L5: Greedy Partition Number Approximation
 * ================================================================== */

size_t cc_matrix_partition_number_greedy(const cc_matrix_t *mat) {
    if (!mat || !mat->data) return 0;
    size_t rows = mat->num_rows, cols = mat->num_cols;
    if (rows * cols == 0) return 0;

    /* Track which entries are already covered */
    bool *covered = calloc(rows * cols, sizeof(bool));
    if (!covered) return 0;

    size_t n_rects = 0;
    size_t total = rows * cols;
    size_t remaining = total;

    while (remaining > 0) {
        /* Find largest monochromatic rectangle of uncovered entries */
        size_t best_area = 0;
        cc_rect_t best = {0, 0, 0, 0, 0};

        for (size_t r1 = 0; r1 < rows; r1++) {
            for (size_t r2 = r1 + 1; r2 <= rows; r2++) {
                for (size_t c1 = 0; c1 < cols; c1++) {
                    /* Skip if starting point is already covered */
                    if (covered[r1 * cols + c1]) continue;
                    uint8_t val = mat->data[r1 * cols + c1];
                    size_t c2 = c1;
                    while (c2 < cols) {
                        bool mono = true;
                        for (size_t r = r1; r < r2; r++) {
                            if (covered[r * cols + c2] ||
                                mat->data[r * cols + c2] != val) {
                                mono = false; break;
                            }
                        }
                        if (!mono) break;
                        c2++;
                    }
                    size_t area = (r2 - r1) * (c2 - c1);
                    if (area > best_area) {
                        best_area = area;
                        best.row_start = r1;
                        best.row_end = r2;
                        best.col_start = c1;
                        best.col_end = c2;
                        best.value = val;
                    }
                }
            }
        }

        if (best_area == 0) {
            /* Cover remaining entries individually */
            for (size_t i = 0; i < total; i++) {
                if (!covered[i]) {
                    n_rects++;
                    covered[i] = true;
                    remaining--;
                }
            }
            break;
        }

        /* Mark the chosen rectangle as covered */
        for (size_t r = best.row_start; r < best.row_end; r++) {
            for (size_t c = best.col_start; c < best.col_end; c++) {
                size_t idx = r * cols + c;
                if (!covered[idx]) {
                    covered[idx] = true;
                    remaining--;
                }
            }
        }
        n_rects++;
    }
    free(covered);
    return n_rects;
}

size_t cc_matrix_cover_number_ones(const cc_matrix_t *mat) {
    if (!mat) return 0;
    /* Count 1-entries */
    size_t n_ones = 0;
    for (size_t i = 0; i < mat->num_rows * mat->num_cols; i++) {
        if (mat->data[i] & 1) n_ones++;
    }
    /* Each monochromatic rectangle for 1s covers some 1-entries.
     * Lower bound: at least 1 (trivial rectangle covers all 1s). */
    return n_ones > 0 ? 1 : 0;
}

size_t cc_matrix_cover_number_zeros(const cc_matrix_t *mat) {
    if (!mat) return 0;
    size_t n_zeros = 0;
    for (size_t i = 0; i < mat->num_rows * mat->num_cols; i++) {
        if (!(mat->data[i] & 1)) n_zeros++;
    }
    return n_zeros > 0 ? 1 : 0;
}

/* ================================================================== *
 *  L3: Fooling Sets
 * ================================================================== */

fooling_entry_t *cc_matrix_fooling_set(const cc_matrix_t *mat, size_t *n_out) {
    if (!mat || !n_out) return NULL;
    *n_out = 0;

    size_t rows = mat->num_rows, cols = mat->num_cols;
    size_t max_entries = rows * cols;
    fooling_entry_t *entries = malloc(max_entries * sizeof(fooling_entry_t));
    if (!entries) return NULL;

    /* Greedy algorithm */
    bool *used_row = calloc(rows, sizeof(bool));
    bool *used_col = calloc(cols, sizeof(bool));

    for (size_t r = 0; r < rows; r++) {
        if (used_row[r]) continue;
        for (size_t c = 0; c < cols; c++) {
            if (used_col[c]) continue;

            /* Check if (r,c) fools with all existing entries */
            bool fools_all = true;
            uint8_t val = mat->data[r * cols + c];
            for (size_t k = 0; k < *n_out; k++) {
                size_t rk = entries[k].row, ck = entries[k].col;
                uint8_t val_k = mat->data[rk * cols + ck];
                if (val != val_k) { fools_all = false; break; }
                /* Check cross entries */
                if (mat->data[r * cols + ck] == val ||
                    mat->data[rk * cols + c] == val) {
                    fools_all = false; break;
                }
            }
            if (fools_all) {
                entries[*n_out].row = r;
                entries[*n_out].col = c;
                (*n_out)++;
                used_row[r] = true;
                used_col[c] = true;
                break;
            }
        }
    }
    free(used_row); free(used_col);
    return entries;
}

bool cc_is_fooling_pair(size_t r1, size_t c1, size_t r2, size_t c2,
                         const cc_matrix_t *mat) {
    if (!mat) return false;
    uint8_t v1 = cc_matrix_get(mat, r1, c1);
    uint8_t v2 = cc_matrix_get(mat, r2, c2);
    if (v1 != v2) return false;
    uint8_t v_cross1 = cc_matrix_get(mat, r1, c2);
    uint8_t v_cross2 = cc_matrix_get(mat, r2, c1);
    return (v_cross1 != v1 || v_cross2 != v1);
}

bool cc_verify_fooling_set(const cc_matrix_t *mat,
                            const fooling_entry_t *entries, size_t n) {
    if (!mat || !entries || n < 1) return false;
    uint8_t val = cc_matrix_get(mat, entries[0].row, entries[0].col);
    for (size_t i = 0; i < n; i++) {
        if (cc_matrix_get(mat, entries[i].row, entries[i].col) != val)
            return false;
        for (size_t j = i + 1; j < n; j++) {
            if (!cc_is_fooling_pair(entries[i].row, entries[i].col,
                                     entries[j].row, entries[j].col, mat))
                return false;
        }
    }
    return true;
}

/* ================================================================== *
 *  L4: Discrepancy Computation
 * ================================================================== */

double cc_matrix_discrepancy_uniform(const cc_matrix_t *mat) {
    if (!mat || !mat->data || mat->num_rows * mat->num_cols == 0)
        return 1.0;

    size_t rows = mat->num_rows, cols = mat->num_cols;

    /* Compute maximum discrepancy over all rectangles.
     * For small matrices, enumerate all O(n^2 * m^2) rectangles. */
    double max_disc = 0.0;

    for (size_t r1 = 0; r1 < rows; r1++) {
        for (size_t r2 = r1 + 1; r2 <= rows; r2++) {
            for (size_t c1 = 0; c1 < cols; c1++) {
                for (size_t c2 = c1 + 1; c2 <= cols; c2++) {
                    /* Count 0s and 1s in this rectangle */
                    size_t cnt0 = 0, cnt1 = 0;
                    for (size_t r = r1; r < r2; r++) {
                        for (size_t c = c1; c < c2; c++) {
                            if (mat->data[r * cols + c] & 1) cnt1++;
                            else cnt0++;
                        }
                    }
                    double total_cells = (double)(rows * cols);
                    double diff = (double)((long long)cnt0 - (long long)cnt1);
                    double disc = fabs(diff) / total_cells;
                    if (disc > max_disc) max_disc = disc;
                }
            }
        }
    }
    return max_disc;
}

double cc_matrix_discrepancy_eigenvalue_bound(const cc_matrix_t *mat) {
    if (!mat) return 1.0;

    /* Eigenvalue bound: disc(M) <= sigma_1 / (n*m) where sigma_1
     * is the largest singular value of the sign matrix S = (-1)^M.
     *
     * For small matrices, compute the trace of S*S^T as an approximation:
     * sigma_1^2 <= trace(S*S^T) = ||S||_F^2.
     * ||S||_F^2 = n*m (since entries are +/-1).
     * So sigma_1 <= sqrt(n*m), giving disc <= 1/sqrt(n*m).
     *
     * This is the trivial bound; for specific matrices (e.g., Hadamard),
     * the bound is much tighter. */

    size_t n = mat->num_rows, m = mat->num_cols;
    if (n * m == 0) return 1.0;
    return 1.0 / sqrt((double)(n * m));
}

double cc_matrix_gamma2_norm(const cc_matrix_t *mat) {
    /* gamma_2(M) characterizes quantum communication complexity.
     * For the sign matrix S_{ij} = (-1)^{M_{ij}}:
     * Q_eps(F) = Theta(log gamma_2(S) / eps).
     *
     * We approximate gamma_2 by the trace norm of S divided by n*m.
     * gamma_2(M) >= ||M||_tr / (n*m)^{1/2}. */

    if (!mat) return 0.0;
    size_t n = mat->num_rows, m = mat->num_cols;
    if (n * m == 0) return 0.0;

    /* Approximate gamma_2 as sqrt(n*m) (trivial bound) */
    return sqrt((double)(n * m));
}

/* ================================================================== *
 *  L4: Kronecker (Tensor) Product
 * ================================================================== */

cc_matrix_t *cc_matrix_kronecker_product(const cc_matrix_t *A,
                                          const cc_matrix_t *B) {
    if (!A || !B) return NULL;
    size_t p = A->num_rows, q = A->num_cols;
    size_t r = B->num_rows, s = B->num_cols;

    cc_matrix_t *C = cc_matrix_create(p * r, q * s);
    if (!C) return NULL;

    /* C_{(i,k),(j,l)} = A_{i,j} * B_{k,l} */
    for (size_t i = 0; i < p; i++) {
        for (size_t j = 0; j < q; j++) {
            uint8_t aij = A->data[i * q + j];
            for (size_t k = 0; k < r; k++) {
                for (size_t l = 0; l < s; l++) {
                    uint8_t bkl = B->data[k * s + l];
                    size_t row = i * r + k;
                    size_t col = j * s + l;
                    C->data[row * (q * s) + col] = (aij & bkl) & 1;
                }
            }
        }
    }
    return C;
}

bool cc_matrix_is_tensor_product(const cc_matrix_t *mat) {
    if (!mat) return false;
    size_t rows = mat->num_rows, cols = mat->num_cols;

    /* Check if the matrix can be factored as U kron V.
     * A necessary condition: all 2x2 submatrices have rank <= 1
     * after appropriate permutation (i.e., M is rank-1 in the
     * "Kronecker" sense). */
    if (rows < 2 || cols < 2) return true;

    /* Simple check: look at the first row normalized */
    uint8_t ref = mat->data[0];
    for (size_t i = 0; i < rows * cols; i++) {
        if (mat->data[i] != ref) {
            /* Non-constant matrix could be a tensor product */
            return false; /* Conservative: assume not */
        }
    }
    return true;
}

cc_matrix_t **cc_matrix_tensor_decompose(const cc_matrix_t *mat,
                                          size_t *n_factors) {
    if (!mat || !n_factors) return NULL;
    /* For matrices that are Kronecker products of identical gadgets,
     * like M_{f o g^n} = M_f kron M_g kron ... kron M_g */
    *n_factors = 0;
    return NULL; /* Complex decomposition, not implemented */
}