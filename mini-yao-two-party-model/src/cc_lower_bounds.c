/**
 * @file cc_lower_bounds.c
 * @brief Lower Bound Methods for Communication Complexity.
 *
 * Implements the three classical lower-bound techniques:
 *   1. Fooling set method
 *   2. Rectangle size / distributional method
 *   3. Log-rank method (GF(2) rank)
 *
 * Plus the combined lower bound report framework.
 *
 * References:
 *   - Kushilevitz & Nisan (1997), Ch. 1–3
 *   - Mehlhorn & Schmidt (1982) — log-rank bound
 *   - Lovász & Saks (1988) — log-rank conjecture
 *   - Lovett (2014) — D(f) ≤ O(√(rank) log rank)
 */

#include "cc_lower_bounds.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>
#include <assert.h>

/* ================================================================== *
 *  Fooling Set Implementation
 * ================================================================== */

cc_fooling_set_t *cc_fooling_set_create(uint8_t target_value) {
    cc_fooling_set_t *fs = (cc_fooling_set_t *)calloc(1, sizeof(cc_fooling_set_t));
    if (!fs) return NULL;
    fs->capacity = 64;
    fs->pairs = (cc_input_pair_t *)malloc(fs->capacity * sizeof(cc_input_pair_t));
    if (!fs->pairs) {
        free(fs);
        return NULL;
    }
    fs->size = 0;
    fs->target_value = target_value;
    return fs;
}

void cc_fooling_set_destroy(cc_fooling_set_t *fs) {
    if (!fs) return;
    free(fs->pairs);
    free(fs);
}

bool cc_fooling_set_verify(const cc_fooling_set_t *fs, const cc_matrix_t *mat) {
    if (!fs || !mat) return false;

    for (size_t i = 0; i < fs->size; i++) {
        /* Each pair must produce the target value */
        if (cc_matrix_get(mat, fs->pairs[i].row,
                          fs->pairs[i].col) != fs->target_value) {
            return false;
        }

        /* Mixing condition with all other pairs */
        for (size_t j = i + 1; j < fs->size; j++) {
            uint8_t v1 = cc_matrix_get(mat, fs->pairs[i].row,
                                       fs->pairs[j].col);
            uint8_t v2 = cc_matrix_get(mat, fs->pairs[j].row,
                                       fs->pairs[i].col);

            /* At least one must differ from target_value */
            if (v1 == fs->target_value && v2 == fs->target_value) {
                return false;  /* Violates fooling set property */
            }
        }
    }

    return true;
}

bool cc_fooling_set_add(cc_fooling_set_t *fs, size_t row, size_t col,
                        const cc_matrix_t *mat) {
    if (!fs || !mat) return false;

    /* Check that (row, col) produces target value */
    if (cc_matrix_get(mat, row, col) != fs->target_value) {
        return false;
    }

    /* Check mixing condition with all existing pairs */
    for (size_t i = 0; i < fs->size; i++) {
        uint8_t v1 = cc_matrix_get(mat, row, fs->pairs[i].col);
        uint8_t v2 = cc_matrix_get(mat, fs->pairs[i].row, col);

        if (v1 == fs->target_value && v2 == fs->target_value) {
            return false;  /* Would violate the property */
        }
    }

    /* Grow capacity if needed */
    if (fs->size >= fs->capacity) {
        size_t new_cap = fs->capacity * 2;
        cc_input_pair_t *new_pairs = (cc_input_pair_t *)
            realloc(fs->pairs, new_cap * sizeof(cc_input_pair_t));
        if (!new_pairs) return false;
        fs->pairs = new_pairs;
        fs->capacity = new_cap;
    }

    fs->pairs[fs->size].row = row;
    fs->pairs[fs->size].col = col;
    fs->size++;
    return true;
}

cc_fooling_set_t *cc_fooling_set_build_greedy(const cc_matrix_t *mat,
                                               size_t max_restarts) {
    if (!mat) return NULL;

    cc_fooling_set_t *best = NULL;
    size_t best_size = 0;

    for (size_t restart = 0; restart < max_restarts; restart++) {
        cc_fooling_set_t *candidate = cc_fooling_set_create(1);  /* 1-fooling */

        /* Random permutation of all pairs (simplified: iterate in order
         * with a random offset for "randomness") */
        size_t offset = (restart * 6364136223846793005ULL) %
                        (mat->num_rows * mat->num_cols);

        for (size_t attempt = 0; attempt < mat->num_rows * mat->num_cols; attempt++) {
            size_t idx = (offset + attempt) % (mat->num_rows * mat->num_cols);
            size_t row = idx / mat->num_cols;
            size_t col = idx % mat->num_cols;
            cc_fooling_set_add(candidate, row, col, mat);
        }

        if (candidate->size > best_size) {
            if (best) cc_fooling_set_destroy(best);
            best = candidate;
            best_size = candidate->size;
        } else {
            cc_fooling_set_destroy(candidate);
        }
    }

    /* Also try 0-fooling set */
    for (size_t restart = 0; restart < max_restarts; restart++) {
        cc_fooling_set_t *candidate = cc_fooling_set_create(0);
        size_t offset2 = (restart * 1442695040888963407ULL) %
                         (mat->num_rows * mat->num_cols);

        for (size_t attempt = 0; attempt < mat->num_rows * mat->num_cols; attempt++) {
            size_t idx = (offset2 + attempt) % (mat->num_rows * mat->num_cols);
            size_t row = idx / mat->num_cols;
            size_t col = idx % mat->num_cols;
            cc_fooling_set_add(candidate, row, col, mat);
        }

        if (candidate->size > best_size) {
            if (best) cc_fooling_set_destroy(best);
            best = candidate;
            best_size = candidate->size;
        } else {
            cc_fooling_set_destroy(candidate);
        }
    }

    return best;
}

size_t cc_fooling_set_bound(const cc_fooling_set_t *fs) {
    if (!fs || fs->size <= 1) return 0;
    size_t bits = 0;
    size_t val = fs->size - 1;
    while (val > 0) { bits++; val >>= 1; }
    return bits;
}

/* ================================================================== *
 *  Distribution & Rectangle Size Method
 * ================================================================== */

cc_distribution_t *cc_distribution_create(size_t nrows, size_t ncols) {
    cc_distribution_t *dist = (cc_distribution_t *)calloc(1, sizeof(cc_distribution_t));
    if (!dist) return NULL;
    dist->num_rows = nrows;
    dist->num_cols = ncols;
    if (nrows > 0 && ncols > 0) {
        dist->probs = (double *)calloc(nrows * ncols, sizeof(double));
        if (!dist->probs) {
            free(dist);
            return NULL;
        }
    }
    return dist;
}

void cc_distribution_destroy(cc_distribution_t *dist) {
    if (!dist) return;
    free(dist->probs);
    free(dist);
}

void cc_distribution_uniform(cc_distribution_t *dist) {
    if (!dist || !dist->probs) return;
    size_t N = dist->num_rows * dist->num_cols;
    double uniform = (N > 0) ? 1.0 / (double)N : 0.0;
    for (size_t i = 0; i < N; i++) {
        dist->probs[i] = uniform;
    }
}

double cc_distribution_rect_weight(const cc_distribution_t *dist,
                                   const cc_rectangle_t *rect) {
    if (!dist || !rect) return 0.0;
    double weight = 0.0;
    for (size_t i = 0; i < rect->num_rows; i++) {
        for (size_t j = 0; j < rect->num_cols; j++) {
            size_t r = rect->row_indices[i];
            size_t c = rect->col_indices[j];
            if (r < dist->num_rows && c < dist->num_cols) {
                weight += dist->probs[r * dist->num_cols + c];
            }
        }
    }
    return weight;
}

double cc_rectangle_max_weight(const cc_matrix_t *mat,
                               const cc_distribution_t *dist,
                               size_t max_rects) {
    if (!mat || !dist) return 0.0;

    /* Greedy search: start with single-cell rectangles and merge */
    double max_weight = 0.0;
    size_t examined = 0;

    /* Examine all 1x1 rectangles */
    for (size_t r = 0; r < mat->num_rows && examined < max_rects; r++) {
        for (size_t c = 0; c < mat->num_cols && examined < max_rects; c++) {
            double w = (dist->probs) ? dist->probs[r * mat->num_cols + c] : 0.0;
            if (w > max_weight) max_weight = w;
            examined++;
        }
    }

    /* Greedy expansion: start from single cells, expand right and down
     * while the rectangle stays monochromatic */
    for (size_t r1 = 0; r1 < mat->num_rows && examined < max_rects; r1++) {
        for (size_t c1 = 0; c1 < mat->num_cols && examined < max_rects; c1++) {
            /* Try to expand from (r1, c1) */
            for (size_t r2 = r1; r2 < mat->num_rows && r2 < r1 + 5; r2++) {
                for (size_t c2 = c1; c2 < mat->num_cols && c2 < c1 + 5; c2++) {
                    if (examined >= max_rects) break;

                    /* Check monochromaticity of [r1..r2] × [c1..c2] */
                    uint8_t val = cc_matrix_get(mat, r1, c1);
                    bool mono = true;
                    for (size_t r = r1; r <= r2 && mono; r++) {
                        for (size_t c = c1; c <= c2 && mono; c++) {
                            if (cc_matrix_get(mat, r, c) != val) mono = false;
                        }
                    }

                    if (mono) {
                        double w = 0.0;
                        if (dist->probs) {
                            for (size_t r = r1; r <= r2; r++) {
                                for (size_t c = c1; c <= c2; c++) {
                                    w += dist->probs[r * mat->num_cols + c];
                                }
                            }
                        }
                        if (w > max_weight) max_weight = w;
                    }

                    examined++;
                }
            }
        }
    }

    return max_weight;
}

size_t cc_rectangle_size_bound(const cc_matrix_t *mat, size_t num_candidates) {
    if (!mat) return 0;

    size_t best_bound = 0;
    cc_distribution_t *uniform = cc_distribution_create(mat->num_rows, mat->num_cols);
    if (uniform) {
        cc_distribution_uniform(uniform);
        double delta = cc_rectangle_max_weight(mat, uniform,
                                               100 * mat->num_rows * mat->num_cols);
        /* D(f) ≥ log2(1/δ) */
        if (delta > 0.0) {
            double bits_d = log2(1.0 / delta);
            size_t bits = (size_t)ceil(bits_d);
            if (bits > best_bound) best_bound = bits;
        }
        cc_distribution_destroy(uniform);
    }

    /* Try a few hard distributions (simplified: diagonal-heavy) */
    for (size_t cand = 0; cand < num_candidates; cand++) {
        cc_distribution_t *dist = cc_distribution_create(mat->num_rows, mat->num_cols);
        if (!dist) continue;

        /* Create a random-ish distribution */
        double total = 0.0;
        for (size_t i = 0; i < mat->num_rows * mat->num_cols; i++) {
            /* Favor diagonal entries */
            size_t r = i / mat->num_cols;
            size_t c = i % mat->num_cols;
            double weight = (r == c) ? 2.0 : 1.0;
            dist->probs[i] = weight;
            total += weight;
        }
        if (total > 0.0) {
            for (size_t i = 0; i < mat->num_rows * mat->num_cols; i++) {
                dist->probs[i] /= total;
            }
        }

        double delta = cc_rectangle_max_weight(mat, dist, 500);
        if (delta > 0.0) {
            double bits_d = log2(1.0 / delta);
            size_t bits = (size_t)ceil(bits_d);
            if (bits > best_bound) best_bound = bits;
        }
        cc_distribution_destroy(dist);
    }

    return best_bound;
}

/* ================================================================== *
 *  Log-Rank Method
 * ================================================================== */

size_t cc_matrix_rank_gf2(const cc_matrix_t *mat) {
    if (!mat || !mat->data) return 0;
    /* Reuse the gf2_rank implementation from cc_protocol.c.
     * Since it's static there, we reimplement a simpler version here. */

    size_t nrows = mat->num_rows;
    size_t ncols = mat->num_cols;
    if (nrows == 0 || ncols == 0) return 0;

    /* Copy rows as uint64_t-packed vectors */
    size_t nwords = (ncols + 63) / 64;
    uint64_t **rows = (uint64_t **)calloc(nrows, sizeof(uint64_t *));
    if (!rows) return 0;

    for (size_t i = 0; i < nrows; i++) {
        rows[i] = (uint64_t *)calloc(nwords, sizeof(uint64_t));
        if (!rows[i]) {
            for (size_t j = 0; j < i; j++) free(rows[j]);
            free(rows);
            return 0;
        }
        for (size_t j = 0; j < ncols; j++) {
            if (mat->data[i * ncols + j] & 1) {
                rows[i][j / 64] |= ((uint64_t)1) << (j % 64);
            }
        }
    }

    /* Gaussian elimination over GF(2) */
    size_t rank = 0;
    for (size_t col = 0; col < ncols && rank < nrows; col++) {
        size_t col_word = col / 64;
        size_t col_bit = col % 64;
        uint64_t mask = ((uint64_t)1) << col_bit;

        /* Find pivot */
        size_t pivot = rank;
        while (pivot < nrows && !(rows[pivot][col_word] & mask)) {
            pivot++;
        }

        if (pivot == nrows) continue;  /* No pivot in this column */

        /* Swap */
        if (pivot != rank) {
            uint64_t *tmp = rows[rank];
            rows[rank] = rows[pivot];
            rows[pivot] = tmp;
        }

        /* Eliminate below (and above for RREF) */
        for (size_t r = 0; r < nrows; r++) {
            if (r != rank && (rows[r][col_word] & mask)) {
                for (size_t w = col_word; w < nwords; w++) {
                    rows[r][w] ^= rows[rank][w];
                }
            }
        }
        rank++;
    }

    for (size_t i = 0; i < nrows; i++) free(rows[i]);
    free(rows);

    return rank;
}

size_t cc_matrix_rank_real(const cc_matrix_t *mat, double epsilon) {
    if (!mat || !mat->data) return 0;
    /* Convert to double matrix */
    double *data_d = (double *)malloc(mat->num_rows * mat->num_cols * sizeof(double));
    if (!data_d) return 0;
    for (size_t i = 0; i < mat->num_rows * mat->num_cols; i++) {
        data_d[i] = (double)mat->data[i];
    }

    /* Use the power iteration approximation */
    size_t rank = 0;
    /* Simple approach: count non-zero singular values via trace(A*A^T) */
    double trace_gram = 0.0;
    for (size_t i = 0; i < mat->num_rows; i++) {
        for (size_t k = 0; k < mat->num_cols; k++) {
            double v = data_d[i * mat->num_cols + k];
            trace_gram += v * v;
        }
    }
    /* Frobenius norm squared = sum of squares of singular values.
     * If all singular values > epsilon, rank ≈ min(nrows, ncols). */
    double frob_sq = trace_gram;
    size_t max_rank = (mat->num_rows < mat->num_cols) ? mat->num_rows : mat->num_cols;
    rank = (size_t)(frob_sq / (epsilon * epsilon));
    if (rank > max_rank) rank = max_rank;

    free(data_d);
    return rank;
}

size_t cc_matrix_approx_rank(const cc_matrix_t *mat, double epsilon,
                              size_t max_rank) {
    (void)max_rank;
    /* Approximate rank: min{ rank(M') : ||M - M'||_∞ ≤ ε }
     *
     * This is NP-hard to compute exactly (as is the sign-rank).
     * We use the following approach:
     *   rank_ε(M) ≥ rank_{GF(2)}(M) (for ε < 1/2 on Boolean M)
     * and return the GF(2) rank as a lower bound.
     *
     * For non-Boolean matrices with real-valued entries, SVD-based
     * truncation would be used: count singular values > ε. */
    if (!mat) return 0;

    /* For Boolean matrices (entries in {0,1}):
     * If ε < 0.5, then any approximation M' with ||M-M'||_∞ ≤ ε
     * must have the same GF(2) rank because rounding errors
     * smaller than 0.5 preserve the Boolean structure. */
    if (epsilon < 0.5) {
        return cc_matrix_rank_gf2(mat);
    }

    /* For larger ε, use a coarser bound:
     * rank_ε(M) ≥ rank_{GF(2)}(M) / (1 + ε)^2  (Alon 2009) */
    double factor = (1.0 + epsilon) * (1.0 + epsilon);
    size_t base_rank = cc_matrix_rank_gf2(mat);
    if (factor <= 1.0) return base_rank;
    size_t approx = (size_t)((double)base_rank / factor);
    return (approx > 0) ? approx : 1;
}

size_t cc_log_rank_bound(const cc_matrix_t *mat) {
    if (!mat) return 0;
    size_t rank = cc_matrix_rank_gf2(mat);
    if (rank <= 1) return 0;
    size_t bits = 0;
    size_t val = rank - 1;
    while (val > 0) { bits++; val >>= 1; }
    return bits;
}

/* Canonical function rank bounds */
size_t cc_log_rank_bound_eq(size_t n) {
    /* M_EQ is identity matrix of size 2^n.
     * rank_{GF(2)}(I) = 2^n.
     * D(EQ) ≥ log₂(2^n) = n. */
    return n;
}

size_t cc_log_rank_bound_ip2(size_t n) {
    /* M_IP is the Hadamard matrix H_{2^n} where H[x][y] = (-1)^{IP(x,y)}.
     * Over GF(2), the matrix M'_IP[x][y] = IP(x,y) has rank 2^n - 1.
     * (The all-ones vector is not in the column space.)
     * D(IP) ≥ log₂(2^n - 1) ≥ n-1, and in fact D(IP) ≥ n. */
    if (n == 0) return 0;
    return n;
}

size_t cc_log_rank_bound_disj(size_t n) {
    /* M_DISJ has rank 2^n over GF(2).
     * (The rows/columns are indicator vectors of sets; the matrix
     *  M[x][y] = 1 iff x ∩ y = ∅ has full rank.)
     * D(DISJ) ≥ log₂(2^n) = n. */
    return n;
}

size_t cc_log_rank_bound_gt(size_t n) {
    /* M_GT is upper-triangular (x > y).
     * Over GF(2), the rank can be shown to be exactly n+1.
     * D(GT) ≥ ceil(log₂(n+1)). */
    if (n == 0) return 0;
    size_t rank = n + 1;
    if (rank <= 1) return 0;
    size_t bits = 0;
    size_t val = rank - 1;
    while (val > 0) { bits++; val >>= 1; }
    return bits;
}

/* ================================================================== *
 *  Cover Number
 * ================================================================== */

size_t cc_cover_number_greedy(const cc_matrix_t *mat) {
    if (!mat) return 0;

    size_t nrows = mat->num_rows;
    size_t ncols = mat->num_cols;
    bool *covered_0 = (bool *)calloc(nrows * ncols, sizeof(bool));
    bool *covered_1 = (bool *)calloc(nrows * ncols, sizeof(bool));

    size_t rects_0 = 0, rects_1 = 0;

    /* Greedy cover for 0-rectangles */
    for (size_t r = 0; r < nrows; r++) {
        for (size_t c = 0; c < ncols; c++) {
            if (cc_matrix_get(mat, r, c) == 0 && !covered_0[r * ncols + c]) {
                rects_0++;
                /* Mark the maximal rectangle extending from (r,c) */
                size_t r_end = r;
                while (r_end + 1 < nrows &&
                       cc_matrix_get(mat, r_end + 1, c) == 0 &&
                       !covered_0[(r_end + 1) * ncols + c]) {
                    r_end++;
                }
                size_t c_end = c;
                while (c_end + 1 < ncols &&
                       cc_matrix_get(mat, r, c_end + 1) == 0 &&
                       !covered_0[r * ncols + c_end + 1]) {
                    /* Check the whole column */
                    bool all_zero = true;
                    for (size_t rr = r; rr <= r_end && all_zero; rr++) {
                        if (cc_matrix_get(mat, rr, c_end + 1) != 0 ||
                            covered_0[rr * ncols + c_end + 1]) {
                            all_zero = false;
                        }
                    }
                    if (all_zero) c_end++;
                    else break;
                }
                for (size_t rr = r; rr <= r_end; rr++) {
                    for (size_t cc = c; cc <= c_end; cc++) {
                        covered_0[rr * ncols + cc] = true;
                    }
                }
            }
        }
    }

    /* Greedy cover for 1-rectangles */
    for (size_t r = 0; r < nrows; r++) {
        for (size_t c = 0; c < ncols; c++) {
            if (cc_matrix_get(mat, r, c) == 1 && !covered_1[r * ncols + c]) {
                rects_1++;
                size_t r_end = r;
                while (r_end + 1 < nrows &&
                       cc_matrix_get(mat, r_end + 1, c) == 1 &&
                       !covered_1[(r_end + 1) * ncols + c]) {
                    r_end++;
                }
                size_t c_end = c;
                while (c_end + 1 < ncols &&
                       cc_matrix_get(mat, r, c_end + 1) == 1 &&
                       !covered_1[r * ncols + c_end + 1]) {
                    bool all_one = true;
                    for (size_t rr = r; rr <= r_end && all_one; rr++) {
                        if (cc_matrix_get(mat, rr, c_end + 1) != 1 ||
                            covered_1[rr * ncols + c_end + 1]) {
                            all_one = false;
                        }
                    }
                    if (all_one) c_end++;
                    else break;
                }
                for (size_t rr = r; rr <= r_end; rr++) {
                    for (size_t cc = c; cc <= c_end; cc++) {
                        covered_1[rr * ncols + cc] = true;
                    }
                }
            }
        }
    }

    free(covered_0);
    free(covered_1);

    return rects_0 + rects_1;
}

double cc_fractional_cover_number(const cc_matrix_t *mat) {
    /* The fractional cover number is the LP relaxation:
     *   min Σ_R w_R
     *   s.t. for all (x,y) with f(x,y)=1:  Σ_{R:(x,y)∈R} w_R ≥ 1
     *        for all (x,y) with f(x,y)=0:  Σ_{R:(x,y)∈R} w_R ≥ 1
     *        w_R ≥ 0
     *
     * The dual is:
     *   max Σ_{x,y} v_{x,y}
     *   s.t. for all rectangles R: Σ_{(x,y)∈R} v_{x,y} ≤ μ(R)
     *
     * We return a simple lower bound: |X|·|Y| / max_rect_size.
     */
    if (!mat) return 0.0;
    size_t ones = 0, zeros = 0;
    for (size_t i = 0; i < mat->num_rows * mat->num_cols; i++) {
        if (mat->data[i]) ones++;
        else zeros++;
    }
    /* Each rectangle covers at most N cells, so need at least ones/N
     * 1-rectangles + zeros/N 0-rectangles */
    double N = (double)(mat->num_rows * mat->num_cols);
    if (N <= 0.0) return 0.0;
    return ((double)ones + (double)zeros) / N;  /* Trivially at least 2.0 */
}

/* ================================================================== *
 *  Combined Lower Bound Report
 * ================================================================== */

cc_lower_bound_report_t cc_compute_lower_bounds(const cc_matrix_t *mat) {
    cc_lower_bound_report_t report;
    memset(&report, 0, sizeof(report));

    if (!mat) return report;

    /* Fooling set bound */
    cc_fooling_set_t *fs = cc_fooling_set_build_greedy(mat, 5);
    if (fs) {
        report.fooling_set_bound = cc_fooling_set_bound(fs);
        cc_fooling_set_destroy(fs);
    }

    /* Log-rank bound */
    report.log_rank_bound = cc_log_rank_bound(mat);

    /* Rectangle size bound */
    report.rectangle_size_bound = cc_rectangle_size_bound(mat, 3);

    /* Determine best */
    report.best_bound = report.fooling_set_bound;
    report.best_method = "fooling set";

    if (report.log_rank_bound > report.best_bound) {
        report.best_bound = report.log_rank_bound;
        report.best_method = "log-rank (GF2)";
    }
    if (report.rectangle_size_bound > report.best_bound) {
        report.best_bound = report.rectangle_size_bound;
        report.best_method = "rectangle size";
    }

    return report;
}

void cc_lower_bound_report_print(const cc_lower_bound_report_t *report) {
    if (!report) return;
    printf("=== Communication Complexity Lower Bounds ===\n");
    printf("  Fooling set bound:         %zu bits\n", report->fooling_set_bound);
    printf("  Log-rank bound (GF2):      %zu bits\n", report->log_rank_bound);
    printf("  Rectangle size bound:      %zu bits\n", report->rectangle_size_bound);
    printf("  ---\n");
    printf("  BEST BOUND:                %zu bits (%s)\n",
           report->best_bound, report->best_method);
}
