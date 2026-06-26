/**
 * @file communication_matrix.h
 * @brief Communication Matrices for Lifting Theorems
 *
 * Reference: Kushilevitz & Nisan (1997), "Communication Complexity", Ch.2.
 *
 * The communication matrix M_F of a two-party function F: X x Y -> {0,1}
 * is a |X| x |Y| matrix where M_F[x][y] = F(x,y).
 *
 * For composed functions F = f o g^n, the matrix has special structure
 * that lifting theorems exploit.
 *
 * Knowledge Coverage: L1 (Definitions), L3 (Math Structures), L4 (Theorems)
 */

#ifndef COMMUNICATION_MATRIX_H
#define COMMUNICATION_MATRIX_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  L1: Communication Matrix
 * ------------------------------------------------------------------ */

typedef struct {
    size_t   num_rows;
    size_t   num_cols;
    uint8_t *data;
} cc_matrix_t;

cc_matrix_t *cc_matrix_create(size_t rows, size_t cols);
void cc_matrix_destroy(cc_matrix_t *mat);
void cc_matrix_set(cc_matrix_t *mat, size_t row, size_t col, uint8_t val);
uint8_t cc_matrix_get(const cc_matrix_t *mat, size_t row, size_t col);
void cc_matrix_fill(cc_matrix_t *mat,
                     uint8_t (*func)(size_t x, size_t y, void *ctx),
                     void *ctx);

/* ------------------------------------------------------------------ *
 *  L3: Matrix Rank Computations
 * ------------------------------------------------------------------ */

/**
 * Compute GF(2) rank via Gaussian elimination. O(min(r,c)*r*c).
 */
size_t cc_matrix_rank_gf2(const cc_matrix_t *mat);

/**
 * Compute real rank via Gaussian elimination with partial pivoting.
 * Treats 0 as 0.0, non-zero as 1.0 for conversion.
 */
size_t cc_matrix_rank_real(const cc_matrix_t *mat);

/**
 * Log-rank lower bound: D(F) >= ceil(log2(rank(M_F))).
 */
size_t cc_matrix_log_rank_lower_bound(const cc_matrix_t *mat);

/**
 * Approximate rank: smallest r such that M can be expressed as
 * sum of r rank-1 matrices with bounded error.
 */
size_t cc_matrix_approx_rank(const cc_matrix_t *mat, double eps);

/**
 * Non-negative rank: smallest r such that M = U*V where U,V >= 0.
 */
size_t cc_matrix_nonnegative_rank(const cc_matrix_t *mat);

/**
 * Sign-rank: smallest r such that there exist real matrices U,V
 * with sign(U*V)[i][j] = (-1)^{M[i][j]}.
 */
size_t cc_matrix_sign_rank(const cc_matrix_t *mat);

/* ------------------------------------------------------------------ *
 *  L3: Rectangle Partitions
 * ------------------------------------------------------------------ */

typedef struct {
    size_t  row_start, row_end;
    size_t  col_start, col_end;
    uint8_t value;
} cc_rect_t;

bool cc_rect_is_monochrome(const cc_rect_t *rect, const cc_matrix_t *mat);
size_t cc_rect_area(const cc_rect_t *rect);

/**
 * Find the largest monochromatic rectangle in the matrix.
 * Greedy O(n^2 * m^2) algorithm.
 */
size_t cc_matrix_largest_monochrome_rect(const cc_matrix_t *mat,
                                          cc_rect_t *out);

/**
 * Approximate partition number: minimum # of monochromatic rectangles
 * to partition the matrix. Greedy set cover heuristic.
 */
size_t cc_matrix_partition_number_greedy(const cc_matrix_t *mat);

/**
 * Minimum number of monochromatic rectangles to cover all 1-entries.
 */
size_t cc_matrix_cover_number_ones(const cc_matrix_t *mat);

/**
 * Minimum number of monochromatic rectangles to cover all 0-entries.
 */
size_t cc_matrix_cover_number_zeros(const cc_matrix_t *mat);

/* ------------------------------------------------------------------ *
 *  L3: Fooling Sets
 * ------------------------------------------------------------------ */

typedef struct {
    size_t row;
    size_t col;
} fooling_entry_t;

/**
 * Build a maximal fooling set. Greedy: repeatedly add pairs that
 * fool with all existing ones. D(F) >= ceil(log2(fooling set size)).
 */
fooling_entry_t *cc_matrix_fooling_set(const cc_matrix_t *mat, size_t *n_out);

bool cc_is_fooling_pair(size_t r1, size_t c1, size_t r2, size_t c2,
                         const cc_matrix_t *mat);

/**
 * Verify a candidate fooling set.
 */
bool cc_verify_fooling_set(const cc_matrix_t *mat,
                            const fooling_entry_t *entries, size_t n);

/* ------------------------------------------------------------------ *
 *  L4: Discrepancy
 * ------------------------------------------------------------------ */

/**
 * Compute discrepancy under uniform distribution.
 * disc(M) = max_R |E[(-1)^M in R]|.
 * R(F) >= Omega(log(1/disc(M))).
 */
double cc_matrix_discrepancy_uniform(const cc_matrix_t *mat);

/**
 * Discrepancy lower bound via singular values:
 * disc(M) <= sigma_1(M') / (n*m) where M' is the sign matrix.
 */
double cc_matrix_discrepancy_eigenvalue_bound(const cc_matrix_t *mat);

/**
 * Compute the gamma_2 norm (factorization norm), which characterizes
 * quantum communication complexity up to log factors.
 */
double cc_matrix_gamma2_norm(const cc_matrix_t *mat);

/* ------------------------------------------------------------------ *
 *  L4: Tensor Product Structure
 * ------------------------------------------------------------------ */

/**
 * Compute the Kronecker product of two matrices C = A kron B.
 * If A is p x q and B is r x s, C is pr x qs.
 */
cc_matrix_t *cc_matrix_kronecker_product(const cc_matrix_t *A,
                                          const cc_matrix_t *B);

/**
 * Check if a matrix has tensor product structure (relevant for
 * composed functions: M_{f o g^n} is related to M_f kron M_g kron ... kron M_g).
 */
bool cc_matrix_is_tensor_product(const cc_matrix_t *mat);

/**
 * Decompose a matrix into its tensor factors (if possible).
 * Returns array of factor matrices and the number of factors.
 */
cc_matrix_t **cc_matrix_tensor_decompose(const cc_matrix_t *mat, size_t *n_factors);

#ifdef __cplusplus
}
#endif

#endif /* COMMUNICATION_MATRIX_H */