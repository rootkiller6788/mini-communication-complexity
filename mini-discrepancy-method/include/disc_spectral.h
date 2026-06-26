/**
 * @file disc_spectral.h
 * @brief Spectral and Algebraic Methods for Discrepancy
 *
 * Reference: Linial & Shraibman (2007), Forster (2002), Sherstov (2008),
 *            Lee, Shraibman & Spalek (2008).
 *
 * Spectral methods connect discrepancy to eigenvalues, singular values,
 * and the gamma_2 norm. These connections provide both upper bounds on
 * discrepancy (via SDP relaxations) and lower bounds on randomized
 * communication complexity (via the factorization norm).
 *
 * Key results:
 *   1. gamma_2(M)^2 >= disc(M)^{-1}      (Linial-Shraibman 2007)
 *   2. disc(M) >= 1 / ||M||_{S1}        (spectral norm bound)
 *   3. disc(M) <= gamma_2(M) / sqrt(N)  (factorization norm)
 *   4. disc(M) relates to the Fourier spectrum via the sign representation
 */

#ifndef DISC_SPECTRAL_H
#define DISC_SPECTRAL_H

#include "discrepancy.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================== *
 *  L3: Matrix Types with double Precision
 * ================================================================== */

/** A real-valued matrix for spectral computations. */
typedef struct {
    size_t nrows, ncols;
    double *data; /**< Row-major array */
} disc_real_matrix_t;

disc_real_matrix_t *disc_rmat_create(size_t nrows, size_t ncols);
void disc_rmat_destroy(disc_real_matrix_t *mat);
void disc_rmat_set(disc_real_matrix_t *mat, size_t r, size_t c, double val);
double disc_rmat_get(const disc_real_matrix_t *mat, size_t r, size_t c);
disc_real_matrix_t *disc_rmat_from_sign(const disc_matrix_t *sign);

/* ================================================================== *
 *  L5: Walsh-Hadamard Transform (Fourier on the Boolean Cube)
 * ================================================================== */

/**
 * @brief Compute the Walsh-Hadamard Transform (WHT) of a vector.
 *
 * Given a vector f over the Boolean cube of dimension n (length 2^n),
 * the WHT computes the Fourier coefficients:
 *   f_hat(S) = 2^{-n/2} * sum_{x} f(x) * chi_S(x)
 * where chi_S(x) = (-1)^{sum_{i in S} x_i}.
 *
 * Complexity: O(n * 2^n) using the fast transform.
 *
 * @param vec  Input vector of length 2^n (transformed in-place)
 * @param n    Dimension of the Boolean cube
 */
void disc_wht(double *vec, size_t n);

/**
 * @brief Compute the Fourier spectrum of a communication matrix.
 *
 * For each row (Alice's input), the corresponding column function
 * f_x: {0,1}^n -> {+/-1} is Fourier-transformed. Returns the maximum
 * absolute Fourier coefficient across all rows.
 *
 * @param mat      The communication matrix (nrows, ncols must be power of 2)
 * @param spectra  Output: nrows spectra, each of length ncols
 * @return Max absolute Fourier coefficient
 */
double disc_fourier_spectrum(const disc_matrix_t *mat, double **spectra);

/**
 * @brief Compute the L1 Fourier weight at each level k.
 *
 * For f: {0,1}^n -> {+/-1}, the spectral L1 norm at level k is:
 *   W_k(f) = sum_{|S|=k} |f_hat(S)|
 *
 * High mass at low levels => low discrepancy friendliness.
 *
 * @param vec    Function values (length 2^n)
 * @param n      Dimension
 * @param L1_k   Output array of length n+1
 */
void disc_fourier_level_weights(const double *vec, size_t n, double *L1_k);

/* ================================================================== *
 *  L5: Singular Value Decomposition (Power Method)
 * ================================================================== */

/**
 * @brief Compute the largest singular value of a matrix.
 *
 * sigma_max(M) = ||Mv|| for the best unit vector v.
 * Uses power iteration: v_{k+1} = M^T M v_k / ||M^T M v_k||.
 *
 * @param mat     Real matrix
 * @param iters   Number of iterations
 * @return Largest singular value
 */
double disc_svd_sigma_max(const disc_real_matrix_t *mat, size_t iters);

/**
 * @brief Compute the top-k singular values via iterative deflation.
 *
 * @param mat        Real matrix
 * @param k          Number of singular values
 * @param sigmas     Output array of length k
 * @param iters      Iterations per value
 */
void disc_svd_top_k(const disc_real_matrix_t *mat, size_t k,
                     double *sigmas, size_t iters);

/**
 * @brief Frobenius norm: ||M||_F = sqrt(sum M_ij^2).
 */
double disc_frobenius_norm(const disc_matrix_t *mat);

/**
 * @brief Trace norm (Schatten-1 norm): sum of singular values.
 */
double disc_trace_norm(const disc_real_matrix_t *mat, size_t iters);

/* ================================================================== *
 *  L8: gamma_2 Norm via Iterative Optimization
 * ================================================================== */

/**
 * @brief gamma_2 norm via multiplicative weights optimization.
 *
 * gamma_2(M) = min_{U,V: U_i dot V_j = M_ij} max_{i,j} ||U_i|| * ||V_j||
 *
 * We approximate gamma_2 by iteratively constructing factor matrices
 * via gradient descent on the max column norm product.
 *
 * @param mat    The sign matrix
 * @param iters  Number of optimization iterations
 * @return Approximate gamma_2 norm
 */
double disc_gamma2_approx(const disc_matrix_t *mat, size_t iters);

/**
 * @brief Compute explicit gamma_2 factorization U, V.
 *
 * @param mat     The sign matrix
 * @param U       Output: nrows x rank matrix (caller allocates)
 * @param V       Output: ncols x rank matrix (caller allocates)
 * @param rank    Factorization rank
 * @param iters   Optimization iterations
 * @return Achieved gamma_2 value
 */
double disc_gamma2_factorization(const disc_matrix_t *mat,
                                  disc_real_matrix_t *U,
                                  disc_real_matrix_t *V,
                                  size_t rank, size_t iters);

/* ================================================================== *
 *  L8: Approximate Degree and Discrepancy Connection
 * ================================================================== */

/**
 * @brief Estimate the eps-approximate degree of a Boolean function.
 *
 * The eps-approximate degree of f: {0,1}^n -> {0,1} is the smallest
 * degree of a real polynomial p such that |f(x) - p(x)| <= eps for all x.
 *
 * The pattern matrix method shows: if F has approximate degree d and
 * gadget g has discrepancy delta, then disc(F o g^n) <= delta^{Omega(n/d)}.
 *
 * @param truth_table  Length 2^n, values in {0,1}
 * @param n            Dimension
 * @param eps          Approximation error
 * @param iters        Optimization iterations
 * @return Estimated approximate degree
 */
size_t disc_approximate_degree(const uint8_t *truth_table, size_t n,
                                double eps, size_t iters);

/**
 * @brief Dual polynomial for approximate degree.
 *
 * Outputs psi: {0,1}^n -> R such that:
 *   sum_x psi(x) * f(x) = 1 (for some Boolean function f)
 *   sum_x |psi(x)| = 1
 *   psi has pure high degree >= d
 *
 * @param truth_table  Function values
 * @param n            Dimension
 * @param psi          Output array of length 2^n
 * @return L1 norm of psi
 */
double disc_dual_polynomial(const uint8_t *truth_table, size_t n, double *psi);

/* ================================================================== *
 *  L3: Hadamard Matrix Construction
 * ================================================================== */

/**
 * @brief Sylvester construction: H_{2^n} Hadamard matrix.
 *
 * H_1 = [1]
 * H_{2k} = [H_k  H_k]
 *          [H_k -H_k]
 *
 * @param n  Dimension parameter (size = 2^n)
 * @return H_{2^n} as a +1/-1 matrix
 */
disc_matrix_t *disc_hadamard_matrix(size_t n);

/**
 * @brief Kronecker product of two +1/-1 matrices.
 *
 * (A kronecker B)[(i1,i2), (j1,j2)] = A[i1][j1] * B[i2][j2]
 *
 * disc(A kronecker B) <= disc(A) * disc(B).
 */
disc_matrix_t *disc_kronecker_product(const disc_matrix_t *a,
                                       const disc_matrix_t *b);

/**
 * @brief Compute the sign-rank of a small matrix via exhaustive search.
 *
 * sign-rank(M) = min rank of a real matrix R such that
 *                sign(R[i][j]) = M[i][j] for all i,j.
 *
 * Forster (2002): disc(M) <= 1 / (sign-rank(M) - 1).
 *
 * @param mat     The sign matrix (small dimensions only)
 * @param max_rank Max rank to search
 * @return Approximate sign-rank or 0 if not found
 */
size_t disc_sign_rank(const disc_matrix_t *mat, size_t max_rank);

/**
 * @brief Compute the eigenvalue decomposition of a symmetric matrix.
 *
 * Uses Jacobi rotation method for small matrices (k <= 20).
 *
 * @param mat         Symmetric real matrix
 * @param eigenvalues Output array of length nrows
 */
void disc_eigenvalues(const disc_real_matrix_t *mat, double *eigenvalues);

#ifdef __cplusplus
}
#endif

#endif /* DISC_SPECTRAL_H */
