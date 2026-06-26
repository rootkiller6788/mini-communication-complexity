/**
 * @file matrix_factorization.h
 * @brief Matrix Factorization Norms & Communication Complexity
 *
 * Ref: Linial, Mendelson, Schechtman, Shraibman (2007)
 *      "Complexity measures of sign matrices"
 *
 * Contains: γ₂ norm, trace norm, max-norm, discrepancy connection,
 *           and the factorization method for lower bounds.
 */
#ifndef MATRIX_FACTORIZATION_H
#define MATRIX_FACTORIZATION_H

#include "rank_bounds.h"
#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================== *
 *  Trace Norm / Nuclear Norm
 *
 *  ||M||_tr = Σ σ_i (sum of singular values)
 *
 *  For ±1 matrices: γ₂(M) ≥ ||M||_tr / √(rank(M)).
 *  This connects factorization norms to rank methods.
 * ================================================================== */

double trace_norm(const real_matrix_t *mat);
double nuclear_norm(const real_matrix_t *mat);  /* alias */

/**
 * @brief Estimate singular values via power iteration on A^T A.
 * Returns the top-k singular values sorted descending.
 */
double *singular_values(const real_matrix_t *mat, size_t k,
                        size_t max_iters);

/* ================================================================== *
 *  Factorization Norms
 *
 *  γ₂(M) = min_{M=AB^T} { max_i ||a_i||₂ · max_j ||b_j||₂ }
 *
 *  Equivalent definitions:
 *    γ₂(M) = inf_{X: M=M∘X} ||X||_{ℓ∞→ℓ₁}
 *    γ₂(M) = max_{μ,ν} |⟨μ, Mν⟩| / (||μ||_∞·||ν||_∞)  (dual)
 * ================================================================== */

/**
 * @brief Compute γ₂ via the dual formulation:
 *   γ₂(M) = max_{diag(P)=0} ||P|| / (||M∘P||)
 *
 * Uses gradient ascent on the unit ball of the max-norm dual.
 */
double gamma2_dual(const real_matrix_t *mat, size_t max_iters,
                   double step_size);

/**
 * @brief Compute γ₂ via semidefinite programming relaxation.
 *   γ₂(M) = min_{X = [A B; B^T C] ⪰ 0} max_i X_ii
 *
 * Uses the Burer-Monteiro low-rank SDP approach.
 */
double gamma2_sdp(const real_matrix_t *mat, size_t rank_guess,
                  size_t max_iters, double lr);

/**
 * @brief Lower bound on randomized CC via γ₂:
 *   R_pub(f) ≥ log₂(γ₂(M_f) / 2) - O(1)
 */
size_t randomized_bound_from_gamma2(double gamma2_val);

/* ================================================================== *
 *  Discrepancy Connection
 *
 *  The discrepancy of M under distribution μ is:
 *    disc_μ(M) = min_{rectangle R} |μ(R ∩ M⁻¹(1)) - μ(R ∩ M⁻¹(0))|
 *
 *  Theorem: γ₂(M) = Θ(1/disc(M)) where disc(M) = max_μ disc_μ(M).
 * ================================================================== */

double discrepancy_from_gamma2(double gamma2_val);
double gamma2_from_discrepancy(double disc_val);

/* ================================================================== *
 *  Operator Norms
 * ================================================================== */

/**
 * @brief ℓ_∞ → ℓ₁ operator norm:
 *   ||M||_{∞→1} = max_{||x||_∞ ≤ 1} ||Mx||₁
 *
 * For ±1 matrices: γ₂(M) ≥ ||M||_{∞→1} / (n·m)^{1/2}.
 */
double operator_norm_inf_to_1(const real_matrix_t *mat);

/**
 * @brief Cut norm: ||M||_□ = max_{S,T} |Σ_{i∈S, j∈T} M_ij|.
 *
 * Related to γ₂ via Grothendieck's inequality:
 *   ||M||_{∞→1} ≤ γ₂(M) ≤ K_G · ||M||_{∞→1}
 * where K_G ≈ 1.78 is Grothendieck's constant.
 */
double cut_norm(const real_matrix_t *mat);

/**
 * @brief Grothendieck constant approximation.
 * K_G = π/(2 ln(1+√2)) ≈ 1.782
 */
#define GROTHENDIECK_CONSTANT 1.782213

/**
 * @brief Apply Grothendieck's inequality to bound γ₂.
 */
double grothendieck_bound(double operator_norm_inf1);

/* ================================================================== *
 *  The log-rank conjecture and factorization norms
 *
 *  Theorem (Linial-Shraibman 2007):
 *    log(rank(M)) ≤ γ₂(M)²
 *  Hence: D(f) ≥ log(rank) ≥ Ω(γ₂²)
 *  This gives the strongest known connection between rank
 *  and randomized CC.
 * ================================================================== */

/**
 * @brief Linial-Shraibman bound: log(rank) ≤ γ₂².
 * For rank(r) matrix: γ₂ ≥ √(log r).
 */
double log_rank_from_gamma2(double gamma2_val);

#ifdef __cplusplus
}
#endif

#endif /* MATRIX_FACTORIZATION_H */
