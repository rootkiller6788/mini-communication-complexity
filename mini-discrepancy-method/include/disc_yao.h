/**
 * @file disc_yao.h
 * @brief Yao Minimax Principle and Distribution Optimization
 *
 * Reference: Yao (1977, 1979), Newman (1991), Jain & Klauck (2010).
 *
 * Yao's minimax principle states:
 *   R_pub(f) = max_mu D_mu(f)
 *
 * where D_mu(f) is the minimum depth of a deterministic protocol
 * that errs on at most epsilon fraction of inputs under mu.
 *
 * The discrepancy method uses this: disc(mu) small => D_mu(f) large
 * => R_pub(f) large. This module provides:
 *   1. Multiplicative Weights Update for distribution optimization
 *   2. Hard distribution construction
 *   3. Rectangle covering and protocol partition number analysis
 */

#ifndef DISC_YAO_H
#define DISC_YAO_H

#include "discrepancy.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================== *
 *  L5: Multiplicative Weights Update (MWU) Algorithm
 * ================================================================== */

/**
 * @brief State for the Multiplicative Weights Update algorithm.
 *
 * MWU is the standard framework for adversarial online optimization.
 * Applied to discrepancy: we maintain a distribution over matrix cells
 * and update weights to punish cells that contribute to high discrepancy.
 *
 * Update rule: w_{t+1}(i) = w_t(i) * exp(-eta * loss_t(i))
 *
 * Reference: Arora, Hazan & Kale (2012).
 */
typedef struct {
    size_t n;          /* Number of experts (matrix cells) */
    double *weights;   /* Current weight per cell */
    double eta;        /* Learning rate */
    size_t round;      /* Current round number */
    double total_loss; /* Accumulated total loss */
} disc_mwu_state_t;

/** Allocate and initialize MWU state with uniform weights. */
disc_mwu_state_t *disc_mwu_create(size_t n, double eta);

/** Free an MWU state. */
void disc_mwu_destroy(disc_mwu_state_t *mwu);

/**
 * @brief Update weights based on per-cell losses.
 *
 * w[i] *= exp(-eta * loss[i]), then renormalize.
 *
 * @param mwu   The MWU state
 * @param loss  Per-cell loss array (length n)
 */
void disc_mwu_update(disc_mwu_state_t *mwu, const double *loss);

/**
 * @brief Get the current distribution (normalized weights).
 *
 * @param mwu   The MWU state
 * @param dist  Output array (caller allocates, length n)
 */
void disc_mwu_get_distribution(const disc_mwu_state_t *mwu, double *dist);

/** Compute average loss over the MWU history. */
double disc_mwu_average_loss(const disc_mwu_state_t *mwu);

/* ================================================================== *
 *  L5: Distribution Optimization for Discrepancy
 * ================================================================== */

/**
 * @brief Optimize a distribution to minimize discrepancy using MWU.
 *
 * Iterative algorithm:
 *   1. Start with uniform distribution mu_0
 *   2. Each round: find rectangle R_t maximizing disc_{mu_t}(R_t)
 *   3. Update mu_{t+1} via MWU with losses from R_t
 *   4. Return best (minimum) discrepancy observed
 *
 * This approximates disc(M) = min_mu max_R disc_mu(R).
 *
 * @param mat       The communication matrix
 * @param rounds    Number of MWU rounds
 * @param eta       Learning rate (0 < eta <= 0.5)
 * @param max_rects Max rectangles to examine per round
 * @return Best approximation of disc(M)
 */
double disc_yao_optimize(const disc_matrix_t *mat, size_t rounds,
                          double eta, size_t max_rects);

/**
 * @brief Construct a hard distribution for the given matrix.
 *
 * Returns mu that approximately achieves disc(M) = disc_mu(M),
 * i.e., the distribution giving the strongest discrepancy bound.
 *
 * @param mat       The communication matrix
 * @param rounds    MWU rounds
 * @param eta       Learning rate
 * @return Hard distribution (caller must destroy)
 */
disc_distribution_t *disc_yao_hard_distribution(const disc_matrix_t *mat,
                                                  size_t rounds, double eta);

/* ================================================================== *
 *  L4: Complete Discrepancy Method Pipeline
 * ================================================================== */

/**
 * @brief Full discrepancy lower bound via Yao minimax.
 *
 * Pipeline:
 *   1. Optimize mu via MWU
 *   2. Compute disc_mu(M) = max_R disc_mu(R)
 *   3. Apply Chor-Goldreich: R_eps(f) >= log2((1-2eps)/disc_mu)
 *
 * @param mat      Sign matrix of f
 * @param epsilon  Error tolerance
 * @param rounds   MWU optimization rounds
 * @return Lower bound on R_eps^pub(f) in bits
 */
size_t disc_yao_lower_bound(const disc_matrix_t *mat, double epsilon,
                             size_t rounds);

/**
 * @brief Distributional communication complexity lower bound.
 *
 * D_mu(f, eps) = min depth of deterministic protocol with error <= eps under mu.
 *
 * We lower-bound D_mu via partition number:
 *   D_mu(f, eps) >= log_2(min rectangles covering (1-eps) mass)
 *
 * @param mat      Sign matrix
 * @param mu       Distribution
 * @param epsilon  Error tolerance
 * @return Lower bound on D_mu(f, epsilon)
 */
size_t disc_distributional_cc(const disc_matrix_t *mat,
                               const disc_distribution_t *mu, double epsilon);

/* ================================================================== *
 *  L5: Newman Simulation: Public to Private Coins
 * ================================================================== */

/**
 * @brief Newman bound: public-coin to private-coin simulation cost.
 *
 * Newman (1991): R_eps(f) <= R_eps^pub(f) + O(log n + log(1/delta))
 * with error eps+delta.
 *
 * @param n   Input size in bits
 * @return Extra communication needed for simulation
 */
size_t disc_newman_simulation_cost(size_t n);

/**
 * @brief Private-coin randomized CC lower bound.
 *
 * Combines discrepancy-based public-coin bound with Newman overhead.
 *
 * @param mat      Sign matrix
 * @param epsilon  Error tolerance
 * @param rounds   MWU optimization rounds
 * @return Lower bound on R_eps(f) (private coins)
 */
size_t disc_private_coin_lower_bound(const disc_matrix_t *mat,
                                      double epsilon, size_t rounds);

/* ================================================================== *
 *  L6: Rectangle Covering and Protocol Structure
 * ================================================================== */

/**
 * @brief Greedy monochromatic rectangle covering.
 *
 * Builds a cover of +1 entries using maximal monochromatic rectangles.
 * Returns the number of rectangles in the cover. This lower-bounds
 * the deterministic protocol partition number.
 *
 * @param mat        Sign matrix
 * @param max_rects  Maximum rectangles to construct
 * @return Number of rectangles in the greedy cover
 */
size_t disc_greedy_cover(const disc_matrix_t *mat, size_t max_rects);

/**
 * @brief Partition number lower bound via recursive splitting.
 *
 * A protocol tree of depth d partitions the matrix into at most 2^d
 * monochromatic rectangles. Therefore:
 *   D(f) >= ceil(log_2(partition(f)))
 *
 * We estimate partition(f) by recursively finding the smallest cut
 * that splits the matrix into monochromatic pieces.
 *
 * @param mat  Sign matrix
 * @return Lower bound on the partition number
 */
size_t disc_partition_lower_bound(const disc_matrix_t *mat);

/**
 * @brief Compute the fooling set size for a matrix.
 *
 * A fooling set is a set S of input pairs (x,y) such that:
 *   - All (x,y) in S have the same f(x,y) value
 *   - For any distinct (x1,y1), (x2,y2) in S, either
 *     f(x1,y2) != f(x1,y1) or f(x2,y1) != f(x1,y1)
 *
 * The size of a fooling set lower-bounds the number of monochromatic
 * rectangles in any partition, hence D(f) >= log_2(|S|).
 *
 * @param mat  Sign matrix
 * @return Maximum fooling set size found via greedy search
 */
size_t disc_fooling_set_size(const disc_matrix_t *mat);

#ifdef __cplusplus
}
#endif

#endif /* DISC_YAO_H */
