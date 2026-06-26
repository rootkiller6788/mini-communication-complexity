/**
 * @file direct_sum.h
 * @brief Direct Sum Theorems in Communication Complexity
 *
 * Reference: Karchmer, Raz, Wigderson (1995); Feder, Kushilevitz, Naor (1995);
 *            Barak, Braverman, Chen, Rao (2010); Braverman, Rao (2011).
 *            Kushilevitz & Nisan (1997), Chapter 4.
 *
 * Direct sum question: Is the complexity of solving n independent copies
 * of f equal to n times the complexity of f?
 *
 *   D(f^n) ?= n * D(f)
 *   R(f^n) ?= n * R(f)
 *
 * For deterministic CC: D(f^n) = Omega(n * sqrt(D(f))) (Feder et al. 1995)
 * For randomized CC: R(f^n) = Theta(n * IC(f)) via information complexity
 *
 * Information complexity approach (Braverman-Rao 2011):
 *   IC(f^n) = n * IC(f) (additivity of information complexity)
 *   Therefore: R(f^n) ~ n * IC(f) = Theta(n * R(f)) for most functions.
 *
 * This module provides direct sum analysis tools, protocol constructions,
 * direct product theorems, information complexity computations, and
 * amortization analysis for communication complexity.
 */

#ifndef DIRECT_SUM_H
#define DIRECT_SUM_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  L1: Direct Sum Definitions -- Core Types
 * ------------------------------------------------------------------ */

/**
 * @brief Type for a function f: X x Y -> {0,1} to compose n times.
 *
 * The function takes two size_t inputs (representing elements of
 * the input domains X and Y) and an opaque context pointer.
 * Used as the base function in direct sum compositions.
 */
typedef bool (*ds_func_t)(size_t x, size_t y, void *ctx);

/**
 * @brief Type for a function with multi-bit output alphabet.
 *
 * For functions with output beyond Boolean, the function writes
 * results to a pre-allocated output buffer.
 */
typedef void (*ds_func_multi_t)(size_t x, size_t y, void *ctx,
                                 uint8_t *out, size_t out_len);

/**
 * @brief Input configuration for a direct sum instance.
 *
 * Represents n independent copies of a function f: X x Y -> {0,1}.
 * Alice holds (x_1, ..., x_n) in X^n, Bob holds (y_1, ..., y_n) in Y^n.
 * They must jointly compute (f(x_1,y_1), ..., f(x_n,y_n)).
 */
typedef struct {
    size_t     n;              /**< Number of copies */
    size_t     input_size;     /**< Size of each input domain (|X| = |Y|) */
    ds_func_t  base_func;      /**< Base function f to replicate */
    void      *func_ctx;       /**< Opaque context passed to base_func */
} ds_instance_t;

/**
 * @brief Result container for a direct sum computation.
 *
 * Holds the outputs from computing f on n independent input pairs,
 * plus metadata about the communication cost incurred.
 */
typedef struct {
    bool   *outputs;            /**< Array of n output bits [f(x1,y1),...] */
    size_t  n;                  /**< Number of copies computed */
    size_t  bits_communicated;  /**< Total bits exchanged by the protocol */
    bool    verified;           /**< Whether outputs have been verified */
} ds_result_t;

/**
 * @brief Create a direct sum instance for n copies of a base function.
 */
ds_instance_t *ds_instance_create(size_t n, size_t input_size,
                                   ds_func_t func, void *ctx);

/**
 * @brief Destroy a direct sum instance, freeing all resources.
 */
void ds_instance_destroy(ds_instance_t *inst);

/**
 * @brief Create a result container for an n-copy computation.
 */
ds_result_t *ds_result_create(size_t n);

/**
 * @brief Destroy a result container, freeing all resources.
 */
void ds_result_destroy(ds_result_t *res);

/* ------------------------------------------------------------------ *
 *  L2: Core Direct Sum Operations
 * ------------------------------------------------------------------ */

/**
 * @brief Apply f^n: compute all n outputs without communication.
 *
 * This is the "ideal" computation -- both inputs are known locally.
 * Used to verify protocol correctness.
 */
void ds_apply_n(ds_func_t f, const size_t *xs, const size_t *ys,
                size_t n, bool *out, void *ctx);

/**
 * @brief Compute f^n for multi-bit outputs.
 */
void ds_apply_n_multi(ds_func_multi_t f, const size_t *xs, const size_t *ys,
                       size_t n, uint8_t *out, size_t out_len, void *ctx);

/**
 * @brief Check if two n-element output arrays are equal.
 */
bool ds_outputs_equal(const bool *a, const bool *b, size_t n);

/**
 * @brief Compute the Hamming distance between two output arrays.
 */
size_t ds_output_hamming(const bool *a, const bool *b, size_t n);

/* ------------------------------------------------------------------ *
 *  L3: Mathematical Structures -- Communication Matrices for f^n
 * ------------------------------------------------------------------ */

/**
 * @brief Implicit representation of the communication matrix for f^n.
 *
 * M_{f^n} = M_f (x) M_f (x) ... (x) M_f (n-fold Kronecker product).
 */
typedef struct {
    ds_func_t base_func;
    void     *func_ctx;
    size_t    input_size;
    size_t    n;
    size_t    total_rows;
    size_t    total_cols;
} ds_matrix_t;

ds_matrix_t *ds_matrix_create(ds_func_t func, void *ctx,
                               size_t input_size, size_t n);
void ds_matrix_destroy(ds_matrix_t *mat);
bool ds_matrix_get_entry(const ds_matrix_t *mat,
                          const size_t *x_vec, const size_t *y_vec);
double ds_tensor_rank(double base_rank, size_t n);
size_t ds_tensor_log_rank(size_t base_log_rank, size_t n);

/* ------------------------------------------------------------------ *
 *  L4: Fundamental Theorems -- Direct Sum Bounds
 * ------------------------------------------------------------------ */

/**
 * @brief Trivial upper bound: D(f^n) <= n * D(f).
 */
size_t ds_trivial_upper_bound(size_t D_f, size_t n);

/**
 * @brief Deterministic direct sum lower bound (Feder, Kushilevitz, Naor 1995).
 * D(f^n) >= Omega(n * sqrt(D(f))).
 */
size_t ds_deterministic_lower_bound_fkn(size_t D_f, size_t n);

/**
 * @brief Strong direct sum lower bound for specific functions.
 * D(f^n) = Theta(n * D(f)) for DISJ, IP, TRIBES, etc.
 */
size_t ds_strong_direct_sum_lower_bound(size_t D_f, size_t n,
                                         bool strong_direct_sum);

/**
 * @brief Randomized direct sum via information complexity (Braverman-Rao 2011).
 * R(f^n) ~ n * IC(f).
 */
size_t ds_randomized_bound_via_ic(double IC_f, size_t n);

/**
 * @brief Information complexity additivity (Braverman-Rao 2011).
 * IC(f^n) = n * IC(f) (exact equality).
 */
double ds_information_additivity(double IC_f, size_t n);

/**
 * @brief Direct sum for distributional complexity.
 * D_{mu^n}(f^n) = n * D_mu(f).
 */
size_t ds_distributional_direct_sum(size_t D_mu_f, size_t n);

/* ------------------------------------------------------------------ *
 *  L5: Algorithms -- Protocol Constructions for f^n
 * ------------------------------------------------------------------ */

bool ds_protocol_naive_independent(const ds_instance_t *inst,
                                    size_t base_cost,
                                    ds_result_t *result);
bool ds_protocol_amortized_compression(const ds_instance_t *inst,
                                        double IC_f,
                                        ds_result_t *result);
bool ds_protocol_eq_n_amortized(size_t n, const size_t *xs, const size_t *ys,
                                 ds_result_t *result);
bool ds_protocol_shared_randomness(const ds_instance_t *inst,
                                    uint64_t seed,
                                    ds_result_t *result);
bool ds_protocol_compress_transcripts(const ds_instance_t *inst,
                                       const uint8_t **transcripts,
                                       const size_t *transcript_lens,
                                       ds_result_t *result);

/* ------------------------------------------------------------------ *
 *  L5: Direct Sum Gap Analysis and Diagnostics
 * ------------------------------------------------------------------ */

double ds_gap_analysis(size_t D_fn, size_t D_f, size_t n);
double ds_amortized_per_copy(size_t D_fn, size_t n);
double ds_detect_strong_direct_sum(ds_func_t func, void *ctx,
                                    size_t input_size,
                                    double discrepancy,
                                    size_t gf2_rank);
double ds_savings_ratio(size_t D_fn, size_t D_f, size_t n);

/* ------------------------------------------------------------------ *
 *  L6: Canonical Problems -- Direct Sum Instantiations
 * ------------------------------------------------------------------ */

size_t ds_eq_n_deterministic(size_t n, size_t bit_width);
size_t ds_eq_n_randomized(size_t n, size_t bit_width);
size_t ds_disj_n_deterministic(size_t n, size_t bit_width);
size_t ds_disj_n_randomized(size_t n, size_t bit_width);
size_t ds_ip_n_deterministic(size_t n, size_t bit_width);
size_t ds_gt_n_deterministic(size_t n, size_t bit_width);

/**
 * @brief Direct sum exponent alpha where D(f^n) = Theta(n^alpha * D(f)).
 */
double ds_direct_sum_exponent(const size_t *D_fn_samples, size_t num_samples);

/* ------------------------------------------------------------------ *
 *  L6: Input Generation and Testing Utilities
 * ------------------------------------------------------------------ */

void ds_generate_random_inputs(size_t n, size_t input_size,
                                size_t *xs_out, size_t *ys_out);
void ds_generate_correlated_inputs(size_t n, size_t input_size,
                                    double p_match,
                                    size_t *xs_out, size_t *ys_out);
bool ds_verify_result(const ds_instance_t *inst,
                       const size_t *xs, const size_t *ys,
                       ds_result_t *result);

#ifdef __cplusplus
}
#endif

#endif /* DIRECT_SUM_H */
