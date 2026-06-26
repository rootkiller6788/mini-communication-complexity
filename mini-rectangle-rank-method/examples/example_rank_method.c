/**
 * @file example_rank_method.c
 * @brief Example: Computing rank-based lower bounds for communication problems.
 */
#include "rank_bounds.h"
#include "sign_rank.h"
#include "log_rank_conjecture.h"
#include "matrix_factorization.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Rectangle Rank Method — Examples ===\n\n");

    /* --- GF(2) Rank --- */
    printf("--- GF(2) Rank of 8×8 Identity ---\n");
    uint8_t I8[64] = {0};
    for (size_t i = 0; i < 8; i++) I8[i * 8 + i] = 1;
    size_t r_gf2 = rank_gf2(I8, 8, 8);
    printf("rank_GF(2)(I_8) = %zu, D(EQ) ≥ %zu\n",
           r_gf2, (size_t)ceil(log2((double)r_gf2)));

    /* --- Real Rank of Hadamard --- */
    printf("\n--- Real Rank of Hadamard H_8 ---\n");
    real_matrix_t *H = real_matrix_create(8, 8);
    real_matrix_fill_hadamard(H);
    size_t r_real = rank_real(H, 1e-8);
    printf("rank_R(H_8) = %zu, D(IP) ≥ %zu\n",
           r_real, (size_t)ceil(log2((double)r_real)));
    real_matrix_destroy(H);

    /* --- Log-Rank Conjecture --- */
    printf("\n--- Log-Rank Conjecture Analysis ---\n");
    for (size_t n = 1; n <= 4; n++) {
        size_t rank_val = (size_t)1 << n; /* EQ_n rank */
        size_t D = n + 1;                  /* D(EQ_n) = n+1 */
        double deg = lrc_effective_degree(D, rank_val);
        lrc_status_t s = lrc_check(D, rank_val, 5);
        printf("EQ_%zu: D=%zu, rank=%zu, effective_degree=%.2f, status=%s\n",
               n, D, rank_val, deg,
               s == LRC_HOLDS ? "HOLDS" : s == LRC_OPEN ? "OPEN" : "?");
    }

    /* --- Lovett Analysis --- */
    printf("\n--- Lovett (2014) Upper Bound ---\n");
    lovett_analysis_t a = lovett_analyze(1000);
    printf("rank=%zu: D ≤ %zu (Lovett), D ≥ %zu (log-rank), gap=%.1fx\n",
           a.rank, a.lovett_bound, a.log_rank_bound, a.gap_factor);

    /* --- γ₂ Norm Estimate --- */
    printf("\n--- γ₂ Norm Estimate (random 4×4) ---\n");
    real_matrix_t *rmat = real_matrix_create(4, 4);
    for (size_t i = 0; i < 16; i++)
        rmat->data[i] = (i % 2 == 0) ? 1.0 : -1.0;
    double g2 = gamma2_norm_estimate(rmat, 4, 50);
    printf("γ₂ estimate = %.3f\n", g2);
    real_matrix_destroy(rmat);

    /* --- Cut Norm --- */
    printf("\n--- Cut Norm ---\n");
    real_matrix_t *C = real_matrix_create(4, 4);
    real_matrix_fill_identity(C);
    double cn = cut_norm(C);
    printf("cut_norm(I_4) = %.3f\n", cn);

    printf("\n=== Key Insights ===\n");
    printf("1. Log-rank bound: D(f) ≥ ceil(log₂(rank(M_f)))\n");
    printf("2. Log-rank conjecture: D(f) ≤ poly(log rank) (OPEN since 1988)\n");
    printf("3. Lovett (2014): D(f) ≤ O(√rank · log rank)\n");
    printf("4. γ₂ norm: R_pub(f) ≥ log(γ₂(M_f)) - O(1)\n");
    printf("5. Grothendieck's inequality connects γ₂ to cut norm\n");
    return 0;
}
