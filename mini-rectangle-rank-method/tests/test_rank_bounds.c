/**
 * @file test_rank_bounds.c
 * @brief Tests for rank-based lower bound methods.
 */
#include "rank_bounds.h"
#include "sign_rank.h"
#include "log_rank_conjecture.h"
#include "matrix_factorization.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>
#include <math.h>

static void test_gf2_rank(void) {
    printf("  Test GF(2) rank... ");
    uint8_t I[16] = {1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1};
    assert(rank_gf2(I, 4, 4) == 4);

    uint8_t ones[16];
    memset(ones, 1, 16);
    assert(rank_gf2(ones, 4, 4) == 1);

    uint8_t zeros[16] = {0};
    assert(rank_gf2(zeros, 4, 4) == 0);
    printf("PASSED\n");
}

static void test_real_rank(void) {
    printf("  Test real rank... ");
    real_matrix_t *mat = real_matrix_create(4, 4);
    real_matrix_fill_identity(mat);
    assert(rank_real(mat, 1e-8) == 4);

    /* Rank-1 matrix */
    for (size_t i = 0; i < 4; i++)
        for (size_t j = 0; j < 4; j++)
            mat->data[i * 4 + j] = (double)(i + 1);
    assert(rank_real(mat, 1e-8) == 1);
    real_matrix_destroy(mat);
    printf("PASSED\n");
}

static void test_hadamard(void) {
    printf("  Test Hadamard construction... ");
    real_matrix_t *H = real_matrix_create(4, 4);
    real_matrix_fill_hadamard(H);
    /* Sylvester H_4 should be orthogonal: H·H^T = 4·I */
    for (size_t i = 0; i < 4; i++) {
        for (size_t j = 0; j < 4; j++) {
            double dot = 0.0;
            for (size_t k = 0; k < 4; k++)
                dot += H->data[i * 4 + k] * H->data[j * 4 + k];
            if (i == j) assert(fabs(dot - 4.0) < 1e-6);
            else assert(fabs(dot) < 1e-6);
        }
    }
    real_matrix_destroy(H);
    printf("PASSED\n");
}

static void test_canonical_ranks(void) {
    printf("  Test canonical ranks... ");
    assert(rank_eq(2) == 4);
    assert(rank_ip2(2) == 4);
    assert(rank_disj(2) == 4);
    assert(rank_gt(3) == 4);
    printf("PASSED\n");
}

static void test_log_rank(void) {
    printf("  Test log-rank bounds... ");
    uint8_t I[16] = {1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1};
    assert(log_rank_bound_gf2(I, 4, 4) == 2); /* rank=4, ceil(log2(4))=2 */
    printf("PASSED\n");
}

static void test_log_rank_conjecture(void) {
    printf("  Test log-rank conjecture... ");
    /* EQ_4: D = 5, rank = 16, log(rank) = 4.
     * 5 ≤ 4^2 = 16, so conjecture holds for c=2. */
    assert(lrc_check(5, 16, 2) == LRC_HOLDS);
    assert(lrc_check(100, 16, 2) == LRC_OPEN);
    assert(lrc_effective_degree(5, 16) > 0.0);
    printf("PASSED\n");
}

static void test_lovett(void) {
    printf("  Test Lovett bound... ");
    lovett_analysis_t a = lovett_analyze(100);
    assert(a.rank == 100);
    assert(a.lovett_bound > 0);
    assert(a.log_rank_bound > 0);
    assert(a.gap_factor > 0.0);
    assert(fabs(a.sqrt_rank_over_log - sqrt(100.0)/log2(100.0)) < 1e-6);
    printf("PASSED\n");
}

static void test_approx_rank(void) {
    printf("  Test approximate rank... ");
    real_matrix_t *mat = real_matrix_create(4, 4);
    real_matrix_fill_identity(mat);
    size_t ar = approx_rank_svd(mat, 0.1);
    assert(ar > 0);
    real_matrix_destroy(mat);
    printf("PASSED (approx_rank=%zu)\n", ar);
}

static void test_combined_report(void) {
    printf("  Test combined report... ");
    pm1_matrix_t *pm = pm1_matrix_create(4, 4);
    pm1_matrix_set(pm, 0, 0, 1);
    pm1_matrix_set(pm, 1, 1, 1);
    pm1_matrix_set(pm, 2, 2, 1);
    pm1_matrix_set(pm, 3, 3, 1);
    pm1_matrix_set(pm, 0, 1, -1);
    pm1_matrix_set(pm, 1, 0, -1);

    rank_lower_bound_report_t rep = rank_compute_all_bounds(pm);
    rank_report_print(&rep);
    assert(rep.best_bound != (size_t)-1);

    pm1_matrix_destroy(pm);
    printf("  PASSED\n");
}

int main(void) {
    printf("=== mini-rectangle-rank-method: Rank Bound Tests ===\n\n");
    test_gf2_rank();
    test_real_rank();
    test_hadamard();
    test_canonical_ranks();
    test_log_rank();
    test_log_rank_conjecture();
    test_lovett();
    test_approx_rank();
    test_combined_report();
    printf("\nAll rank bound tests passed.\n");
    return 0;
}
