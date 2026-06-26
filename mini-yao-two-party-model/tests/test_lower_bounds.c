/**
 * @file test_lower_bounds.c
 * @brief Tests for Lower Bound Methods.
 *
 * Validates fooling set construction, GF(2) rank computation,
 * rectangle size bounds, and the combined lower bound report.
 */

#include "cc_lower_bounds.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>

/* Helper: create identity matrix */
static cc_matrix_t *create_identity(size_t n) {
    cc_matrix_t *mat = cc_matrix_create(n, n);
    assert(mat);
    for (size_t i = 0; i < n; i++) {
        cc_matrix_set(mat, i, i, 1);
    }
    return mat;
}

/* Helper: create EQ_n matrix (2^n × 2^n identity) */
static cc_matrix_t *create_eq_matrix(size_t n) {
    size_t N = (size_t)1 << n;
    cc_matrix_t *mat = cc_matrix_create(N, N);
    assert(mat);
    for (size_t i = 0; i < N; i++) {
        cc_matrix_set(mat, i, i, 1);
    }
    return mat;
}

static void test_fooling_set_basic(void) {
    printf("  Test fooling set basic... ");

    /* EQ matrix: fooling set = all diagonal pairs */
    cc_matrix_t *mat = create_identity(4);
    cc_fooling_set_t *fs = cc_fooling_set_create(1);
    assert(fs != NULL);

    /* Add diagonal pairs */
    assert(cc_fooling_set_add(fs, 0, 0, mat) == true);
    assert(cc_fooling_set_add(fs, 1, 1, mat) == true);
    assert(cc_fooling_set_add(fs, 2, 2, mat) == true);
    assert(cc_fooling_set_add(fs, 3, 3, mat) == true);
    assert(fs->size == 4);

    /* Verify the set is valid */
    assert(cc_fooling_set_verify(fs, mat) == true);

    /* Fooling set bound: D(EQ) ≥ log₂(4) = 2 */
    assert(cc_fooling_set_bound(fs) == 2);

    cc_fooling_set_destroy(fs);
    cc_matrix_destroy(mat);
    printf("PASSED\n");
}

static void test_fooling_set_conflict(void) {
    printf("  Test fooling set conflict detection... ");
    cc_matrix_t *mat = cc_matrix_create(2, 2);
    /* Create matrix [[1, 1], [1, 0]] */
    cc_matrix_set(mat, 0, 0, 1);
    cc_matrix_set(mat, 0, 1, 1);
    cc_matrix_set(mat, 1, 0, 1);
    cc_matrix_set(mat, 1, 1, 0);

    cc_fooling_set_t *fs = cc_fooling_set_create(1);
    cc_fooling_set_add(fs, 0, 0, mat);  /* OK */
    /* Adding (0,1) would conflict with (0,0) because
     * f(0,0)=1, f(0,1)=1 → if both pairs mix, we get
     * f(0,0)=1 and f(0,1)=1 — both are 1, violating the condition.
     * Wait, let me re-check:
     * (x1,y1)=(0,0), (x2,y2)=(0,1)
     * f(x1,y2)=f(0,1)=1 (same as target), f(x2,y1)=f(0,0)=1
     * Both are 1 = target, so this is NOT a valid fooling set.
     * So adding (0,1) should FAIL. */
    assert(cc_fooling_set_add(fs, 0, 1, mat) == false);

    cc_fooling_set_destroy(fs);
    cc_matrix_destroy(mat);
    printf("PASSED\n");
}

static void test_fooling_set_greedy_eq(void) {
    printf("  Test fooling set greedy (EQ)... ");
    cc_matrix_t *mat = create_eq_matrix(3);  /* 8×8 identity */
    cc_fooling_set_t *fs = cc_fooling_set_build_greedy(mat, 10);
    assert(fs != NULL);
    assert(fs->size >= 4);  /* Should find at least 4 diagonal pairs */
    assert(cc_fooling_set_verify(fs, mat) == true);

    size_t bound = cc_fooling_set_bound(fs);
    /* Identity 8×8: D(EQ) ≥ log₂(fooling set size) */
    assert(bound >= 2);

    size_t fs_size = fs->size;
    cc_fooling_set_destroy(fs);
    cc_matrix_destroy(mat);
    printf("PASSED (size=%zu, bound=%zu)\n", fs_size, bound);
}

static void test_rank_gf2_identity(void) {
    printf("  Test GF(2) rank identity... ");
    cc_matrix_t *mat = create_identity(8);
    size_t rank = cc_matrix_rank_gf2(mat);
    assert(rank == 8);  /* Full rank */
    cc_matrix_destroy(mat);
    printf("PASSED (rank=%zu)\n", rank);
}

static void test_log_rank_bound(void) {
    printf("  Test log-rank bounds... ");
    /* EQ_n: rank = 2^n, D ≥ n */
    assert(cc_log_rank_bound_eq(4) == 4);

    /* IP_n: rank = 2^n - 1, D ≥ n */
    assert(cc_log_rank_bound_ip2(4) == 4);

    /* DISJ_n: rank = 2^n, D ≥ n */
    assert(cc_log_rank_bound_disj(4) == 4);

    /* GT_n: rank = n+1 */
    assert(cc_log_rank_bound_gt(3) == 2);  /* 4 → 2 bits */

    printf("PASSED\n");
}

static void test_distribution(void) {
    printf("  Test distribution... ");
    cc_distribution_t *dist = cc_distribution_create(4, 4);
    assert(dist != NULL);
    cc_distribution_uniform(dist);

    /* Uniform distribution: each entry = 1/16 = 0.0625 */
    for (size_t i = 0; i < 16; i++) {
        assert(dist->probs[i] > 0.06 && dist->probs[i] < 0.07);
    }

    cc_distribution_destroy(dist);
    printf("PASSED\n");
}

static void test_cover_number(void) {
    printf("  Test cover number... ");
    cc_matrix_t *mat = create_identity(4);
    size_t cover = cc_cover_number_greedy(mat);
    assert(cover >= 4);  /* At least 4 1-rectangles for diagonal */
    cc_matrix_destroy(mat);
    printf("PASSED (cover=%zu)\n", cover);
}

static void test_combined_bound_report(void) {
    printf("  Test combined bound report... ");
    cc_matrix_t *mat = create_identity(8);
    cc_lower_bound_report_t report = cc_compute_lower_bounds(mat);
    assert(report.best_bound >= 1);
    cc_lower_bound_report_print(&report);
    cc_matrix_destroy(mat);
    printf("  PASSED\n");
}

int main(void) {
    printf("=== mini-yao-two-party-model: Lower Bound Tests ===\n\n");
    test_fooling_set_basic();
    test_fooling_set_conflict();
    test_fooling_set_greedy_eq();
    test_rank_gf2_identity();
    test_log_rank_bound();
    test_distribution();
    test_cover_number();
    test_combined_bound_report();
    printf("\nAll lower bound tests passed.\n");
    return 0;
}
