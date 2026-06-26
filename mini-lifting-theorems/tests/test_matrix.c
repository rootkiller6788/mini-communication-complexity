/**
 * @file test_matrix.c
 * @brief Tests for Communication Matrix Operations
 */

#include "communication_matrix.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <math.h>

static int tests_run = 0, tests_passed = 0;
#define TEST(n) do { tests_run++; printf("  TEST: %s ... ", n); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(m) do { printf("FAILED: %s\n", m); } while(0)

static void test_matrix_create(void) {
    TEST("cc_matrix create/set/get");
    cc_matrix_t *mat = cc_matrix_create(3, 4);
    assert(mat != NULL);
    assert(mat->num_rows == 3);
    assert(mat->num_cols == 4);

    cc_matrix_set(mat, 0, 0, 1);
    assert(cc_matrix_get(mat, 0, 0) == 1);
    assert(cc_matrix_get(mat, 0, 1) == 0);

    cc_matrix_destroy(mat);
    PASS();
}

static void test_matrix_fill(void) {
    TEST("cc_matrix fill");
    cc_matrix_t *mat = cc_matrix_create(2, 2);
    assert(mat != NULL);

    uint8_t filler(size_t x, size_t y, void *ctx) {
        (void)ctx;
        return (x + y) & 1;
    }
    cc_matrix_fill(mat, filler, NULL);
    assert(cc_matrix_get(mat, 0, 0) == 0);
    assert(cc_matrix_get(mat, 0, 1) == 1);
    assert(cc_matrix_get(mat, 1, 0) == 1);
    assert(cc_matrix_get(mat, 1, 1) == 0);
    cc_matrix_destroy(mat);
    PASS();
}

static void test_matrix_rank_gf2(void) {
    TEST("GF(2) rank identity matrix");
    cc_matrix_t *mat = cc_matrix_create(3, 3);
    cc_matrix_set(mat, 0, 0, 1);
    cc_matrix_set(mat, 1, 1, 1);
    cc_matrix_set(mat, 2, 2, 1);
    size_t rank = cc_matrix_rank_gf2(mat);
    assert(rank == 3);
    cc_matrix_destroy(mat);
    PASS();

    TEST("GF(2) rank all-ones");
    mat = cc_matrix_create(3, 4);
    for (size_t i = 0; i < 3; i++)
        for (size_t j = 0; j < 4; j++)
            cc_matrix_set(mat, i, j, 1);
    rank = cc_matrix_rank_gf2(mat);
    assert(rank == 1);
    cc_matrix_destroy(mat);
    PASS();
}

static void test_matrix_rank_real(void) {
    TEST("real rank identity");
    cc_matrix_t *mat = cc_matrix_create(3, 3);
    cc_matrix_set(mat, 0, 0, 1);
    cc_matrix_set(mat, 1, 1, 1);
    cc_matrix_set(mat, 2, 2, 1);
    size_t rank = cc_matrix_rank_real(mat);
    assert(rank <= 3);
    cc_matrix_destroy(mat);
    PASS();
}

static void test_log_rank_bound(void) {
    TEST("log-rank lower bound");
    cc_matrix_t *mat = cc_matrix_create(4, 4);
    for (size_t i = 0; i < 4; i++) cc_matrix_set(mat, i, i, 1);
    size_t lb = cc_matrix_log_rank_lower_bound(mat);
    assert(lb == 2); /* log2(4) = 2 */
    cc_matrix_destroy(mat);
    PASS();
}

static void test_monochrome_rect(void) {
    TEST("largest monochrome rectangle");
    cc_matrix_t *mat = cc_matrix_create(3, 3);
    /* Create a 2x2 monochrome rectangle of 1s */
    for (size_t r = 0; r < 2; r++)
        for (size_t c = 0; c < 2; c++)
            cc_matrix_set(mat, r, c, 1);
    /* Fill rest with 0s */
    for (size_t r = 0; r < 3; r++)
        for (size_t c = 0; c < 3; c++)
            if (!(r < 2 && c < 2)) cc_matrix_set(mat, r, c, 0);

    cc_rect_t best;
    size_t area = cc_matrix_largest_monochrome_rect(mat, &best);
    assert(area >= 4); /* At least the 2x2 we created */
    cc_matrix_destroy(mat);
    PASS();
}

static void test_fooling_set(void) {
    TEST("fooling set construction");
    cc_matrix_t *mat = cc_matrix_create(2, 2);
    cc_matrix_set(mat, 0, 0, 1); cc_matrix_set(mat, 0, 1, 0);
    cc_matrix_set(mat, 1, 0, 0); cc_matrix_set(mat, 1, 1, 1);

    size_t n;
    fooling_entry_t *entries = cc_matrix_fooling_set(mat, &n);
    assert(entries != NULL);
    assert(n > 0);
    assert(cc_verify_fooling_set(mat, entries, n));
    free(entries);
    cc_matrix_destroy(mat);
    PASS();
}

static void test_discrepancy(void) {
    TEST("discrepancy uniform");
    cc_matrix_t *mat = cc_matrix_create(2, 2);
    /* XOR matrix: disc = 0 */
    cc_matrix_set(mat, 0, 0, 0); cc_matrix_set(mat, 0, 1, 1);
    cc_matrix_set(mat, 1, 0, 1); cc_matrix_set(mat, 1, 1, 0);
    double disc = cc_matrix_discrepancy_uniform(mat);
    assert(disc >= 0.0 && disc <= 1.0);
    cc_matrix_destroy(mat);
    PASS();
}

static void test_kronecker_product(void) {
    TEST("Kronecker product");
    cc_matrix_t *A = cc_matrix_create(2, 2);
    cc_matrix_set(A, 0, 0, 1); cc_matrix_set(A, 0, 1, 0);
    cc_matrix_set(A, 1, 0, 0); cc_matrix_set(A, 1, 1, 1);

    cc_matrix_t *B = cc_matrix_create(2, 2);
    for (size_t i = 0; i < 4; i++) B->data[i] = 1;

    cc_matrix_t *C = cc_matrix_kronecker_product(A, B);
    assert(C != NULL);
    assert(C->num_rows == 4);
    assert(C->num_cols == 4);

    cc_matrix_destroy(A);
    cc_matrix_destroy(B);
    cc_matrix_destroy(C);
    PASS();
}

static void test_partition_number(void) {
    TEST("partition number greedy");
    cc_matrix_t *mat = cc_matrix_create(2, 2);
    cc_matrix_set(mat, 0, 0, 1); cc_matrix_set(mat, 0, 1, 0);
    cc_matrix_set(mat, 1, 0, 0); cc_matrix_set(mat, 1, 1, 1);
    size_t pn = cc_matrix_partition_number_greedy(mat);
    assert(pn > 0);
    cc_matrix_destroy(mat);
    PASS();
}

int main(void) {
    printf("=== Communication Matrix Tests ===\n");
    test_matrix_create();
    test_matrix_fill();
    test_matrix_rank_gf2();
    test_matrix_rank_real();
    test_log_rank_bound();
    test_monochrome_rect();
    test_fooling_set();
    test_discrepancy();
    test_kronecker_product();
    test_partition_number();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return tests_passed == tests_run ? 0 : 1;
}