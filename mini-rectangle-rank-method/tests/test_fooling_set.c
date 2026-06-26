/**
 * @file test_fooling_set.c
 * @brief Tests for fooling set method.
 */
#include "fooling_set.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>

static void test_fooling_create(void) {
    printf("  Test fooling set creation... ");
    fooling_set_t *fs = fooling_set_create(10, 1);
    assert(fs != NULL);
    assert(fs->size == 0);
    assert(fs->capacity == 10);
    assert(fs->target_value == 1);

    assert(fooling_set_add(fs, 0, 0, 1) == true);
    assert(fs->size == 1);
    assert(fooling_set_add(fs, 0, 0, 0) == false);

    size_t bound = fooling_set_bound(fs);
    assert(bound == 0);

    fooling_set_destroy(fs);
    printf("PASSED\n");
}

static void test_fooling_eq(void) {
    printf("  Test EQ fooling set... ");
    fooling_set_t *fs = fooling_set_eq(3);
    assert(fs != NULL);
    assert(fs->size == 8);
    size_t bound = fooling_set_bound(fs);
    assert(bound == 3);

    /* Verify on actual EQ matrix */
    pm1_matrix_t *mat = pm1_matrix_create(8, 8);
    for (size_t i = 0; i < 8; i++)
        for (size_t j = 0; j < 8; j++)
            pm1_matrix_set(mat, i, j, (i == j) ? 1 : -1);
    assert(fooling_set_verify(fs, mat) == true);

    pm1_matrix_destroy(mat);
    fooling_set_destroy(fs);
    printf("PASSED\n");
}

static void test_fooling_disj(void) {
    printf("  Test DISJ fooling set... ");
    fooling_set_t *fs = fooling_set_disj(3);
    assert(fs != NULL);
    assert(fs->size == 8);
    fooling_set_destroy(fs);
    printf("PASSED\n");
}

static void test_fooling_rank_relation(void) {
    printf("  Test fooling vs rank... ");
    size_t diff = fooling_set_rank_relation(8, 7);
    assert(diff == 0);
    diff = fooling_set_rank_relation(8, 10);
    assert(diff == 3);

    fooling_rank_comparison_t cmp = fooling_rank_compare(8, 7);
    assert(cmp.fooling_set_size == 8);
    assert(cmp.gf2_rank == 7);
    printf("PASSED\n");
}

int main(void) {
    printf("=== Fooling Set Tests ===\n\n");
    test_fooling_create();
    test_fooling_eq();
    test_fooling_disj();
    test_fooling_rank_relation();
    printf("\nAll fooling set tests passed.\n");
    return 0;
}
