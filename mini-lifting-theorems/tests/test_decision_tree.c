/**
 * @file test_decision_tree.c
 * @brief Tests for Decision Tree Model and Query Complexity
 */

#include "decision_tree.h"
#include "query_complexity.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>
#include <math.h>

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(msg) do { printf("FAILED: %s\n", msg); } while(0)

/* Test Boolean function creation and evaluation */
static void test_bool_func_create(void) {
    TEST("bool_func_create and eval");
    uint8_t *tt = calloc(8, sizeof(uint8_t));
    /* AND of 3 bits: only output 1 when all inputs are 1 (index 7) */
    tt[7] = 1;
    bool_func_t *f = bool_func_create(3, tt);
    assert(f != NULL);
    assert(f->n == 3);

    uint8_t bits[] = {1, 1, 1};
    assert(bool_func_eval(f, bits) == 1);
    bits[0] = 0;
    assert(bool_func_eval(f, bits) == 0);
    assert(bool_func_eval_int(f, 7) == 1);
    assert(bool_func_eval_int(f, 0) == 0);

    bool_func_destroy(f);
    PASS();
}

/* Test named function creation */
static void test_bool_func_from_name(void) {
    TEST("bool_func_from_name PARITY");
    bool_func_t *f = bool_func_from_name(3, "PARITY");
    assert(f != NULL);
    assert(bool_func_eval_int(f, 0) == 0); /* 000 -> 0 */
    assert(bool_func_eval_int(f, 1) == 1); /* 001 -> 1 */
    assert(bool_func_eval_int(f, 3) == 0); /* 011 -> 0 */
    assert(bool_func_eval_int(f, 7) == 1); /* 111 -> 1 */
    bool_func_destroy(f);
    PASS();

    TEST("bool_func_from_name AND/OR");
    f = bool_func_from_name(3, "AND");
    assert(f != NULL);
    assert(bool_func_eval_int(f, 7) == 1);
    assert(bool_func_eval_int(f, 6) == 0);
    bool_func_destroy(f);

    f = bool_func_from_name(3, "OR");
    assert(f != NULL);
    assert(bool_func_eval_int(f, 0) == 0);
    assert(bool_func_eval_int(f, 1) == 1);
    bool_func_destroy(f);

    f = bool_func_from_name(3, "CONST0");
    assert(f != NULL);
    assert(bool_func_eval_int(f, 5) == 0);
    bool_func_destroy(f);

    f = bool_func_from_name(3, "CONST1");
    assert(f != NULL);
    assert(bool_func_eval_int(f, 5) == 1);
    bool_func_destroy(f);
    PASS();

    TEST("bool_func_from_name INVALID");
    bool_func_t *nf = bool_func_from_name(3, "NONEXISTENT");
    assert(nf == NULL);
    PASS();
}

/* Test decision tree creation and evaluation */
static void test_dt_create_eval(void) {
    TEST("decision_tree create and evaluate");
    decision_tree_t *tree = dt_create(3);
    assert(tree != NULL);
    assert(tree->n == 3);
    assert(tree->root != NULL);

    uint8_t input[] = {0, 0, 0};
    assert(dt_evaluate(tree, input) == 0); /* Default leaf 0 */
    dt_destroy(tree);
    PASS();
}

/* Test decision tree verification */
static void test_dt_verify(void) {
    TEST("dt_verify with trivial tree");
    bool_func_t *f = bool_func_from_name(2, "CONST0");
    decision_tree_t *tree = dt_create(2);
    /* Default leaf is 0, so it should verify against CONST0 */
    assert(dt_verify(tree, f));
    bool_func_destroy(f);
    dt_destroy(tree);
    PASS();
}

/* Test decision tree depth */
static void test_dt_depth(void) {
    TEST("dt_compute_depth");
    bool_func_t *f = bool_func_from_name(2, "AND");
    /* Build a simple tree: query bit0, if 0->0, if 1-> query bit1, if 1->1 else 0 */
    dt_node_t *leaf0_0 = dt_node_leaf(0);
    dt_node_t *leaf1_0 = dt_node_leaf(0);
    dt_node_t *leaf1_1 = dt_node_leaf(1);
    dt_node_t *inner1 = dt_node_internal(1, leaf1_0, leaf1_1);
    dt_node_t *root = dt_node_internal(0, leaf0_0, inner1);
    decision_tree_t *tree = dt_create(2);
    dt_node_destroy(tree->root);
    tree->root = root;
    assert(dt_compute_depth(tree) == 2);
    assert(dt_verify(tree, f));
    assert(dt_count_leaves(tree) == 3);
    dt_destroy(tree);
    bool_func_destroy(f);
    PASS();
}

/* Test sensitivity */
static void test_sensitivity(void) {
    TEST("sensitivity PARITY");
    bool_func_t *f = bool_func_from_name(3, "PARITY");
    /* PARITY: flipping any bit changes the output */
    assert(dt_sensitivity(f, 0) == 3);
    assert(dt_max_sensitivity(f) == 3);
    bool_func_destroy(f);
    PASS();
}

/* Test block sensitivity */
static void test_block_sensitivity(void) {
    TEST("block_sensitivity");
    bool_func_t *f = bool_func_from_name(3, "AND");
    /* AND at 111: each single bit is a disjoint block that flips the output.
     * So bs(AND,111) = 3 (all 3 bits are disjoint blocks of size 1). */
    assert(dt_block_sensitivity(f, 7) == 3);
    assert(dt_max_block_sensitivity(f) <= 3);
    bool_func_destroy(f);
    PASS();
}

/* Test certificate complexity */
static void test_certificate(void) {
    TEST("certificate complexity");
    bool_func_t *f = bool_func_from_name(3, "OR");
    /* For OR, at input 0 (all 0s), any single bit being 1 makes f=1.
     * Certificate for 0: need to verify all 3 bits are 0. */
    size_t cert = dt_certificate_complexity(f, 0);
    assert(cert > 0);
    bool_func_destroy(f);
    PASS();
}

/* Test greedy decision tree construction */
static void test_greedy_build(void) {
    TEST("dt_greedy_build AND");
    bool_func_t *f = bool_func_from_name(3, "AND");
    decision_tree_t *dt = dt_greedy_build(f);
    assert(dt != NULL);
    assert(dt_verify(dt, f));
    assert(dt_compute_depth(dt) == 3);
    dt_destroy(dt);
    bool_func_destroy(f);
    PASS();

    TEST("dt_greedy_build OR");
    f = bool_func_from_name(3, "OR");
    dt = dt_greedy_build(f);
    assert(dt != NULL);
    assert(dt_verify(dt, f));
    assert(dt_compute_depth(dt) == 3);
    dt_destroy(dt);
    bool_func_destroy(f);
    PASS();
}

/* Test Fourier/Walsh-Hadamard */
static void test_fourier(void) {
    TEST("Fourier coefficients AND2");
    bool_func_t *f = bool_func_from_name(2, "AND");
    double *coeffs = dt_fourier_coefficients(f);
    assert(coeffs != NULL);
    /* For AND on 2 bits: f = 1/4 - 1/4(-1)^{x1} - 1/4(-1)^{x2} + 1/4(-1)^{x1+x2} */
    /* Check that we have at most degree 2 */
    size_t deg = dt_degree_exact(f);
    assert(deg == 2);
    free(coeffs);
    bool_func_destroy(f);
    PASS();
}

/* Test subcube operations */
static void test_subcube(void) {
    TEST("subcube operations");
    cube_bit_t pattern[] = {CB_FREE, CB_FIXED_0, CB_FREE};
    subcube_t *cube = subcube_create(3, pattern);
    assert(cube != NULL);
    assert(subcube_size(cube) == 4);
    assert(subcube_dimension(cube) == 2);
    assert(subcube_contains(cube, 0));   /* 000 */
    assert(subcube_contains(cube, 4));   /* 100 */
    assert(!subcube_contains(cube, 2));  /* 010 — bit1 is fixed to 0 */
    assert(!subcube_contains(cube, 6));  /* 110 — bit1 is fixed to 0 */
    subcube_destroy(cube);
    PASS();
}

/* Test query complexity measures */
static void test_qc_measures(void) {
    TEST("qc_deterministic AND3");
    bool_func_t *f = bool_func_from_name(3, "AND");
    size_t D = qc_deterministic(f);
    assert(D == 3);
    bool_func_destroy(f);
    PASS();

    TEST("qc sensitivity vs block sensitivity");
    f = bool_func_from_name(3, "PARITY");
    assert(qc_verify_sensitivity_conjecture(f));
    assert(qc_verify_certificate_lower_bound(f));
    assert(qc_verify_standard_chain(f));
    bool_func_destroy(f);
    PASS();
}

/* Test query algorithm builders */
static void test_qc_builders(void) {
    TEST("qc_build_or_tree");
    decision_tree_t *dt = qc_build_or_tree(3);
    assert(dt != NULL);
    bool_func_t *f = bool_func_from_name(3, "OR");
    assert(dt_verify(dt, f));
    assert(dt_compute_depth(dt) == 3);
    dt_destroy(dt);
    bool_func_destroy(f);
    PASS();

    TEST("qc_build_and_tree");
    dt = qc_build_and_tree(3);
    assert(dt != NULL);
    f = bool_func_from_name(3, "AND");
    assert(dt_verify(dt, f));
    dt_destroy(dt);
    bool_func_destroy(f);
    PASS();

    TEST("qc_build_parity_tree");
    dt = qc_build_parity_tree(3);
    assert(dt != NULL);
    f = bool_func_from_name(3, "PARITY");
    assert(dt_verify(dt, f));
    dt_destroy(dt);
    bool_func_destroy(f);
    PASS();
}

int main(void) {
    printf("=== Decision Tree Tests ===\n");
    test_bool_func_create();
    test_bool_func_from_name();
    test_dt_create_eval();
    test_dt_verify();
    test_dt_depth();
    test_sensitivity();
    test_block_sensitivity();
    test_certificate();
    test_greedy_build();
    test_fourier();
    test_subcube();
    test_qc_measures();
    test_qc_builders();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return tests_passed == tests_run ? 0 : 1;
}