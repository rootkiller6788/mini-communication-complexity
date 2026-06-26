/**
 * @file test_lifting.c
 * @brief Tests for Lifting Theorem Core Functions
 */

#include "lifting_core.h"
#include "gadgets.h"
#include "decision_tree.h"
#include "query_complexity.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>

static int tests_run = 0, tests_passed = 0;

#define TEST(n) do { tests_run++; printf("  TEST: %s ... ", n); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(m) do { printf("FAILED: %s\n", m); } while(0)

/* Test gadget creation and evaluation */
static void test_gadget_basics(void) {
    TEST("gadget NAND creation and eval");
    gadget_t *g = gadget_from_name("NAND", 0);
    assert(g != NULL);
    assert(gadget_eval(g, 0, 0) == 1);
    assert(gadget_eval(g, 0, 1) == 1);
    assert(gadget_eval(g, 1, 0) == 1);
    assert(gadget_eval(g, 1, 1) == 0);
    gadget_destroy(g);
    PASS();

    TEST("gadget XOR");
    g = gadget_from_name("XOR", 0);
    assert(g != NULL);
    assert(gadget_eval(g, 0, 0) == 0);
    assert(gadget_eval(g, 0, 1) == 1);
    assert(gadget_eval(g, 1, 0) == 1);
    assert(gadget_eval(g, 1, 1) == 0);
    gadget_destroy(g);
    PASS();
}

/* Test gadget properties */
static void test_gadget_properties(void) {
    TEST("gadget symmetry");
    gadget_t *nxor = gadget_from_name("XOR", 0);
    gadget_t *neq = gadget_from_name("NAND", 0);
    assert(gadget_is_symmetric(nxor));
    assert(gadget_is_symmetric(neq));
    gadget_destroy(nxor);
    gadget_destroy(neq);
    PASS();

    TEST("gadget equality");
    gadget_t *g1 = gadget_from_name("NAND", 0);
    gadget_t *g2 = gadget_from_name("NAND", 0);
    assert(gadget_equal(g1, g2));
    gadget_t *g3 = gadget_from_name("NOR", 0);
    assert(!gadget_equal(g1, g3));
    gadget_destroy(g1); gadget_destroy(g2); gadget_destroy(g3);
    PASS();
}

/* Test gadget communication complexity */
static void test_gadget_cc(void) {
    TEST("gadget deterministic CC");
    gadget_t *nand = gadget_from_name("NAND", 0);
    assert(gadget_deterministic_cc(nand) == 2);
    gadget_t *xor = gadget_from_name("XOR", 0);
    assert(gadget_deterministic_cc(xor) == 2);
    gadget_destroy(nand);
    gadget_destroy(xor);
    PASS();

    TEST("gadget randomized CC");
    gadget_t *eq = gadget_from_name("EQ", 4);
    assert(gadget_randomized_cc(eq, 0.333) == 2);
    gadget_destroy(eq);
    PASS();
}

/* Test composed function */
static void test_composed_func(void) {
    TEST("composed function creation and eval");
    bool_func_t *f = bool_func_from_name(2, "AND");
    gadget_t *g = gadget_from_name("NAND", 0);
    composed_func_t *cf = composed_func_create(f, g);
    assert(cf != NULL);
    assert(cf->n == 2);

    /* AND o NAND^2: F((x1,x2), (y1,y2)) = NAND(x1,y1) AND NAND(x2,y2) */
    size_t alice[] = {0, 0}; /* Both NAND inputs 0 -> outputs are 1,1 -> AND(1,1)=1 */
    size_t bob[]   = {0, 0};
    assert(composed_func_eval(cf, alice, bob) == 1);

    alice[0] = 1; alice[1] = 1; bob[0] = 1; bob[1] = 1;
    /* NAND(1,1)=0,0 -> AND(0,0)=0 */
    assert(composed_func_eval(cf, alice, bob) == 0);

    composed_func_destroy(cf);
    bool_func_destroy(f);
    gadget_destroy(g);
    PASS();
}

/* Test lifting lower bounds */
static void test_lifting_lower_bounds(void) {
    TEST("lifting log-rank lower bound");
    bool_func_t *f = bool_func_from_name(2, "PARITY");
    gadget_t *g = gadget_from_name("NAND", 0);
    composed_func_t *cf = composed_func_create(f, g);
    assert(cf != NULL);
    size_t lb = lifting_lower_bound_log_rank(cf);
    assert(lb > 0);
    composed_func_destroy(cf);
    bool_func_destroy(f);
    gadget_destroy(g);
    PASS();

    TEST("lifting fooling lower bound");
    f = bool_func_from_name(2, "AND");
    g = gadget_from_name("NAND", 0);
    cf = composed_func_create(f, g);
    assert(cf != NULL);
    lb = lifting_lower_bound_fooling(cf);
    assert(lb != SIZE_MAX);
    composed_func_destroy(cf);
    bool_func_destroy(f);
    gadget_destroy(g);
    PASS();
}

/* Test lifting theorem verification */
static void test_lifting_theorem_verify(void) {
    TEST("lifting theorem verify");
    bool_func_t *f = bool_func_from_name(2, "AND");
    gadget_t *g = gadget_from_name("NAND", 0);
    size_t lower, upper;
    double ratio = lifting_theorem_verify(f, g, &lower, &upper);
    assert(ratio > 0.0);
    assert(lower > 0);
    assert(upper > 0);
    bool_func_destroy(f);
    gadget_destroy(g);
    PASS();
}

/* Test Raz-McKenzie bound */
static void test_raz_mckenzie(void) {
    TEST("Raz-McKenzie bound");
    bool_func_t *f = bool_func_from_name(2, "PARITY");
    size_t lower, upper;
    size_t bound = raz_mckenzie_bound(f, 4, &lower, &upper);
    assert(bound > 0);
    bool_func_destroy(f);
    PASS();
}

/* Test composed input fooling pairs */
static void test_fooling_pairs(void) {
    TEST("composed input fooling pairs");
    bool_func_t *f = bool_func_from_name(2, "XOR"); /* XOR outer */
    gadget_t *g = gadget_from_name("NAND", 0);
    composed_func_t *cf = composed_func_create(f, g);

    composed_input_t *in1 = composed_input_create(2);
    composed_input_t *in2 = composed_input_create(2);

    in1->alice_inputs[0] = 0; in1->alice_inputs[1] = 0;
    in1->bob_inputs[0] = 0;   in1->bob_inputs[1] = 0;

    in2->alice_inputs[0] = 1; in2->alice_inputs[1] = 1;
    in2->bob_inputs[0] = 1;   in2->bob_inputs[1] = 1;

    /* Check that the fooling pair test doesn't crash */
    bool result = composed_input_is_fooling_pair(cf, in1, in2);
    (void)result;

    composed_input_destroy(in1);
    composed_input_destroy(in2);
    composed_func_destroy(cf);
    bool_func_destroy(f);
    gadget_destroy(g);
    PASS();
}

/* Test rectangle decomposition */
static void test_rect_decomp(void) {
    TEST("rectangle decomposition by DT");
    bool_func_t *f = bool_func_from_name(2, "AND");
    gadget_t *g = gadget_from_name("NAND", 0);
    composed_func_t *cf = composed_func_create(f, g);

    decision_tree_t *dt = dt_greedy_build(f);
    assert(dt != NULL);

    size_t nrects;
    composed_rectangle_t **rects = lifting_decompose_by_dt(cf, dt, &nrects);
    assert(rects != NULL);
    assert(nrects > 0);

    for (size_t i = 0; i < nrects; i++) composed_rect_destroy(rects[i]);
    free(rects);
    dt_destroy(dt);
    composed_func_destroy(cf);
    bool_func_destroy(f);
    gadget_destroy(g);
    PASS();
}

/* Test index gadget */
static void test_index_gadget(void) {
    TEST("INDEX gadget");
    size_t n = 4;
    gadget_t *idx = gadget_from_name("INDEX", n);
    assert(idx != NULL);
    assert(gadget_eval(idx, 0, 5) == 1);  /* y=5=0101, bit 0 = 1 */
    assert(gadget_eval(idx, 1, 5) == 0);  /* bit 1 of 5 = 0 */
    assert(gadget_eval(idx, 2, 5) == 1);  /* bit 2 of 5 = 1 */
    gadget_destroy(idx);
    PASS();
}

/* Test IP gadget */
static void test_ip_gadget(void) {
    TEST("IP gadget");
    gadget_t *ip = gadget_from_name("IP", 3);
    assert(ip != NULL);
    /* IP(3, 5) = 011 dot 101 = 0*1 + 1*0 + 1*1 = 1 */
    assert(gadget_eval(ip, 3, 5) == 1);
    /* IP(3, 3) = 011 dot 011 = 1+1 = 0 mod 2 */
    assert(gadget_eval(ip, 3, 3) == 0);
    gadget_destroy(ip);
    PASS();
}

int main(void) {
    printf("=== Lifting Theorem Tests ===\n");
    test_gadget_basics();
    test_gadget_properties();
    test_gadget_cc();
    test_composed_func();
    test_lifting_lower_bounds();
    test_lifting_theorem_verify();
    test_raz_mckenzie();
    test_fooling_pairs();
    test_rect_decomp();
    test_index_gadget();
    test_ip_gadget();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return tests_passed == tests_run ? 0 : 1;
}