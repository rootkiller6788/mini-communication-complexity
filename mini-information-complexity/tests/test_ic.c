#include "info_complexity.h"
#include "info_direct_sum.h"
#include "info_compression.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

#define TEST_PASS() printf("  PASS: %s\n", __func__)
#define TEST_ASSERT(cond, msg) do { if (!(cond)) { fprintf(stderr, "FAIL %s:%d: %s -- %s\n", __FILE__, __LINE__, __func__, msg); exit(1); } } while(0)
#define TEST_ASSERT_FEQ(a, b, tol, msg) do { if (fabs((a)-(b)) > (tol)) { fprintf(stderr, "FAIL %s:%d: %s -- %s (%.6f vs %.6f)\n", __FILE__, __LINE__, __func__, msg, a, b); exit(1); } } while(0)

/* Sample context for testing */
typedef struct {
    size_t n;
    size_t counter;
} test_ctx_t;

static void identity_sampler(size_t *x, size_t *y, void *ctx) {
    test_ctx_t *tc = (test_ctx_t*)ctx;
    *x = tc->counter % tc->n;
    *y = (tc->counter / tc->n) % tc->n;
    tc->counter++;
}

static void trivial_protocol(size_t x, size_t y, cc_transcript_t *out, void *ctx) {
    (void)ctx;
    /* Send x and y as bits */
    for (size_t b = 0; b < 4; b++) {
        cc_transcript_append(out, (uint8_t)((x >> b) & 1), 0);
        cc_transcript_append(out, (uint8_t)((y >> b) & 1), 1);
    }
}

static void test_canonical_ic(void) {
    TEST_ASSERT(ic_eq(10) == 1.0, "IC(EQ)=1");
    TEST_ASSERT(ic_disj(100) > 5.0, "IC(DISJ) linear");
    TEST_ASSERT(ic_ip2(100) > 20.0, "IC(IP) linear");
    TEST_ASSERT(ic_gt(16) > 1.0, "IC(GT) log n");
    TEST_ASSERT(ic_index(100) > 20.0, "IC(INDEX) linear");
    TEST_PASS();
}

static void test_braverman_bound(void) {
    size_t b = braverman_compression_bound(10.0);
    TEST_ASSERT(b > 0, "compression bound positive");
    TEST_ASSERT(b < 10000, "compression bound finite");

    size_t b2 = braverman_compression_bound_eps(10.0, 0.01);
    TEST_ASSERT(b2 >= b, "eps bound >= default");
    TEST_PASS();
}

static void test_shannon_bound(void) {
    size_t lb = shannon_lower_bound(5.5);
    TEST_ASSERT(lb == 6, "Shannon lower bound ceil");

    size_t lb2 = shannon_lower_bound(0.0);
    TEST_ASSERT(lb2 == 0, "Shannon bound 0 for IC=0");
    TEST_PASS();
}

static void test_direct_sum_exact(void) {
    double ds = ic_direct_sum_exact(2.5, 4);
    TEST_ASSERT_FEQ(ds, 10.0, 1e-10, "direct sum exact: 4*2.5=10");

    double ds0 = ic_direct_sum_exact(3.0, 0);
    TEST_ASSERT_FEQ(ds0, 0.0, 1e-10, "direct sum k=0");
    TEST_PASS();
}

static void test_direct_product(void) {
    double bound = ic_direct_product_bound(5.0, 1.0, 10);
    TEST_ASSERT(bound < 0.01, "direct product: big gap -> low prob");

    double bound2 = ic_direct_product_bound(1.0, 5.0, 10);
    TEST_ASSERT(bound2 > 0.99, "direct product: excess CC -> high prob");
    TEST_PASS();
}

static void test_xor_lemma(void) {
    double lb = ic_xor_lemma_lower_bound(2.0, 5);
    TEST_ASSERT(lb > 7.5, "XOR lower bound");

    double ub = ic_xor_lemma_upper_bound(2.0, 5);
    TEST_ASSERT_FEQ(ub, 10.0, 1e-10, "XOR upper bound");
    TEST_ASSERT(lb <= ub, "lower <= upper");
    TEST_PASS();
}

static void test_chain_rule(void) {
    double bound = ic_chain_rule_bound(3.0, 4.0);
    TEST_ASSERT_FEQ(bound, 7.0, 1e-10, "chain rule: 3+4=7");
    TEST_PASS();
}

static void test_data_processing(void) {
    TEST_ASSERT(ic_data_processing_check(5.0, 3.0), "DPI: processed <= original");
    TEST_ASSERT(!ic_data_processing_check(3.0, 5.0), "DPI: fail when processed > original");
    TEST_PASS();
}

static void test_compression_bounds(void) {
    size_t ow = one_way_compression_bound(NULL, 10, NULL, 0.1);
    TEST_ASSERT(ow == 0, "null message returns 0");

    size_t sm = sm_compression_bound(5.0, 3.0, 0.01);
    TEST_ASSERT(sm > 0, "SM compression positive");

    size_t mr = multi_round_compression_bound(10.0, 5, 0.01);
    TEST_ASSERT(mr > 10, "multi-round overhead");
    TEST_PASS();
}

int main(void) {
    printf("=== Test: Information Cost and Theorems ===\n");
    test_canonical_ic();
    test_braverman_bound();
    test_shannon_bound();
    test_direct_sum_exact();
    test_direct_product();
    test_xor_lemma();
    test_chain_rule();
    test_data_processing();
    test_compression_bounds();

    /* Monte Carlo IC estimation (small test) */
    test_ctx_t ctx = { .n = 8, .counter = 0 };
    double ic = ic_estimate(identity_sampler, trivial_protocol, 100, &ctx);
    TEST_ASSERT(ic >= 0.0, "IC estimate nonnegative");
    printf("  IC estimate: %.4f bits\n", ic);

    printf("=== All IC tests passed ===\n");
    return 0;
}