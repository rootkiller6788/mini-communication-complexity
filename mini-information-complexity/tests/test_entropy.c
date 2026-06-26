#include "info_complexity.h"
#include "info_distributions.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

#define TEST_PASS() printf("  PASS: %s\n", __func__)
#define TEST_ASSERT(cond, msg) do { if (!(cond)) { fprintf(stderr, "FAIL %s:%d: %s -- %s\n", __FILE__, __LINE__, __func__, msg); exit(1); } } while(0)
#define TEST_ASSERT_FEQ(a, b, tol, msg) do { if (fabs((a)-(b)) > (tol)) { fprintf(stderr, "FAIL %s:%d: %s -- %s (%.6f vs %.6f)\n", __FILE__, __LINE__, __func__, msg, a, b); exit(1); } } while(0)

static void test_entropy_binary(void) {
    TEST_ASSERT_FEQ(entropy_binary(0.0), 0.0, 1e-10, "H(0)=0");
    TEST_ASSERT_FEQ(entropy_binary(1.0), 0.0, 1e-10, "H(1)=0");
    TEST_ASSERT_FEQ(entropy_binary(0.5), 1.0, 1e-10, "H(0.5)=1");
    TEST_ASSERT(entropy_binary(0.3) > 0.8 && entropy_binary(0.3) < 1.0, "0<H(0.3)<1");
    TEST_PASS();
}

static void test_entropy_discrete(void) {
    double p1[] = {0.5, 0.5};
    TEST_ASSERT_FEQ(entropy_discrete(p1, 2), 1.0, 1e-10, "H(0.5,0.5)=1");

    double p2[] = {1.0, 0.0};
    TEST_ASSERT_FEQ(entropy_discrete(p2, 2), 0.0, 1e-10, "H(1,0)=0");

    double p3[] = {0.25, 0.25, 0.25, 0.25};
    TEST_ASSERT_FEQ(entropy_discrete(p3, 4), 2.0, 1e-10, "H(4-uniform)=2");

    double p4[] = {0.0};
    TEST_ASSERT_FEQ(entropy_discrete(p4, 0), 0.0, 1e-10, "H(empty)=0");

    TEST_ASSERT_FEQ(entropy_discrete(NULL, 5), 0.0, 1e-10, "H(null)=0");
    TEST_PASS();
}

static void test_kl_divergence(void) {
    double p[] = {0.5, 0.5};
    double q[] = {0.5, 0.5};
    TEST_ASSERT_FEQ(kl_divergence(p, q, 2), 0.0, 1e-10, "D(P||P)=0");

    double p2[] = {1.0, 0.0};
    double q2[] = {0.5, 0.5};
    double d = kl_divergence(p2, q2, 2);
    TEST_ASSERT(d > 0.9 && d < 1.1, "D((1,0)||(0.5,0.5))~1");

    TEST_ASSERT_FEQ(kl_divergence(p, q, 0), 0.0, 1e-10, "D(empty)=0");
    TEST_PASS();
}

static void test_mutual_information(void) {
    /* Independent: X and Y uniform on {0,1} */
    double joint_indep[] = {0.25, 0.25, 0.25, 0.25};
    double mi_indep = mutual_information(joint_indep, 2, 2);
    TEST_ASSERT_FEQ(mi_indep, 0.0, 1e-10, "I(X;Y)=0 for independent");

    /* Perfectly correlated: X=Y */
    double joint_corr[] = {0.5, 0.0, 0.0, 0.5};
    double mi_corr = mutual_information(joint_corr, 2, 2);
    TEST_ASSERT_FEQ(mi_corr, 1.0, 1e-10, "I(X;Y)=1 for perfectly correlated");

    TEST_PASS();
}

static void test_jensen_shannon(void) {
    double p[] = {1.0, 0.0};
    double q[] = {0.0, 1.0};
    double jsd = jensen_shannon_divergence(p, q, 2);
    TEST_ASSERT_FEQ(jsd, 1.0, 1e-10, "JSD((1,0)||(0,1))=1");

    double u[] = {0.5, 0.5};
    TEST_ASSERT_FEQ(jensen_shannon_divergence(u, u, 2), 0.0, 1e-10, "JSD(P||P)=0");
    TEST_PASS();
}

static void test_transcript(void) {
    cc_transcript_t *t = cc_transcript_create(10);
    TEST_ASSERT(t != NULL, "create transcript");
    TEST_ASSERT(t->length == 0, "empty transcript");

    cc_transcript_append(t, 0, 0);
    cc_transcript_append(t, 1, 1);
    cc_transcript_append(t, 0, 0);
    TEST_ASSERT(t->length == 3, "append 3 bits");
    TEST_ASSERT(t->bits[0] == 0, "bit 0");
    TEST_ASSERT(t->bits[1] == 1, "bit 1");

    cc_transcript_t *t2 = cc_transcript_clone(t);
    TEST_ASSERT(cc_transcript_equal(t, t2), "clone equal");
    cc_transcript_destroy(t2);

    cc_transcript_reset(t);
    TEST_ASSERT(t->length == 0, "reset");

    cc_transcript_destroy(t);
    cc_transcript_destroy(NULL);
    TEST_PASS();
}

int main(void) {
    printf("=== Test: Entropy and Information Measures ===\n");
    test_entropy_binary();
    test_entropy_discrete();
    test_kl_divergence();
    test_mutual_information();
    test_jensen_shannon();
    test_transcript();
    printf("=== All entropy tests passed ===\n");
    return 0;
}