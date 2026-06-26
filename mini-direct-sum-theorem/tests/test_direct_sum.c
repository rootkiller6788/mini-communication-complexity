/**
 * @file test_direct_sum.c
 * @brief Tests for Direct Sum Theorems module.
 *
 * Tests cover L1 (definitions), L2 (core operations), L4 (bounds),
 * L5 (protocols), and L6 (canonical problems).
 */

#include "direct_sum.h"
#include "direct_product.h"
#include "direct_sum_amortization.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <time.h>

/* ------------------------------------------------------------------ *
 *  Test Helper: A simple base function for testing
 * ------------------------------------------------------------------ */

/**
 * @brief XOR function for testing: f(x,y) = (x != y).
 */
static bool test_func_xor(size_t x, size_t y, void *ctx) {
    (void)ctx;
    return (x != y);
}

/**
 * @brief AND function for testing: f(x,y) = (x > 0 && y > 0).
 */
static bool test_func_and(size_t x, size_t y, void *ctx) {
    (void)ctx;
    return (x > 0) && (y > 0);
}

/**
 * @brief Equality function for testing internal consistency.
 */
static bool test_func_eq(size_t x, size_t y, void *ctx) {
    (void)ctx;
    return (x == y);
}

/* ------------------------------------------------------------------ *
 *  L1 Tests: Instance Creation and Destruction
 * ------------------------------------------------------------------ */

static void test_l1_instance_create(void) {
    printf("  L1: Instance creation...\n");

    /* Normal creation */
    ds_instance_t *inst = ds_instance_create(10, 16, test_func_xor, NULL);
    assert(inst != NULL);
    assert(inst->n == 10);
    assert(inst->input_size == 16);
    assert(inst->base_func == test_func_xor);
    assert(inst->func_ctx == NULL);
    ds_instance_destroy(inst);

    /* Edge cases */
    assert(ds_instance_create(0, 16, test_func_xor, NULL) == NULL);
    assert(ds_instance_create(10, 0, test_func_xor, NULL) == NULL);
    assert(ds_instance_create(10, 16, NULL, NULL) == NULL);

    /* NULL-safe destroy */
    ds_instance_destroy(NULL);

    printf("  L1: PASSED\n");
}

static void test_l1_result_create(void) {
    printf("  L1: Result creation...\n");

    ds_result_t *res = ds_result_create(5);
    assert(res != NULL);
    assert(res->n == 5);
    assert(res->bits_communicated == 0);
    assert(res->verified == false);
    assert(res->outputs != NULL);

    /* Zero copies */
    ds_result_t *res0 = ds_result_create(0);
    assert(res0 != NULL);
    assert(res0->n == 0);
    assert(res0->outputs == NULL);

    ds_result_destroy(res);
    ds_result_destroy(res0);
    ds_result_destroy(NULL);

    printf("  L1: PASSED\n");
}

/* ------------------------------------------------------------------ *
 *  L2 Tests: Core Operations
 * ------------------------------------------------------------------ */

static void test_l2_apply_n(void) {
    printf("  L2: ds_apply_n...\n");

    size_t xs[] = {0, 1, 2, 3, 4};
    size_t ys[] = {0, 0, 2, 4, 4};
    bool out[5] = {0};

    ds_apply_n(test_func_eq, xs, ys, 5, out, NULL);

    /* x0==y0 -> true, x1!=y1 -> false, x2==y2 -> true,
     * x3!=y3 -> false, x4==y4 -> true */
    assert(out[0] == true);
    assert(out[1] == false);
    assert(out[2] == true);
    assert(out[3] == false);
    assert(out[4] == true);

    /* Test with NULL pointers (should not crash) */
    ds_apply_n(NULL, xs, ys, 5, out, NULL);
    ds_apply_n(test_func_eq, NULL, ys, 5, out, NULL);
    ds_apply_n(test_func_eq, xs, NULL, 5, out, NULL);
    ds_apply_n(test_func_eq, xs, ys, 0, out, NULL);

    printf("  L2: PASSED\n");
}

static void test_l2_output_comparison(void) {
    printf("  L2: Output comparison...\n");

    bool a[] = {true, false, true, true};
    bool b[] = {true, false, true, true};
    bool c[] = {true, true, true, true};
    bool d[] = {false, false, false, false};

    assert(ds_outputs_equal(a, b, 4) == true);
    assert(ds_outputs_equal(a, c, 4) == false);
    assert(ds_outputs_equal(a, d, 4) == false);

    assert(ds_output_hamming(a, b, 4) == 0);
    assert(ds_output_hamming(a, c, 4) == 1);
    assert(ds_output_hamming(a, d, 4) == 3);

    /* Edge cases */
    assert(ds_outputs_equal(NULL, b, 4) == false);
    assert(ds_outputs_equal(a, NULL, 4) == false);
    assert(ds_output_hamming(NULL, b, 4) == 0);

    printf("  L2: PASSED\n");
}

/* ------------------------------------------------------------------ *
 *  L3 Tests: Mathematical Structures
 * ------------------------------------------------------------------ */

static void test_l3_matrix(void) {
    printf("  L3: Implicit matrix...\n");

    ds_matrix_t *mat = ds_matrix_create(test_func_xor, NULL, 4, 3);
    assert(mat != NULL);
    assert(mat->input_size == 4);
    assert(mat->n == 3);
    /* total_rows = 4^3 = 64 */
    assert(mat->total_rows == 64);
    assert(mat->total_cols == 64);

    /* Get entry: f(x1,y1) && f(x2,y2) && f(x3,y3) */
    size_t x_vec[] = {0, 1, 2};
    size_t y_vec[] = {0, 1, 2};
    /* XOR(0,0)=0 -> false; XOR(1,1)=0 -> false; XOR(2,2)=0 -> false.
     * AND of three falses = false */
    bool entry = ds_matrix_get_entry(mat, x_vec, y_vec);
    assert(entry == false);

    /* XOR(0,1)=1 -> true; XOR(1,2)=1 -> true; XOR(2,3)=1 -> true.
     * AND of three trues = true */
    size_t y_vec2[] = {1, 2, 3};
    bool entry2 = ds_matrix_get_entry(mat, x_vec, y_vec2);
    assert(entry2 == true);

    /* Tensor rank */
    double trank = ds_tensor_rank(2.0, 3);
    assert(fabs(trank - 8.0) < 0.001);

    /* Log rank additivity */
    assert(ds_tensor_log_rank(5, 3) == 15);

    ds_matrix_destroy(mat);
    ds_matrix_destroy(NULL);

    printf("  L3: PASSED\n");
}

/* ------------------------------------------------------------------ *
 *  L4 Tests: Fundamental Theorems
 * ------------------------------------------------------------------ */

static void test_l4_bounds(void) {
    printf("  L4: Direct sum bounds...\n");

    /* Trivial upper bound */
    assert(ds_trivial_upper_bound(100, 5) == 500);
    assert(ds_trivial_upper_bound(0, 5) == 0);
    assert(ds_trivial_upper_bound(100, 0) == 0);

    /* FKN lower bound */
    size_t fkn = ds_deterministic_lower_bound_fkn(100, 5);
    /* ceil(5 * sqrt(100) / 8) = ceil(5 * 10 / 8) = ceil(6.25) = 7 */
    assert(fkn == 7);

    /* Strong direct sum */
    size_t strong = ds_strong_direct_sum_lower_bound(100, 5, true);
    assert(strong == 500);  /* n * D_f */

    size_t weak = ds_strong_direct_sum_lower_bound(100, 5, false);
    assert(weak == fkn);  /* Falls back to FKN */

    /* Randomized bound */
    size_t rand_bound = ds_randomized_bound_via_ic(2.5, 10);
    assert(rand_bound == 25);  /* ceil(25) */

    /* Information additivity */
    double ic_total = ds_information_additivity(3.5, 4);
    assert(fabs(ic_total - 14.0) < 0.001);

    /* Distributional direct sum */
    assert(ds_distributional_direct_sum(50, 6) == 300);

    /* Edge cases */
    assert(ds_trivial_upper_bound(1, 0) == 0);
    assert(ds_deterministic_lower_bound_fkn(0, 5) == 0);
    assert(ds_randomized_bound_via_ic(0.0, 5) == 0);

    printf("  L4: PASSED\n");
}

/* ------------------------------------------------------------------ *
 *  L5 Tests: Protocol Constructions
 * ------------------------------------------------------------------ */

static void test_l5_protocols(void) {
    printf("  L5: Protocol constructions...\n");

    ds_instance_t *inst = ds_instance_create(5, 16, test_func_xor, NULL);
    assert(inst != NULL);

    /* Naive independent protocol */
    ds_result_t *res = ds_result_create(5);
    assert(res != NULL);
    bool ok = ds_protocol_naive_independent(inst, 10, res);
    assert(ok == true);
    assert(res->bits_communicated == 50);  /* 5 * 10 */
    ds_result_destroy(res);

    /* Amortized compression protocol */
    res = ds_result_create(5);
    ok = ds_protocol_amortized_compression(inst, 2.5, res);
    assert(ok == true);
    /* ~5 * 2.5 + overhead */
    assert(res->bits_communicated > 0);
    ds_result_destroy(res);

    /* EQ amortized protocol */
    size_t xs[] = {1, 2, 3, 2, 1};
    size_t ys[] = {1, 2, 4, 2, 5};
    res = ds_result_create(5);
    ok = ds_protocol_eq_n_amortized(5, xs, ys, res);
    assert(ok == true);
    assert(res->bits_communicated > 0);
    assert(res->outputs[0] == true);   /* 1==1 */
    assert(res->outputs[1] == true);   /* 2==2 */
    assert(res->outputs[2] == false);  /* 3!=4 */
    assert(res->outputs[3] == true);   /* 2==2 */
    assert(res->outputs[4] == false);  /* 1!=5 */
    ds_result_destroy(res);

    /* Shared randomness */
    res = ds_result_create(5);
    ok = ds_protocol_shared_randomness(inst, 12345, res);
    assert(ok == true);
    assert(res->bits_communicated > 0);
    ds_result_destroy(res);

    /* Compress transcripts */
    uint8_t t1[] = {0,1,0,1}, t2[] = {1,0,1,0,1}, t3[] = {0,0,1,1,1,1};
    uint8_t t4[] = {1,1,1,0,0,0,0}, t5[] = {0,1,0,1,0,1,0,1};
    const uint8_t *transcripts[] = {t1, t2, t3, t4, t5};
    size_t lens[] = {4, 5, 6, 7, 8};
    res = ds_result_create(5);
    ok = ds_protocol_compress_transcripts(inst, transcripts, lens, res);
    assert(ok == true);
    assert(res->bits_communicated > 0);
    ds_result_destroy(res);

    ds_instance_destroy(inst);

    /* Edge cases */
    ds_result_t *res0 = ds_result_create(0);
    assert(ds_protocol_naive_independent(NULL, 10, res0) == false);
    ds_result_destroy(res0);

    printf("  L5: PASSED\n");
}

/* ------------------------------------------------------------------ *
 *  L5 Tests: Gap Analysis
 * ------------------------------------------------------------------ */

static void test_l5_gap_analysis(void) {
    printf("  L5: Gap analysis...\n");

    /* Gap = D_fn / (n * D_f) */
    double gap = ds_gap_analysis(50, 10, 5);
    /* 50 / 50 = 1.0 */
    assert(fabs(gap - 1.0) < 0.001);

    /* Gap > 1 (harder than independent) */
    gap = ds_gap_analysis(100, 10, 5);
    /* 100 / 50 = 2.0 */
    assert(fabs(gap - 2.0) < 0.001);

    /* Amortized per copy */
    double apc = ds_amortized_per_copy(50, 5);
    assert(fabs(apc - 10.0) < 0.001);

    /* Savings ratio */
    double savings = ds_savings_ratio(50, 10, 5);
    assert(fabs(savings - 0.0) < 0.001);  /* No savings */

    savings = ds_savings_ratio(30, 10, 5);
    assert(savings > 0.0);  /* Positive savings */

    /* Detect strong direct sum */
    double conf = ds_detect_strong_direct_sum(test_func_xor, NULL, 16, 0.8, 12);
    assert(conf >= 0.0 && conf <= 1.0);

    /* Edge cases */
    assert(ds_gap_analysis(50, 0, 5) == HUGE_VAL);
    assert(ds_savings_ratio(50, 0, 5) == 0.0);

    printf("  L5: PASSED\n");
}

/* ------------------------------------------------------------------ *
 *  L6 Tests: Canonical Problems
 * ------------------------------------------------------------------ */

static void test_l6_canonical(void) {
    printf("  L6: Canonical problems...\n");

    /* EQ^n */
    assert(ds_eq_n_deterministic(3, 10) == 33);  /* 3 * (10+1) */
    assert(ds_eq_n_randomized(3, 10) > 0);
    assert(ds_eq_n_deterministic(0, 10) == 0);

    /* DISJ^n */
    assert(ds_disj_n_deterministic(3, 10) == 33);
    assert(ds_disj_n_randomized(3, 10) > 0);

    /* IP^n */
    assert(ds_ip_n_deterministic(3, 10) == 33);

    /* GT^n */
    size_t gt = ds_gt_n_deterministic(5, 16);
    /* ceil(log2(17)) = 5; 5 * (5+1) = 30 */
    assert(gt > 0);

    /* Direct sum exponent */
    size_t samples[] = {10, 20, 45, 90};
    double alpha = ds_direct_sum_exponent(samples, 4);
    assert(alpha > 0.0);

    printf("  L6: PASSED\n");
}

/* ------------------------------------------------------------------ *
 *  L6 Tests: Input Generation
 * ------------------------------------------------------------------ */

static void test_l6_inputs(void) {
    printf("  L6: Input generation...\n");

    size_t xs[100], ys[100];

    /* Random inputs */
    ds_generate_random_inputs(100, 256, xs, ys);
    for (int i = 0; i < 100; i++) {
        assert(xs[i] < 256);
        assert(ys[i] < 256);
    }

    /* Correlated inputs with p_match = 1.0 (always equal) */
    ds_generate_correlated_inputs(50, 256, 1.0, xs, ys);
    for (int i = 0; i < 50; i++) {
        assert(xs[i] == ys[i]);
    }

    /* Edge cases */
    ds_generate_random_inputs(0, 256, xs, ys);
    ds_generate_correlated_inputs(0, 256, 0.5, xs, ys);

    printf("  L6: PASSED\n");
}

/* ------------------------------------------------------------------ *
 *  Verify result test
 * ------------------------------------------------------------------ */

static void test_verify_result(void) {
    printf("  Verify result...\n");

    ds_instance_t *inst = ds_instance_create(3, 16, test_func_eq, NULL);
    assert(inst != NULL);

    size_t xs[] = {1, 2, 3};
    size_t ys[] = {1, 5, 3};
    ds_result_t *res = ds_result_create(3);

    res->outputs[0] = true;   /* 1==1 -> correct */
    res->outputs[1] = false;  /* 2!=5 -> correct */
    res->outputs[2] = true;   /* 3==3 -> correct */

    bool ok = ds_verify_result(inst, xs, ys, res);
    assert(ok == true);
    assert(res->verified == true);

    /* Wrong output */
    res->outputs[1] = true;   /* Wrong! */
    ok = ds_verify_result(inst, xs, ys, res);
    assert(ok == false);
    assert(res->verified == false);

    /* NULL safety -- test before destroying */
    assert(ds_verify_result(NULL, xs, ys, res) == false);
    ds_result_t *res_null = NULL;
    assert(ds_verify_result(inst, NULL, ys, res) == false);
    assert(ds_verify_result(inst, xs, NULL, res) == false);
    assert(ds_verify_result(inst, xs, ys, res_null) == false);

    ds_result_destroy(res);
    ds_instance_destroy(inst);

    printf("  Verify: PASSED\n");
}

/* ------------------------------------------------------------------ *
 *  Direct Product Tests
 * ------------------------------------------------------------------ */

static void test_direct_product(void) {
    printf("  Direct product tests...\n");

    /* Instance creation */
    dp_instance_t *inst = dp_instance_create(5, 16, test_func_xor, NULL, 0.66);
    assert(inst != NULL);
    assert(inst->n == 5);
    assert(fabs(inst->target_success - 0.66) < 0.001);

    /* Raz bound */
    size_t raz = dp_raz_lower_bound(100, 5, 0.33, 0.1);
    assert(raz > 0);

    /* KSW bound */
    size_t ksw = dp_ksw_lower_bound(100, 5, 16);
    assert(ksw > 0);

    /* Sherstov bound */
    size_t sher = dp_sherstov_lower_bound(100, 5, 0.66);
    assert(sher > 0);

    /* Error amplification */
    size_t reps = dp_error_amplification_reps(0.1, 0.01, 10);
    assert(reps > 0);

    /* Independence success */
    double prob = dp_independent_success_prob(0.9, 3);
    assert(fabs(prob - 0.729) < 0.001);

    /* Tradeoff curve */
    double C_n, s_n;
    dp_tradeoff_curve(100, 0.9, 3, &C_n, &s_n);
    assert(C_n == 300.0);
    assert(fabs(s_n - 0.729) < 0.001);

    /* XOR lemma */
    size_t xor_bound = dp_xor_lemma_bound(0.3, 5, 100);
    assert(xor_bound > 0);

    /* Distributional DP */
    size_t ddp = dp_distributional_direct_product(100, 5, 0.1, 0.1);
    (void)ddp;  /* May be 0 due to constant factor */

    /* Quantum DP */
    size_t qdp = dp_quantum_direct_product(100, 5);
    assert(qdp > 0);

    /* Protocol strategies -- use inst before destroying */
    bool outputs[5];
    size_t cost;
    bool ok = dp_protocol_independent(inst, 10, outputs, &cost);
    assert(ok == true);
    assert(cost == 50);

    ok = dp_protocol_adaptive(inst, outputs, &cost);
    assert(ok == true);
    assert(cost > 0);

    ok = dp_protocol_majority_vote(inst, 10, 3, outputs, &cost);
    assert(ok == true);
    assert(cost == 150);  /* 5 * 3 * 10 */

    dp_instance_destroy(inst);

    /* Hardness */
    assert(dp_eq_n_hardness(5) > 0);
    assert(dp_disj_n_hardness(5) == 25);
    assert(dp_ip_n_hardness(5) == 25);

    double successes[] = {0.9, 0.81, 0.66, 0.43};
    double beta = dp_hardness_amplification_exponent(successes, 4);
    assert(beta > 0.0);

    printf("  Direct product: PASSED\n");
}

/* ------------------------------------------------------------------ *
 *  Amortization Tests
 * ------------------------------------------------------------------ */

static void test_amortization(void) {
    printf("  Amortization tests...\n");

    /* Tracker */
    dsa_tracker_t tracker;
    dsa_tracker_init(&tracker);

    dsa_tracker_record(&tracker, 1, 100);
    dsa_tracker_record(&tracker, 2, 150);
    dsa_tracker_record(&tracker, 4, 200);

    assert(tracker.total_runs == 3);
    assert(tracker.total_copies == 7);
    assert(tracker.total_bits == 450);

    double avg = dsa_tracker_average(&tracker);
    assert(fabs(avg - 450.0 / 7.0) < 0.001);

    double var = dsa_tracker_variance(&tracker);
    assert(var >= 0.0);

    double asym = dsa_tracker_asymptotic(&tracker);
    assert(asym > 0.0);

    /* Gap and savings */
    double gap = dsa_gap(200, 100, 5);
    /* 200 / (5*100) = 0.4 */
    assert(fabs(gap - 0.4) < 0.001);

    double savings = dsa_savings(200, 100, 5);
    assert(fabs(savings - 0.6) < 0.001);

    /* Growth classification */
    size_t samples[] = {10, 20, 40, 80, 160};
    dsa_growth_class_t gc = dsa_classify_growth(samples, 5);
    assert(gc != DSA_GROWTH_UNKNOWN);

    /* Power law fit */
    double C, alpha;
    size_t ns[] = {1, 2, 4, 8, 16};
    double r2 = dsa_fit_power_law(samples, ns, 5, &C, &alpha);
    assert(r2 > 0.0);

    /* Informational limit */
    double limit = dsa_informational_limit(3.5, 100);
    assert(fabs(limit - 3.5) < 0.001);

    /* Canonical amortization */
    double eq_amort = dsa_eq_amortized_randomized(10, 32);
    assert(eq_amort > 0.0);

    double disj_amort = dsa_disj_amortized_randomized(10, 100);
    assert(disj_amort > 0.0);

    double gt_amort = dsa_gt_amortized_deterministic(10, 32);
    assert(gt_amort > 0.0);

    /* Batch processing */
    size_t xs[] = {5, 3, 8, 1, 9, 2, 7, 4};
    size_t ys[] = {5, 6, 8, 1, 9, 0, 7, 4};
    bool outputs[8];
    size_t total_cost;

    bool ok = dsa_batch_sorted(xs, ys, 8, test_func_eq, NULL, outputs, &total_cost);
    assert(ok == true);
    assert(total_cost > 0);

    ok = dsa_batch_divide_conquer(xs, ys, 8, test_func_eq, NULL, outputs, &total_cost);
    assert(ok == true);

    ok = dsa_batch_hash_verify(xs, ys, 8, 16, outputs, &total_cost);
    assert(ok == true);

    ok = dsa_batch_cost_sharing(xs, ys, 8, 16, test_func_eq, NULL, outputs, &total_cost);
    assert(ok == true);

    /* AEI */
    double aei = dsa_amortization_efficiency_index(samples, ns, 5);
    assert(aei > 0.0);

    printf("  Amortization: PASSED\n");
}

/* ================================================================== *
 *  Main
 * ================================================================== */

int main(void) {
    printf("=== mini-direct-sum-theorem Tests ===\n");

    test_l1_instance_create();
    test_l1_result_create();
    test_l2_apply_n();
    test_l2_output_comparison();
    test_l3_matrix();
    test_l4_bounds();
    test_l5_protocols();
    test_l5_gap_analysis();
    test_l6_canonical();
    test_l6_inputs();
    test_verify_result();
    test_direct_product();
    test_amortization();

    printf("\n=== All Tests Passed ===\n");
    return 0;
}
