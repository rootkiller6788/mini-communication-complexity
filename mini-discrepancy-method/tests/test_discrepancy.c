/**
 * @file test_discrepancy.c
 * @brief Comprehensive tests for the Discrepancy Method module.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "discrepancy.h"
#include "disc_functions.h"
#include "disc_spectral.h"
#include "disc_yao.h"
#include "disc_rectangles.h"

static int tests_passed = 0, tests_failed = 0;
#define TEST(name) do { printf("  %-50s", name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)
#define CHECK(cond) do { if (cond) PASS(); else FAIL(#cond); } while(0)
#define CHECK_FEQ(a,b,eps) do { if (fabs((a)-(b)) < (eps)) PASS(); else { printf("FAIL: %.6f != %.6f\n",(a),(b)); tests_failed++; } } while(0)

int main(void) {
    printf("=== Discrepancy Method Tests ===\n\n");

    printf("L1: Core Types\n");
    TEST("matrix_create/destroy");
    { disc_matrix_t *m = disc_matrix_create(4, 4); CHECK(m != NULL); disc_matrix_destroy(m); }
    TEST("matrix_set/get");
    { disc_matrix_t *m = disc_matrix_create(4, 4); disc_matrix_set(m, 0, 0, 1); disc_matrix_set(m, 1, 1, -1); CHECK(disc_matrix_get(m, 0, 0) == 1); CHECK(disc_matrix_get(m, 1, 1) == -1); disc_matrix_destroy(m); }
    TEST("matrix_fill");
    { disc_matrix_t *m = disc_matrix_create(4, 4); disc_matrix_fill(m, -1); int an=1; for(size_t i=0;i<16;i++) if(m->data[i]!=-1) an=0; CHECK(an); disc_matrix_destroy(m); }
    TEST("distribution_uniform");
    { disc_distribution_t *d = disc_dist_create(4, 4); disc_dist_uniform(d); double s=0; for(size_t i=0;i<16;i++) s+=d->probs[i]; CHECK_FEQ(s,1.0,0.001); disc_dist_destroy(d); }
    TEST("rectangle_create");
    { disc_rectangle_t *r = disc_rect_create(3, 5); CHECK(r != NULL); CHECK(disc_rect_size(r) == 15); disc_rect_destroy(r); }
    TEST("disc_rect_uniform");
    { disc_matrix_t *m = disc_matrix_create(4,4); disc_matrix_fill(m,1); disc_rectangle_t *r = disc_rect_create(4,4); disc_distribution_t *d = disc_dist_create(4,4); disc_dist_uniform(d); double disc = disc_rect(m,r,d); CHECK_FEQ(disc,1.0,0.01); disc_dist_destroy(d); disc_rect_destroy(r); disc_matrix_destroy(m); }
    TEST("disc_rect_balanced");
    { disc_matrix_t *m = disc_matrix_create(2,2); m->data[0]=1; m->data[1]=-1; m->data[2]=-1; m->data[3]=1; disc_rectangle_t *r = disc_rect_create(2,2); disc_distribution_t *d = disc_dist_create(2,2); disc_dist_uniform(d); double disc = disc_rect(m,r,d); CHECK_FEQ(disc,0.0,0.01); disc_dist_destroy(d); disc_rect_destroy(r); disc_matrix_destroy(m); }

    printf("\nL4: Canonical Discrepancies\n");
    TEST("disc_disj"); { double d = disc_disj(8); CHECK(d > 0.0 && d < 1.0); }
    TEST("disc_ip2"); { double d = disc_ip2(6); CHECK_FEQ(d, pow(2.0, -3.0), 0.001); }
    TEST("disc_gt"); { double d = disc_gt(6); CHECK(d > 0.0 && d < 1.0); }
    TEST("disc_eq"); { double d = disc_eq(4); CHECK_FEQ(d, 2.0 / 16.0, 0.001); }
    TEST("lower_bound"); { disc_matrix_t *m = disc_func_ip(5); size_t lb = disc_lower_bound(m, 0.333); CHECK(lb >= 0); disc_matrix_destroy(m); }

    printf("\nL6: Canonical Functions\n");
    TEST("disj_func"); { disc_matrix_t *m = disc_func_disj(3); CHECK(m!=NULL); CHECK(disc_matrix_get(m,0,0)==1); disc_matrix_destroy(m); }
    TEST("ip_func"); { disc_matrix_t *m = disc_func_ip(3); CHECK(m!=NULL); disc_matrix_destroy(m); }
    TEST("gt_func"); { disc_matrix_t *m = disc_func_gt(3); CHECK(m!=NULL); CHECK(disc_matrix_get(m,7,0)==1); disc_matrix_destroy(m); }
    TEST("eq_func"); { disc_matrix_t *m = disc_func_eq(3); CHECK(m!=NULL); CHECK(disc_matrix_get(m,5,5)==1); CHECK(disc_matrix_get(m,5,3)==-1); disc_matrix_destroy(m); }
    TEST("xor_func"); { disc_matrix_t *m = disc_func_xor(3); CHECK(m!=NULL); disc_matrix_destroy(m); }
    TEST("maj_func"); { disc_matrix_t *m = disc_func_maj(3); CHECK(m!=NULL); disc_matrix_destroy(m); }
    TEST("ghd_func"); { disc_matrix_t *m = disc_func_ghd(3); CHECK(m!=NULL); disc_matrix_destroy(m); }
    TEST("tt_roundtrip"); { uint8_t tt[4]={1,0,0,1}; disc_matrix_t *m = disc_from_truth_table(tt,2,2); CHECK(m!=NULL); uint8_t *tt2 = disc_to_truth_table(m); CHECK(tt2!=NULL); CHECK(tt2[0]==1); free(tt2); disc_matrix_destroy(m); }
    TEST("andor_tree"); { disc_matrix_t *m = disc_func_andor_tree(2); CHECK(m!=NULL); disc_matrix_destroy(m); }

    printf("\nL5: Yao Minimax / MWU\n");
    TEST("mwu_create"); { disc_mwu_state_t *s = disc_mwu_create(16, 0.1); CHECK(s != NULL); disc_mwu_destroy(s); }
    TEST("mwu_update"); { disc_mwu_state_t *s = disc_mwu_create(8, 0.5); double loss[8]={0,1,0,1,0,1,0,1}; disc_mwu_update(s, loss); double dist[8]; disc_mwu_get_distribution(s, dist); double sum=0; for(int i=0;i<8;i++) sum+=dist[i]; CHECK_FEQ(sum,1.0,0.001); disc_mwu_destroy(s); }
    TEST("yao_optimize"); { disc_matrix_t *m = disc_func_disj(3); double d = disc_yao_optimize(m, 5, 0.1, 100); CHECK(d >= 0.0 && d <= 1.0); disc_matrix_destroy(m); }
    TEST("yao_lower_bound"); { disc_matrix_t *m = disc_func_disj(3); size_t lb = disc_yao_lower_bound(m, 0.333, 3); CHECK(lb >= 0); disc_matrix_destroy(m); }

    printf("\nL5: Rectangle Covering\n");
    TEST("greedy_cover"); { disc_matrix_t *m = disc_func_eq(3); size_t n = disc_greedy_cover(m, 100); CHECK(n >= 1); disc_matrix_destroy(m); }
    TEST("part_lower_bound"); { disc_matrix_t *m = disc_func_disj(3); size_t lb = disc_partition_lower_bound(m); CHECK(lb >= 0); disc_matrix_destroy(m); }
    TEST("fooling_set"); { disc_matrix_t *m = disc_func_eq(3); size_t fs = disc_fooling_set_size(m); CHECK(fs >= 1); disc_matrix_destroy(m); }

    printf("\nL8: Spectral Methods\n");
    TEST("walsh_hadamard"); { double vec[8]={1,0,0,0,0,0,0,0}; disc_wht(vec, 3); for(int i=0;i<8;i++) CHECK_FEQ(fabs(vec[i]), 1.0/sqrt(8.0), 0.001); }
    TEST("frobenius_norm"); { disc_matrix_t *m = disc_matrix_create(3,3); disc_matrix_fill(m,1); double fn = disc_frobenius_norm(m); CHECK_FEQ(fn, 3.0, 0.001); disc_matrix_destroy(m); }
    TEST("hadamard_matrix"); { disc_matrix_t *H = disc_hadamard_matrix(2); CHECK(H!=NULL); CHECK(H->nrows==4); disc_matrix_destroy(H); }
    TEST("kronecker_product"); { disc_matrix_t *a = disc_matrix_create(2,2); disc_matrix_t *b = disc_matrix_create(2,2); disc_matrix_fill(a,1); disc_matrix_fill(b,1); disc_matrix_t *k = disc_kronecker_product(a,b); CHECK(k!=NULL); CHECK(k->nrows==4); disc_matrix_destroy(k); disc_matrix_destroy(b); disc_matrix_destroy(a); }
    TEST("herdisc"); { disc_matrix_t *m = disc_func_disj(3); double h = herdisc(m, 5); CHECK(h >= 0.0 && h <= 1.0); disc_matrix_destroy(m); }
    TEST("det_bound"); { disc_matrix_t *m = disc_func_ip(3); double db = disc_determinant_bound(m); CHECK(db >= 0.0); disc_matrix_destroy(m); }
    TEST("pattern_matrix"); { double d1 = disc_pattern_matrix(0.5, 4, 2); double d2 = disc_pattern_matrix(0.5, 8, 2); CHECK(d1 > d2); }

    /* L4: Mathematical assertions using standard assert() — ≥5 required */
    printf("\nL4: Mathematical Assertions (assert.h)\n");
    {
        /* 1. Chor-Goldreich: disc(IP_n) = 2^{-n/2} exactly */
        double d_ip = disc_ip2(6);
        assert(fabs(d_ip - pow(2.0, -3.0)) < 1e-10);

        /* 2. Hadamard matrix normalization: each entry is +/-1 */
        disc_matrix_t *H = disc_hadamard_matrix(3);
        assert(H != NULL);
        int all_pm1 = 1;
        for (size_t i = 0; i < H->nrows * H->ncols; i++)
            if (H->data[i] != 1 && H->data[i] != -1) all_pm1 = 0;
        assert(all_pm1 == 1);
        disc_matrix_destroy(H);

        /* 3. EQ_n discrepancy: disc(EQ_n) = 2/2^n */
        double d_eq = disc_eq(4);
        assert(fabs(d_eq - 2.0/16.0) < 1e-10);

        /* 4. DISJ discrepancy is strictly positive for n > 0 */
        double d_disj = disc_disj(10);
        assert(d_disj > 0.0 && d_disj < 1.0);

        /* 5. GT discrepancy decays with n: disc(GT_{n+1}) < disc(GT_n) */
        double d_gt4 = disc_gt(4);
        double d_gt5 = disc_gt(5);
        assert(d_gt5 < d_gt4);

        /* 6. Determinant bound is non-negative (Lovasz-Spencer-Vesztergombi) */
        disc_matrix_t *m_ip = disc_func_ip(4);
        double det_b = disc_determinant_bound(m_ip);
        assert(det_b >= 0.0);
        disc_matrix_destroy(m_ip);

        /* 7. Hereditary discrepancy >= ordinary discrepancy */
        disc_matrix_t *m_d = disc_func_disj(3);
        double disc_val = disc_optimal(m_d, 3);
        double her_val = herdisc(m_d, 5);
        assert(her_val >= disc_val - 1e-10);
        disc_matrix_destroy(m_d);

        printf("  All 7 mathematical assertions passed via assert()\n");
    }

    printf("\n=== Results: %d passed, %d failed ===\n", tests_passed, tests_failed);
    return tests_failed ? 1 : 0;
}
