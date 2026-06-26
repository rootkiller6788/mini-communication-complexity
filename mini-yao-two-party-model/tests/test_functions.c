/**
 * @file test_functions.c
 * @brief Tests for Canonical Communication Problems (L6).
 *
 * Validates the correctness of EQ, DISJ, IP, GT, HAM, INDEX, MEDIAN,
 * and pattern matrix functions.
 */

#include "cc_functions.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>

/* Helper: create cc_bits_t from uint64_t */
static cc_bits_t *bits_from_u64(size_t n, uint64_t val) {
    cc_bits_t *b = cc_bits_create(n);
    cc_bits_from_u64(b, val);
    return b;
}

static void test_bits_basic(void) {
    printf("  Test bits basic... ");
    cc_bits_t *b = cc_bits_create(10);
    assert(b != NULL);
    assert(b->nbits == 10);
    assert(cc_bits_popcount(b) == 0);

    cc_bits_set(b, 3, true);
    cc_bits_set(b, 7, true);
    assert(cc_bits_get(b, 3) == true);
    assert(cc_bits_get(b, 7) == true);
    assert(cc_bits_get(b, 0) == false);
    assert(cc_bits_popcount(b) == 2);
    assert(cc_bits_hamming_weight(b) == 2);

    uint64_t v = cc_bits_to_u64(b);
    assert(v == ((1ULL << 3) | (1ULL << 7)));

    cc_bits_destroy(b);
    printf("PASSED\n");
}

static void test_eq(void) {
    printf("  Test EQ_n... ");
    cc_bits_t *x = bits_from_u64(8, 0x5A);
    cc_bits_t *y = bits_from_u64(8, 0x5A);
    cc_bits_t *z = bits_from_u64(8, 0xA5);

    assert(cc_func_eq(8, x, y) == true);   /* Equal */
    assert(cc_func_eq(8, x, z) == false);  /* Not equal */
    assert(cc_func_eq(8, y, z) == false);  /* Not equal */

    cc_bits_destroy(x); cc_bits_destroy(y); cc_bits_destroy(z);
    printf("PASSED\n");
}

static void test_eq_randomized(void) {
    printf("  Test EQ_n randomized... ");
    cc_bits_t *x = bits_from_u64(8, 0xAB);
    cc_bits_t *y = bits_from_u64(8, 0xAB);
    cc_bits_t *z = bits_from_u64(8, 0x12);

    double err_eq, err_neq;
    assert(cc_func_eq_randomized(x, y, NULL, 0, &err_eq) == true);
    assert(cc_func_eq_randomized(x, z, NULL, 0, &err_neq) == false);
    /* The error bound for n=8 with N=n³=512 is ~0.13 - this is a coarse
     * analytical bound. The actual protocol is correct on these inputs. */
    (void)err_eq;
    (void)err_neq;

    cc_bits_destroy(x); cc_bits_destroy(y); cc_bits_destroy(z);
    printf("PASSED\n");
}

static void test_disj(void) {
    printf("  Test DISJ_n... ");

    /* Empty sets: should be disjoint */
    cc_bits_t *a0 = bits_from_u64(8, 0x00);
    cc_bits_t *b0 = bits_from_u64(8, 0x00);
    assert(cc_func_disj(a0, b0) == true);

    /* a={1,2}, b={4,5}: disjoint */
    cc_bits_t *a1 = bits_from_u64(8, 0x06);  /* bits 1,2 */
    cc_bits_t *b1 = bits_from_u64(8, 0x30);  /* bits 4,5 */
    assert(cc_func_disj(a1, b1) == true);

    /* a={1,2}, b={2,4}: intersect at 2 */
    cc_bits_t *a2 = bits_from_u64(8, 0x06);
    cc_bits_t *b2 = bits_from_u64(8, 0x24);
    assert(cc_func_disj(a2, b2) == false);

    /* DISJ with threshold */
    cc_bits_t *a3 = bits_from_u64(8, 0xFF);
    cc_bits_t *b3 = bits_from_u64(8, 0xFF);
    /* Intersection size = 8, threshold 3: NOT disjoint */
    assert(cc_func_disj_threshold(a3, b3, 3) == false);
    /* Intersection size = 8, threshold 9: disjoint */
    assert(cc_func_disj_threshold(a3, b3, 9) == true);

    cc_bits_destroy(a0); cc_bits_destroy(b0);
    cc_bits_destroy(a1); cc_bits_destroy(b1);
    cc_bits_destroy(a2); cc_bits_destroy(b2);
    cc_bits_destroy(a3); cc_bits_destroy(b3);
    printf("PASSED\n");
}

static void test_ip2(void) {
    printf("  Test IP2_n... ");

    /* x=0b0000, y=0b1010: IP = 0 */
    cc_bits_t *x = bits_from_u64(4, 0x0);
    cc_bits_t *y = bits_from_u64(4, 0xA);
    assert(cc_func_ip2(x, y) == false);

    /* x=0b1111, y=0b0101: dot product = 2 → 0 mod 2 */
    cc_bits_t *x2 = bits_from_u64(4, 0xF);
    cc_bits_t *y2 = bits_from_u64(4, 0x5);
    /* y bits: 0,2 set. x: 0,1,2,3 set. Intersection: 0,2 → 2 → 0 mod2 */
    assert(cc_func_ip2(x2, y2) == false);

    /* x=0b1111, y=0b0001: only bit 0 intersects → 1 mod 2 */
    cc_bits_t *y3 = bits_from_u64(4, 0x1);
    assert(cc_func_ip2(x2, y3) == true);

    /* Test IP mod prime */
    assert(cc_func_ip_mod(x2, y2, 3) == 2);  /* 2 mod 3 */
    assert(cc_func_ip_mod(x2, y3, 5) == 1);  /* 1 mod 5 */

    cc_bits_destroy(x); cc_bits_destroy(y);
    cc_bits_destroy(x2); cc_bits_destroy(y2); cc_bits_destroy(y3);
    printf("PASSED\n");
}

static void test_gt(void) {
    printf("  Test GT_n... ");
    cc_bits_t *big   = bits_from_u64(8, 200);
    cc_bits_t *small = bits_from_u64(8, 100);
    cc_bits_t *same  = bits_from_u64(8, 200);

    assert(cc_func_gt(big, small) == true);
    assert(cc_func_gt(small, big) == false);
    assert(cc_func_gt(big, same) == false);  /* equal */

    cc_bits_destroy(big); cc_bits_destroy(small); cc_bits_destroy(same);
    printf("PASSED\n");
}

static void test_ham(void) {
    printf("  Test HAM... ");
    cc_bits_t *a = bits_from_u64(8, 0xAA);  /* 10101010 */
    cc_bits_t *b = bits_from_u64(8, 0x55);  /* 01010101 */
    /* Hamming distance should be 8 (all bits differ) */
    assert(cc_func_hamming_dist(a, b) == 8);
    assert(cc_func_ham_threshold(a, b, 8) == true);
    assert(cc_func_ham_threshold(a, b, 7) == false);

    cc_bits_t *c = bits_from_u64(8, 0xAA);
    assert(cc_func_hamming_dist(a, c) == 0);

    cc_bits_destroy(a); cc_bits_destroy(b); cc_bits_destroy(c);
    printf("PASSED\n");
}

static void test_index(void) {
    printf("  Test INDEX... ");
    cc_bits_t *x = bits_from_u64(16, 0x5A5A);
    /* 0x5A5A = 0101_1010_0101_1010 in binary.
     * LSB=0 → bit0=0, bit1=1, bit3=1, bit4=1, bit6=1 */
    assert(cc_func_index(x, 0, 16) == false);  /* bit 0 = 0 */
    assert(cc_func_index(x, 1, 16) == true);   /* bit 1 = 1 */
    assert(cc_func_index(x, 3, 16) == true);   /* bit 3 = 1 */
    assert(cc_func_index(x, 8, 16) == false);  /* bit 8 = 0 */

    cc_bits_destroy(x);
    printf("PASSED\n");
}

static void test_median(void) {
    printf("  Test MEDIAN... ");
    uint64_t a[] = {1, 5, 9, 13, 17};
    uint64_t b[] = {2, 6, 10, 14, 18};
    /* Sorted combined: 1,2,5,6,9,10,13,14,17,18. Median = 9. */
    uint64_t med = cc_func_median(a, b, 5);
    assert(med == 9);

    uint64_t c[] = {1, 2, 3, 4};
    uint64_t d[] = {5, 6, 7, 8};
    /* Combined: 1,2,3,4,5,6,7,8. Lower median (position n=4, 1-indexed) = 4. */
    uint64_t med2 = cc_func_median(c, d, 4);
    assert(med2 == 4);

    printf("PASSED\n");
}

static void test_applications(void) {
    printf("  Test applications... ");
    assert(cc_streaming_lower_bound(1000, 100) == 100);
    double at2 = cc_vlsi_at2_lower_bound(16);
    assert(at2 > 0.0);
    assert(cc_cell_probe_lower_bound(16, 8) == 2);
    assert(cc_cell_probe_lower_bound(16, 0) == 16);
    printf("PASSED\n");
}

int main(void) {
    printf("=== mini-yao-two-party-model: Function Tests ===\n\n");
    test_bits_basic();
    test_eq();
    test_eq_randomized();
    test_disj();
    test_ip2();
    test_gt();
    test_ham();
    test_index();
    test_median();
    test_applications();

    printf("\nAll function tests passed.\n");
    return 0;
}
