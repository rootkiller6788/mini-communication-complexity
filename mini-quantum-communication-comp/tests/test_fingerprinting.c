/**
 * @file test_fingerprinting.c
 * @brief Tests for Quantum Fingerprinting
 */
#include "qcc_fingerprinting.h"
#include "qcc_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>

static int passed = 0, total = 0;
#define T(n) do { total++; printf("  Test %s... ", n); } while(0)
#define P() do { printf("PASSED\n"); passed++; } while(0)

static void test_fingerprint_create(void) {
    T("fingerprint create small");
    uint8_t x[4] = {0xAA, 0x55, 0xAA, 0x55};
    size_t m;
    qcc_state_t *fp = qcc_fingerprint_create(x, 32, &m, 0.1);
    assert(fp != NULL);
    assert(m > 0);
    qcc_state_destroy(fp);
    P();
}

static void test_fingerprint_compare(void) {
    T("fingerprint compare same");
    uint8_t x[4] = {0xAA, 0xAA, 0xAA, 0xAA};
    uint8_t y[4] = {0xAA, 0xAA, 0xAA, 0xAA};
    size_t m;
    qcc_state_t *fp_x = qcc_fingerprint_create(x, 32, &m, 0.1);
    qcc_state_t *fp_y = qcc_fingerprint_create(y, 32, &m, 0.1);
    assert(fp_x && fp_y);
    int r = qcc_fingerprint_compare(fp_x, fp_y, 50, NULL, NULL);
    assert(r == 1);
    qcc_state_destroy(fp_x); qcc_state_destroy(fp_y);
    P();

    T("fingerprint compare different");
    uint8_t z[4] = {0xFF, 0xFF, 0xFF, 0xFF};
    fp_x = qcc_fingerprint_create(x, 32, &m, 0.1);
    fp_y = qcc_fingerprint_create(z, 32, &m, 0.1);
    assert(fp_x && fp_y);
    double fid;
    r = qcc_fingerprint_compare(fp_x, fp_y, 100, &fid, NULL);
    /* Allow some tolerance: different strings should have low fidelity */
    assert(fid < 0.9);
    qcc_state_destroy(fp_x); qcc_state_destroy(fp_y);
    P();
}

static void test_set_equality(void) {
    T("set equality same");
    uint64_t a[3] = {10, 20, 30};
    uint64_t b[3] = {10, 20, 30};
    double fid;
    int r = qcc_fp_set_equality(a, 3, b, 3, 100, &fid);
    assert(r == 1);
    P();

    T("set equality different sizes");
    uint64_t c[2] = {10, 20};
    r = qcc_fp_set_equality(a, 3, c, 2, 100, NULL);
    assert(r == 0);
    P();
}

static void test_record_match(void) {
    T("record match same");
    uint8_t r1[16] = "hello world!";
    uint8_t r2[16] = "hello world!";
    int m = qcc_fp_record_match(r1, r2, 12, 5);
    assert(m == 1);
    P();
}

static void test_auth_tag(void) {
    T("auth tag create+verify");
    uint8_t msg[8] = "quantum";
    size_t tag_len;
    qcc_state_t *tag = qcc_auth_tag_create(msg, 7, &tag_len);
    assert(tag != NULL);
    assert(tag_len > 0);
    int v = qcc_auth_tag_verify(msg, 7, tag, 20);
    assert(v == 1);
    qcc_state_destroy(tag);
    P();
}

int main(void) {
    printf("=== mini-quantum-communication-comp: Fingerprinting Tests ===\n\n");
    test_fingerprint_create();
    test_fingerprint_compare();
    test_set_equality();
    test_record_match();
    test_auth_tag();
    printf("\n=== Results: %d/%d tests passed ===\n", passed, total);
    return (passed == total) ? 0 : 1;
}
