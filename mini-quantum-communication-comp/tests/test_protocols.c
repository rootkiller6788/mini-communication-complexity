/**
 * @file test_protocols.c
 * @brief Tests for Quantum Communication Protocols
 */
#include "qcc_protocols.h"
#include "qcc_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>

static int passed = 0, total = 0;
#define T(name) do { total++; printf("  Test %s... ", name); } while(0)
#define P() do { printf("PASSED\n"); passed++; } while(0)

static void test_swap_test(void) {
    T("SWAP test same state");
    qcc_state_t *a = qcc_state_create(2);
    qcc_state_t *b = qcc_state_create(2);
    double fid = qcc_swap_test(a, b, 100);
    assert(fid > 0.9);
    qcc_state_destroy(a); qcc_state_destroy(b);
    P();

    T("SWAP test orthogonal");
    a = qcc_state_create(1);
    b = qcc_state_create(1);
    a->amps_real[0] = 1.0; /* |0> */
    b->amps_real[0] = 0.0;
    b->amps_real[1] = 1.0; /* |1> */
    fid = qcc_swap_test(a, b, 500);
    assert(fid < 0.30);
    qcc_state_destroy(a); qcc_state_destroy(b);
    P();
}

static void test_eq_protocol(void) {
    T("EQ same strings");
    uint8_t x[4] = {0xAA, 0x55, 0xAA, 0x55};
    uint8_t y[4] = {0xAA, 0x55, 0xAA, 0x55};
    double err;
    int r = qcc_proto_eq_quantum(x, y, 32, 10, &err);
    assert(r == 1);
    P();

    T("EQ different strings");
    y[0] = 0x55;
    r = qcc_proto_eq_quantum(x, y, 32, 10, &err);
    assert(r == 0);
    P();
}

static void test_disj_protocol(void) {
    T("DISJ disjoint");
    uint8_t x[2] = {0x0F, 0x00};
    uint8_t y[2] = {0xF0, 0x00};
    qcc_protocol_resources_t res;
    int r = qcc_proto_disj_quantum(x, y, 16, 4, &res);
    assert(r == 0);
    P();

    T("DISJ intersecting");
    y[0] = 0xFF;
    r = qcc_proto_disj_quantum(x, y, 16, 4, &res);
    assert(r == 1);
    P();
}

static void test_ip_protocol(void) {
    T("IP basic");
    uint8_t x[1] = {0x03}; /* bits: 1,1 */
    uint8_t y[1] = {0x01}; /* bits: 1,0 */
    qcc_protocol_resources_t res;
    int r = qcc_proto_ip_quantum(x, y, 2, &res);
    assert(r == 1);
    assert(res.qubits_sent == 2);
    P();
}

static void test_ip_lower_bound(void) {
    T("IP lower bound n=10");
    size_t lb = qcc_ip_lower_bound(10);
    assert(lb == 4); /* (10-1)/2 = 4 */
    P();
}

int main(void) {
    printf("=== mini-quantum-communication-comp: Protocol Tests ===\n\n");
    test_swap_test();
    test_eq_protocol();
    test_disj_protocol();
    test_ip_protocol();
    test_ip_lower_bound();
    printf("\n=== Results: %d/%d tests passed ===\n", passed, total);
    return (passed == total) ? 0 : 1;
}
