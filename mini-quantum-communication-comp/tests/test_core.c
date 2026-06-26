/**
 * @file test_core.c
 * @brief Tests for Quantum Communication Core (qubits, states, gates, Bell, superdense, teleport)
 */
#include "qcc_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <math.h>

static int tests_passed = 0;
static int tests_total = 0;

#define TEST(name) do { tests_total++; printf("  Test %s... ", name); } while(0)
#define PASS() do { printf("PASSED\n"); tests_passed++; } while(0)

/* Test qubit initialization */
static void test_qubit_init(void) {
    TEST("qubit_zero");
    qcc_qubit_t q = qcc_qubit_zero();
    assert(fabs(qcc_qubit_prob_zero(&q) - 1.0) < 1e-10);
    assert(fabs(qcc_qubit_prob_one(&q) - 0.0) < 1e-10);
    PASS();

    TEST("qubit_one");
    q = qcc_qubit_one();
    assert(fabs(qcc_qubit_prob_zero(&q) - 0.0) < 1e-10);
    assert(fabs(qcc_qubit_prob_one(&q) - 1.0) < 1e-10);
    PASS();

    TEST("qubit_plus");
    q = qcc_qubit_plus();
    assert(fabs(qcc_qubit_prob_zero(&q) - 0.5) < 1e-10);
    assert(fabs(qcc_qubit_prob_one(&q) - 0.5) < 1e-10);
    PASS();

    TEST("qubit_minus");
    q = qcc_qubit_minus();
    assert(fabs(qcc_qubit_prob_zero(&q) - 0.5) < 1e-10);
    assert(fabs(qcc_qubit_prob_one(&q) - 0.5) < 1e-10);
    PASS();
}

/* Test Bloch sphere construction */
static void test_bloch(void) {
    TEST("bloch |0>");
    qcc_qubit_t q = qcc_qubit_from_bloch(0.0, 0.0);
    assert(fabs(qcc_qubit_prob_zero(&q) - 1.0) < 1e-10);
    PASS();

    TEST("bloch |1>");
    q = qcc_qubit_from_bloch(M_PI, 0.0);
    assert(fabs(qcc_qubit_prob_one(&q) - 1.0) < 1e-10);
    PASS();

    TEST("bloch |+>");
    q = qcc_qubit_from_bloch(M_PI/2.0, 0.0);
    assert(fabs(qcc_qubit_prob_zero(&q) - 0.5) < 1e-10);
    PASS();
}

/* Test qubit fidelity and distance */
static void test_fidelity(void) {
    TEST("fidelity same");
    qcc_qubit_t a = qcc_qubit_zero();
    qcc_qubit_t b = qcc_qubit_zero();
    assert(fabs(qcc_qubit_fidelity(&a, &b) - 1.0) < 1e-10);
    PASS();

    TEST("fidelity orthogonal");
    a = qcc_qubit_zero();
    b = qcc_qubit_one();
    assert(fabs(qcc_qubit_fidelity(&a, &b) - 0.0) < 1e-10);
    PASS();

    TEST("trace distance same");
    a = qcc_qubit_zero();
    b = qcc_qubit_zero();
    assert(fabs(qcc_qubit_trace_distance(&a, &b) - 0.0) < 1e-10);
    PASS();

    TEST("trace distance orthogonal");
    a = qcc_qubit_zero();
    b = qcc_qubit_one();
    assert(fabs(qcc_qubit_trace_distance(&a, &b) - 1.0) < 1e-10);
    PASS();
}

/* Test quantum state creation */
static void test_state(void) {
    TEST("state create 3qubit");
    qcc_state_t *s = qcc_state_create(3);
    assert(s != NULL);
    assert(s->num_qubits == 3);
    assert(s->dim == 8);
    /* |000> has amplitude 1 at index 0 */
    assert(fabs(s->amps_real[0] - 1.0) < 1e-10);
    for (size_t i = 1; i < 8; i++)
        assert(fabs(s->amps_real[i]) < 1e-10);
    qcc_state_destroy(s);
    PASS();

    TEST("state normalize");
    s = qcc_state_create(2);
    s->amps_real[0] = 2.0; s->amps_real[1] = 2.0;
    double norm = qcc_state_normalize(s);
    assert(fabs(norm - sqrt(8.0)) < 1e-10);
    assert(fabs(s->amps_real[0] - 1.0/sqrt(2.0)) < 1e-10);
    qcc_state_destroy(s);
    PASS();

    TEST("state tensor product");
    qcc_state_t *a = qcc_state_create(1);
    qcc_state_t *b = qcc_state_create(1);
    a->amps_real[1] = 1.0; /* |1> */
    b->amps_real[0] = 1.0; /* |0> */
    qcc_state_t *t = qcc_state_tensor(a, b);
    assert(t != NULL);
    assert(t->num_qubits == 2);
    /* |1>|0> = |10> = index 2 */
    assert(fabs(t->amps_real[2] - 1.0) < 1e-10);
    qcc_state_destroy(a); qcc_state_destroy(b); qcc_state_destroy(t);
    PASS();
}

/* Test Hadamard gate */
static void test_hadamard(void) {
    TEST("H|0> = |+>");
    qcc_state_t *s = qcc_state_create(1);
    qcc_gate_hadamard(s, 0);
    assert(fabs(s->amps_real[0] - 1.0/sqrt(2.0)) < 1e-10);
    assert(fabs(s->amps_real[1] - 1.0/sqrt(2.0)) < 1e-10);
    qcc_state_destroy(s);
    PASS();

    TEST("HH|0> = |0>");
    s = qcc_state_create(1);
    qcc_gate_hadamard(s, 0);
    qcc_gate_hadamard(s, 0);
    assert(fabs(s->amps_real[0] - 1.0) < 1e-10);
    qcc_state_destroy(s);
    PASS();
}

/* Test CNOT gate */
static void test_cnot(void) {
    TEST("CNOT|00> = |00>");
    qcc_state_t *s = qcc_state_create(2);
    qcc_gate_cnot(s, 0, 1);
    assert(fabs(s->amps_real[0] - 1.0) < 1e-10);
    qcc_state_destroy(s);
    PASS();

    TEST("CNOT|01> = |11>");
    s = qcc_state_create(2);
    s->amps_real[0] = 0.0;
    s->amps_real[1] = 1.0; /* |01>, qubit0=1(control), qubit1=0(target) */
    qcc_gate_cnot(s, 0, 1);
    assert(fabs(s->amps_real[3] - 1.0) < 1e-10); /* Should become |11> */
    qcc_state_destroy(s);
    PASS();
}

/* Test Bell states */
static void test_bell(void) {
    TEST("EPR pair creation");
    qcc_state_t *epr = qcc_epr_pair();
    assert(epr != NULL);
    assert(epr->num_qubits == 2);
    assert(fabs(epr->amps_real[0] - 1.0/sqrt(2.0)) < 1e-10);
    assert(fabs(epr->amps_real[3] - 1.0/sqrt(2.0)) < 1e-10);
    qcc_state_destroy(epr);
    PASS();

    /* Create EPR via H + CNOT */
    TEST("EPR via H+CNOT");
    qcc_state_t *s = qcc_state_create(2);
    qcc_gate_hadamard(s, 0);
    qcc_gate_cnot(s, 0, 1);
    assert(fabs(s->amps_real[0] - 1.0/sqrt(2.0)) < 1e-10);
    assert(fabs(s->amps_real[3] - 1.0/sqrt(2.0)) < 1e-10);
    qcc_state_destroy(s);
    PASS();
}

/* Test superdense coding */
static void test_superdense(void) {
    TEST("superdense 00");
    assert(qcc_superdense_simulate(0, 0) == true);
    PASS();
    TEST("superdense 01");
    assert(qcc_superdense_simulate(0, 1) == true);
    PASS();
    TEST("superdense 10");
    assert(qcc_superdense_simulate(1, 0) == true);
    PASS();
    TEST("superdense 11");
    assert(qcc_superdense_simulate(1, 1) == true);
    PASS();
}

/* Test Holevo bound */
static void test_holevo(void) {
    TEST("Holevo bound");
    assert(qcc_holevo_bound(1) == 1.0);
    assert(qcc_holevo_bound(10) == 10.0);
    PASS();
}

/* Test Nayak bound */
static void test_nayak(void) {
    TEST("Nayak lower bound");
    assert(qcc_nayak_lower_bound(10) == 4); /* (10-1)/2 = 4 */
    assert(qcc_nayak_lower_bound(1) == 0);
    assert(qcc_nayak_lower_bound(0) == 0);
    PASS();
}

int main(void) {
    printf("=== mini-quantum-communication-comp: Core Tests ===\n\n");

    test_qubit_init();
    test_bloch();
    test_fidelity();
    test_state();
    test_hadamard();
    test_cnot();
    test_bell();
    test_superdense();
    test_holevo();
    test_nayak();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_total);
    return (tests_passed == tests_total) ? 0 : 1;
}
