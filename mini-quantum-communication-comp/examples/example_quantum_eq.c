/**
 * @file example_quantum_eq.c
 * @brief Quantum Equality Testing via Fingerprinting (BCWW 2001)
 *
 * Demonstrates: Q(EQ_n) = O(log n) vs D(EQ_n) = n+1.
 * This is the canonical exponential quantum advantage.
 *
 * Two 256-bit strings compared using quantum fingerprints
 * require only O(log 256) = 8 qubits instead of 257 classical bits.
 */

#include "qcc_protocols.h"
#include "qcc_fingerprinting.h"
#include "qcc_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(void) {
    printf("=== Quantum Equality Testing (BCWW 2001) ===\n");
    printf("Classical: D(EQ_n) = n+1 bits\n");
    printf("Quantum:   Q(EQ_n) = O(log n) qubits\n\n");

    /* Two 256-bit strings (32 bytes) */
    size_t n = 256;
    uint8_t *alice = (uint8_t *)calloc(32, 1);
    uint8_t *bob   = (uint8_t *)calloc(32, 1);

    /* Random strings */
    srand(42);
    for (int i = 0; i < 32; i++) {
        alice[i] = (uint8_t)(rand() & 0xFF);
    }

    printf("Test 1: Identical strings\n");
    memcpy(bob, alice, 32);
    size_t m;
    qcc_state_t *fp_a = qcc_fingerprint_create(alice, n, &m, 0.1);
    qcc_state_t *fp_b = qcc_fingerprint_create(bob, n, &m, 0.1);
    if (fp_a && fp_b) {
        double fid = qcc_state_fidelity(fp_a, fp_b);
        int result = qcc_fingerprint_compare(fp_a, fp_b, 30, NULL, NULL);
        printf("  Fidelity: %.4f, Decision: %s\n",
               fid, result ? "EQUAL" : "NOT EQUAL");
        printf("  Fingerprint qubits: %zu (vs %zu classical bits)\n",
               m, n + 1);
        printf("  Communication savings: %.0fx\n", (double)(n+1)/(double)m);
        qcc_state_destroy(fp_a);
        qcc_state_destroy(fp_b);
    }

    printf("\nTest 2: Different strings (one bit flipped)\n");
    bob[0] ^= 0x01; /* Flip one bit */
    fp_a = qcc_fingerprint_create(alice, n, &m, 0.1);
    fp_b = qcc_fingerprint_create(bob, n, &m, 0.1);
    if (fp_a && fp_b) {
        double fid = qcc_state_fidelity(fp_a, fp_b);
        int result = qcc_fingerprint_compare(fp_a, fp_b, 30, NULL, NULL);
        printf("  Fidelity: %.4f, Decision: %s\n",
               fid, result ? "EQUAL" : "NOT EQUAL");
        qcc_state_destroy(fp_a);
        qcc_state_destroy(fp_b);
    }

    printf("\nTest 3: Error probability analysis\n");
    double target_errors[] = {0.1, 0.01, 0.001};
    for (int i = 0; i < 3; i++) {
        qcc_fp_cost_analysis_t ca = qcc_fp_analyze_cost(n, target_errors[i]);
        printf("  Target error %.3f: %zu qubits, %zu SWAP reps\n",
               target_errors[i],
               ca.qubits_per_fingerprint,
               ca.swap_test_repetitions);
    }

    free(alice);
    free(bob);
    printf("\nDone.\n");
    return 0;
}
