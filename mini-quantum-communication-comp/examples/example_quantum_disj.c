/**
 * @file example_quantum_disj.c
 * @brief Quantum Disjointness — Quadratic Quantum Advantage
 *
 * Demonstrates: Q(DISJ_n) = Theta(sqrt(n)) vs R(DISJ_n) = Theta(n).
 *
 * This is the foundational quadratic quantum advantage result
 * (Razborov 2002, Aaronson-Ambainis 2003), showing Grover-based
 * search in the communication model.
 */

#include "qcc_protocols.h"
#include "qcc_lower_bounds.h"
#include "qcc_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Quantum Disjointness (Razborov 2002) ===\n");
    printf("Classical randomized: R(DISJ_n) = Theta(n)\n");
    printf("Quantum:              Q(DISJ_n) = Theta(sqrt(n))\n");
    printf("Advantage:            Quadratic\n\n");

    /* Compare classical vs quantum costs for various n */
    size_t sizes[] = {16, 64, 256, 1024, 4096, 16384};
    int num_sizes = 6;

    printf("  n          Classical(bits)  Quantum(qubits)  Ratio\n");
    printf("  --------   ---------------  ---------------  -----\n");

    for (int i = 0; i < num_sizes; i++) {
        size_t n = sizes[i];
        size_t classical = qcc_known_complexity(1, n, 0);
        size_t quantum   = qcc_known_complexity(1, n, 2);
        double ratio = (double)classical / (double)(quantum > 0 ? quantum : 1);
        printf("  %-10zu  %-15zu  %-15zu  %.1fx\n",
               n, classical, quantum, ratio);
    }

    /* Demonstrate Grover cost estimation */
    printf("\nGrover search cost analysis:\n");
    for (int i = 0; i < 4; i++) {
        size_t n = (size_t)1 << (i * 2 + 4); /* 16, 64, 256, 1024 */
        double qubits;
        size_t rounds = qcc_disj_grover_cost(n, true, &qubits);
        printf("  n=%5zu: %3zu Grover rounds, %.0f qubits total\n",
               n, rounds, qubits);
    }

    /* Simulate a DISJ protocol run */
    printf("\nSimulated DISJ protocol run (n=64):\n");
    size_t n = 64;
    uint8_t *alice = (uint8_t *)calloc(8, 1);
    uint8_t *bob   = (uint8_t *)calloc(8, 1);

    /* Alice and Bob each have random subsets */
    srand(123);
    for (int i = 0; i < 8; i++) {
        alice[i] = (uint8_t)(rand() & 0xFF);
        bob[i]   = (uint8_t)(rand() & 0xFF);
    }

    qcc_protocol_resources_t res;
    int result = qcc_proto_disj_quantum(alice, bob, n, 4, &res);
    printf("  Result: %s\n", result ? "INTERSECTING" : "DISJOINT");
    printf("  Qubits sent: %zu\n", res.qubits_sent);
    printf("  Error prob:  %.4f\n", res.error_prob);

    /* Lower bound verification */
    size_t nayak = qcc_nayak_lower_bound(6); /* log_rank ~ log(64) = 6 */
    printf("\n  Nayak lower bound: Q(DISJ_64) >= %zu qubits\n", nayak);
    printf("  Estimated cost: %zu qubits\n", qcc_known_complexity(1, n, 2));

    free(alice);
    free(bob);
    printf("\nDone.\n");
    return 0;
}
