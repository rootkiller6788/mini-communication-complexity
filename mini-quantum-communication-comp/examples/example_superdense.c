/**
 * @file example_superdense.c
 * @brief Superdense Coding Demonstration (Bennett-Wiesner 1992)
 *
 * Demonstrates: 1 qubit + 1 EPR pair = 2 classical bits.
 *
 * This is the foundational protocol showing that entanglement
 * can double the classical capacity of a quantum channel.
 *
 * Output: shows successful encoding/decoding of all 4 bit pairs.
 */

#include "qcc_core.h"
#include <stdio.h>
#include <stdlib.h>

int main(void) {
    printf("=== Superdense Coding (Bennett-Wiesner 1992) ===\n");
    printf("Protocol: 1 qubit + 1 EPR pair = 2 classical bits\n\n");

    int bit_pairs[4][2] = {{0,0}, {0,1}, {1,0}, {1,1}};
    int success = 0;

    for (int i = 0; i < 4; i++) {
        int b1 = bit_pairs[i][0];
        int b0 = bit_pairs[i][1];

        printf("Sending bits (b1=%d, b0=%d):\n", b1, b0);
        printf("  Alice's encoding: ");
        if (!b1 && !b0) printf("I (identity)\n");
        else if (!b1 && b0) printf("X (bit flip)\n");
        else if (b1 && !b0) printf("Z (phase flip)\n");
        else printf("ZX (bit+phase)\n");

        bool ok = qcc_superdense_simulate(b1, b0);
        if (ok) {
            printf("  Bob's decoding: SUCCESS (b1=%d, b0=%d)\n\n", b1, b0);
            success++;
        } else {
            printf("  Bob's decoding: FAILED\n\n");
        }
    }

    printf("Overall: %d/4 transmissions successful.\n", success);
    printf("Classical bits sent: 0 (only 1 qubit per 2 bits).\n");
    printf("Communication efficiency: 2 classical bits per qubit.\n");

    return (success == 4) ? 0 : 1;
}
