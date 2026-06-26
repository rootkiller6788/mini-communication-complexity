/*
 * example_disjointness.c — k-Party Set Disjointness Demonstration
 *
 * This example demonstrates the multiparty Set Disjointness problem
 * (DISJ_k) in the NIH communication model.
 *
 * Scenario: k research labs each hold a set of patents. They want
 * to determine if there is any patent held by ALL labs (potential
 * conflict) without revealing their individual patent portfolios.
 *
 * Communication complexity: O(k * n) deterministic, lower bound
 * Omega(n / k) in the randomized setting.
 *
 * Reference: Braverman et al. (STOC 2013)
 */

#include "mcc_nih.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(void) {
    printf("=== k-Party Set Disjointness in the NIH Model ===\n\n");

    int k = 4;
    size_t n = 64; /* universe size in bits */

    /* Create 4 sets (representing patents held by each lab) */
    MCCSet sets[4];
    for (int i = 0; i < k; i++) {
        sets[i].universe_size = n;
        sets[i].set_size = 0;
        sets[i].elements = (uint64_t *)calloc(1, sizeof(uint64_t));
    }

    /* Lab 0 holds patents {0, 1, 2, 3} */
    sets[0].elements[0] = 0x000000000000000FULL;

    /* Lab 1 holds patents {2, 3, 4, 5} */
    sets[1].elements[0] = 0x000000000000003CULL;

    /* Lab 2 holds patents {3, 4, 5, 6} */
    sets[2].elements[0] = 0x0000000000000078ULL;

    /* Lab 3 holds patents {3, 6, 7, 8} */
    sets[3].elements[0] = 0x00000000000001C8ULL;

    const MCCSet *set_ptrs[4] = { &sets[0], &sets[1], &sets[2], &sets[3] };

    printf("Scenario: %d research labs, each holding patents.\n", k);
    printf("Universe size: %zu patent IDs\n\n", n);

    /* Print which patents each lab holds */
    for (int i = 0; i < k; i++) {
        printf("Lab %d holds patents: { ", i);
        bool first = true;
        for (size_t j = 0; j < n; j++) {
            if ((sets[i].elements[j / 64] >> (j % 64)) & 1) {
                if (!first) printf(", ");
                printf("%zu", j);
                first = false;
            }
        }
        printf(" }\n");
    }

    printf("\n--- Direct Computation ---\n");
    int result = mcc_disj_k((const uint64_t **)&set_ptrs, k, n);
    printf("Are all sets disjoint (no common patent)? %s\n",
           result == 1 ? "YES" : "NO (conflict exists)");
    if (result == 0) {
        printf("There exists at least one patent held by ALL labs!\n");
    }

    printf("\n--- NIH Protocol Simulation ---\n");
    MCCTranscript transcript;
    int proto_result = mcc_disj_k_nih_protocol(set_ptrs, k, &transcript);
    printf("Protocol result: %s\n", proto_result == 1 ? "DISJOINT" : "INTERSECT");
    printf("Communication cost: %zu bits\n",
           mcc_transcript_cost(&transcript));
    printf("Trivial upper bound: %zu bits (each lab sends full set)\n",
           (size_t)(k - 1) * n);
    printf("Transcript messages: %zu\n", transcript.num_messages);

    printf("\n--- Communication Cost Analysis ---\n");
    size_t lower_bound = mcc_disj_k_fooling_lower_bound(k, n);
    printf("Fooling set lower bound: D(DISJ_%d) >= %zu bits\n",
           k, lower_bound);
    printf("Observed cost: %zu bits\n", mcc_transcript_cost(&transcript));
    printf("Optimality gap: %zu bits\n",
           mcc_transcript_cost(&transcript) - lower_bound);

    printf("\n--- Lower Bound Detail ---\n");
    printf("The fooling set method gives D(DISJ_k) >= ceil(log_2(n)).\n");
    printf("For n=%zu: D >= %zu bits.\n", n, lower_bound);
    printf("Tighter bound (Braverman 2013): R(DISJ_k) = Omega(n/k).\n");
    printf("Here: n/k = %zu/%d ≈ %.1f bits randomized lower bound.\n",
           n, k, (double)n / (double)k);

    mcc_transcript_clear(&transcript);
    for (int i = 0; i < k; i++) free(sets[i].elements);

    printf("\n=== Example Complete ===\n");
    return 0;
}
