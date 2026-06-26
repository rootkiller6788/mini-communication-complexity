/**
 * @file example_lifting_pointer.c
 * @brief Example: Lifting Theorem for Pointer Chasing via INDEX gadget
 *
 * Pointer chasing P_k is the problem where Alice and Bob have
 * functions f,g: [m] -> [m], and they need to compute the k-th
 * iterate of alternating f and g starting from 1.
 *
 * Via lifting, P_k is equivalent to the address function composed
 * with INDEX: D(P_k) = Theta(k * log m).
 *
 * This example demonstrates the Raz-McKenzie simulation theorem
 * applied to the pointer chasing problem.
 */

#include "lifting_core.h"
#include "gadgets.h"
#include "decision_tree.h"
#include "query_complexity.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <math.h>

int main(void) {
    printf("=== Lifting Example: Pointer Chasing ===\n\n");

    /* Pointer chasing with k iterations on domain size m.
     * The outer function is ADDRESS_k+1: D^dt = k + 1.
     * The gadget is INDEX_m: D(INDEX_m) = ceil(log m) + 1.
     * Composition: D(P_k) >= (k+1) * log m. */

    const size_t k_values[] = {2, 3, 4};
    const size_t m_values[] = {4, 8};

    for (size_t ki = 0; ki < 3; ki++) {
        size_t k = k_values[ki];
        for (size_t mi = 0; mi < 2; mi++) {
            size_t m = m_values[mi];

            printf("--- k=%zu, m=%zu ---\n", k, m);

            /* Compute the theoretical lower bound */
            size_t log_m = (size_t)ceil(log2((double)m));
            size_t theo_lower = (k + 1) * log_m;
            printf("  Theoretical lower bound: D(P_%zu) >= %zu\n", k, theo_lower);

            /* Create INDEX_m gadget */
            gadget_t *g = gadget_from_name("INDEX", m);
            assert(g != NULL);
            printf("  INDEX_%zu: D = %zu\n", m, gadget_deterministic_cc(g));

            /* Use PARITY as a proxy for ADDRESS (simpler to analyze) */
            bool_func_t *f = bool_func_from_name(k + 1, "PARITY");
            assert(f != NULL);
            printf("  Outer function: PARITY_%zu (D^dt = %zu)\n",
                   k + 1, qc_deterministic(f));

            /* Compute communication lower bound */
            size_t dt_lb = qc_deterministic(f);
            printf("  D^dt(f) = %zu\n", dt_lb);

            /* The Raz-McKenzie bound */
            size_t rm_lower, rm_upper;
            raz_mckenzie_bound(f, m, &rm_lower, &rm_upper);
            printf("  Raz-McKenzie: D >= %zu, D <= %zu\n", rm_lower, rm_upper);

            /* Pointer chasing specific bound */
            size_t pc_lb = lifting_pointer_chasing_lower_bound(k, m);
            printf("  Pointer chasing formula: D >= %zu\n", pc_lb);

            /* Compare with theoretical */
            printf("  Comparison: formula=%zu, theoretical=%zu\n",
                   pc_lb, theo_lower);

            bool_func_destroy(f);
            gadget_destroy(g);
            printf("\n");
        }
    }

    printf("=== Summary ===\n");
    printf("Pointer chasing demonstrates the power of lifting:\n");
    printf("  D^dt(ADDRESS) * log m = (k+1) * log m\n");
    printf("  This lower bound is tight up to constant factors.\n");
    printf("  Raz-McKenzie (1999) used this to separate monotone NC.\n");

    return 0;
}