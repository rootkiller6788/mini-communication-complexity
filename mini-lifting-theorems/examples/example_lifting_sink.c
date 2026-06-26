/**
 * @file example_lifting_sink.c
 * @brief Example: Lifting Theorem for AND-OR Trees (Sink Function)
 *
 * The SINK function (from Raz-McKenzie 1999) determines whether a
 * directed graph on m vertices has a sink. This is motivated by the
 * monotone vs non-monotone separation in circuit complexity.
 *
 * This example demonstrates the Goos-Pitassi-Watson (2015) lifting
 * framework and computes communication lower bounds for composed
 * versions of AND-OR trees.
 */

#include "lifting_core.h"
#include "gadgets.h"
#include "decision_tree.h"
#include "query_complexity.h"
#include "communication_matrix.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>
#include <math.h>

int main(void) {
    printf("=== Lifting Example: AND-OR Trees and the Sink Function ===\n\n");

    /* Phase 1: AND-OR tree lifting */
    printf("--- Phase 1: AND-OR Tree Lifting ---\n");

    for (size_t depth = 1; depth <= 4; depth++) {
        size_t fanin = 2;
        size_t n_leaves = 1;
        for (size_t i = 0; i < depth; i++) n_leaves *= fanin;

        printf("  Tree depth %zu: %zu leaves\n", depth, n_leaves);

        /* Create a Boolean function that mimics the tree structure.
         * For simplicity, use PARITY_n as a proxy with n = n_leaves. */
        if (n_leaves > 24) {
            printf("    (too large, skipping)\n");
            continue;
        }

        bool_func_t *f = bool_func_from_name(n_leaves, "PARITY");
        if (!f) { printf("    (function creation failed)\n"); continue; }

        size_t dt_lb = qc_deterministic(f);
        printf("    D^dt = %zu\n", dt_lb);

        /* Compose with NAND gadget */
        gadget_t *g = gadget_from_name("NAND", 0);
        composed_func_t *cf = composed_func_create(f, g);

        size_t cc_lb = lifting_lower_bound_log_rank(cf);
        size_t cc_ub = lifting_upper_bound_dt(f, g);
        printf("    CC bounds: %zu <= D(F) <= %zu\n", cc_lb, cc_ub);

        /* Lower bound from AND-OR tree formula */
        size_t tree_lb = lifting_and_or_tree_lower_bound(depth, fanin);
        printf("    AND-OR tree formula: D >= %zu\n", tree_lb);

        composed_func_destroy(cf);
        bool_func_destroy(f);
        gadget_destroy(g);
    }

    /* Phase 2: Gadget comparison */
    printf("\n--- Phase 2: Gadget Comparison for Lifting ---\n");

    const char *gadget_names[] = {"NAND", "NOR", "XOR", "INDEX", "IP", "EQ"};
    for (size_t i = 0; i < 6; i++) {
        size_t param = (strcmp(gadget_names[i], "INDEX") == 0) ? 4 : 3;
        gadget_t *g = gadget_from_name(gadget_names[i], param);
        if (!g) continue;

        printf("  Gadget %-6s: D=%2zu  R=%2zu  Q=%2zu  log_chi=%2zu  GF2_rank=%2zu\n",
               gadget_names[i],
               gadget_deterministic_cc(g),
               gadget_randomized_cc(g, 0.333),
               gadget_quantum_cc(g),
               gadget_log_chromatic_number(g),
               gadget_gf2_rank(g));

        /* Show matrix for small gadgets */
        if (g->alice_domain <= 4 && g->bob_domain <= 4) {
            printf("    Matrix:\n");
            for (size_t r = 0; r < g->alice_domain; r++) {
                printf("      ");
                for (size_t c = 0; c < g->bob_domain; c++) {
                    printf("%d ", gadget_eval(g, r, c));
                }
                printf("\n");
            }
        }
        gadget_destroy(g);
    }

    /* Phase 3: Lifting theorem tightness */
    printf("\n--- Phase 3: Lifting Theorem Tightness ---\n");

    for (size_t n = 2; n <= 4; n++) {
        bool_func_t *f = bool_func_from_name(n, "AND");
        if (!f) continue;

        const char *gadgets_to_try[] = {"NAND", "XOR", "NOR"};
        for (size_t gi = 0; gi < 3; gi++) {
            gadget_t *g = gadget_from_name(gadgets_to_try[gi], 0);
            if (!g) continue;

            size_t lower, upper;
            double ratio = lifting_theorem_verify(f, g, &lower, &upper);

            printf("  AND_%zu o %-4s: lower=%zu, upper=%zu, ratio=%.2f\n",
                   n, gadgets_to_try[gi], lower, upper, ratio);

            gadget_destroy(g);
        }
        bool_func_destroy(f);
    }

    printf("\n=== Summary ===\n");
    printf("1. Lifting converts query lower bounds to communication lower bounds.\n");
    printf("2. The gadget choice affects the tightness of the bound.\n");
    printf("3. GPW (2015) proved: D(f o g^n) = Theta(D^dt(f) * log chi(g)).\n");
    printf("4. Raz-McKenzie (1999) pioneered this for the INDEX gadget.\n");
    printf("5. Applications: circuit lower bounds, proof complexity, data structures.\n");

    return 0;
}