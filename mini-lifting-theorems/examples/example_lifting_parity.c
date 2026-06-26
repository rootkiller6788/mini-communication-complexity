/**
 * @file example_lifting_parity.c
 * @brief Example: Lifting Theorem for PARITY o NAND^n
 *
 * Demonstrates how a decision tree lower bound for PARITY lifts to a
 * communication complexity lower bound for the composed function.
 *
 *   f = PARITY_n (outer function)
 *   g = NAND (gadget)
 *   F = PARITY_n o NAND^n
 *
 * Theorem: D(F) = Theta(n)
 *   Lower bound: D^dt(PARITY_n) = n (must query all bits)
 *   NAND has chi = 2, so D(F) >= n * log2(2) = n
 *   Upper bound: trivial protocol costs n * 2 = 2n bits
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
    printf("=== Lifting Theorem Example: PARITY o NAND^n ===\n\n");

    for (size_t n = 2; n <= 4; n++) {
        printf("--- n = %zu ---\n", n);

        /* Create outer function PARITY_n */
        bool_func_t *f = bool_func_from_name(n, "PARITY");
        assert(f != NULL);
        printf("  Outer function: PARITY_%zu\n", n);

        /* Compute its decision tree complexity */
        size_t dt_complexity = qc_deterministic(f);
        printf("  D^dt(PARITY_%zu) = %zu\n", n, dt_complexity);

        /* Create NAND gadget */
        gadget_t *g = gadget_from_name("NAND", 0);
        assert(g != NULL);
        printf("  Gadget: NAND (chi = 2, D = 2)\n");

        /* Create composed function */
        composed_func_t *cf = composed_func_create(f, g);
        assert(cf != NULL);

        /* Compute lifting lower bounds */
        size_t lb_fooling = lifting_lower_bound_fooling(cf);
        size_t lb_logrank = lifting_lower_bound_log_rank(cf);
        size_t lb_disc = lifting_lower_bound_discrepancy(cf);
        size_t upper = lifting_upper_bound_dt(f, g);

        printf("  Lower bounds:\n");
        printf("    Fooling set:  D(F) >= %zu\n", lb_fooling);
        printf("    Log-rank:     D(F) >= %zu\n", lb_logrank);
        printf("    Discrepancy:  R(F) >= %zu\n", lb_disc);
        printf("  Upper bound:    D(F) <= %zu\n", upper);

        /* Verify lifting theorem */
        size_t lower, up;
        double ratio = lifting_theorem_verify(f, g, &lower, &up);
        printf("  Theorem ratio (upper/lower) = %.2f\n", ratio);

        /* Build decision tree and simulate CC protocol */
        decision_tree_t *dt = dt_greedy_build(f);
        assert(dt != NULL);
        size_t sim_cost = dt_to_cc_simulation(dt, g);
        printf("  DT->CC simulation cost = %zu bits\n", sim_cost);

        /* Show a few function evaluations */
        printf("  Sample evaluations of F = PARITY o NAND^%zu:\n", n);
        size_t alice[4], bob[4];
        for (size_t i = 0; i < n; i++) alice[i] = 0;
        for (size_t i = 0; i < n; i++) bob[i] = 0;
        printf("    F(0,...,0 ; 0,...,0) = %d\n",
               composed_func_eval(cf, alice, bob));

        for (size_t i = 0; i < n; i++) { alice[i] = 1; bob[i] = 1; }
        printf("    F(1,...,1 ; 1,...,1) = %d\n",
               composed_func_eval(cf, alice, bob));

        /* Cleanup */
        dt_destroy(dt);
        composed_func_destroy(cf);
        bool_func_destroy(f);
        gadget_destroy(g);
        printf("\n");
    }

    printf("=== Summary ===\n");
    printf("For all n >= 2: D(PARITY_n o NAND^n) = Theta(n^2)?\n");
    printf("Actually: D(PARITY_n o NAND^n) = Theta(n)\n");
    printf("because NAND has chi=2 (constant), so log chi = 1.\n");
    printf("The lower bound is n * 1 = n, upper bound is 2n.\n");

    return 0;
}