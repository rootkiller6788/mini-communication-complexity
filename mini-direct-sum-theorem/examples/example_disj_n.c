/**
 * @file example_disj_n.c
 * @brief Example: Strong Direct Sum for Disjointness
 *
 * DISJ is the canonical function with strong direct sum property:
 *   D(DISJ^n) = Theta(n * D(DISJ))
 *
 * Unlike EQ, amortization does NOT help for DISJ: the communication
 * grows linearly with n (or worse, quadratically when n ~ bit_width).
 *
 * This example compares EQ (amortizable) with DISJ (not amortizable).
 */

#include "direct_sum.h"
#include "direct_sum_amortization.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Strong Direct Sum: DISJ vs EQ ===\n\n");

    printf("Comparison of n=1..100 copies for 16-bit inputs:\n\n");
    printf("%-6s %-20s %-20s %-20s %-20s\n",
           "n", "D(EQ^n)/n", "D(DISJ^n)/n", "D(IP^n)/n", "D(GT^n)/n");
    printf("%s\n",
           "------------------------------------------------------------"
           "--------------------");

    size_t bit_width = 16;
    for (size_t n = 1; n <= 100; n += 10) {
        double eq_pc = (double)ds_eq_n_deterministic(n, bit_width) / (double)n;
        double disj_pc = (double)ds_disj_n_deterministic(n, bit_width) / (double)n;
        double ip_pc = (double)ds_ip_n_deterministic(n, bit_width) / (double)n;
        double gt_pc = (double)ds_gt_n_deterministic(n, bit_width) / (double)n;

        printf("%-6zu %-20.2f %-20.2f %-20.2f %-20.2f\n",
               n, eq_pc, disj_pc, ip_pc, gt_pc);
    }

    printf("\n--- Analysis ---\n");
    printf("EQ:   per-copy cost = Theta(bit_width) -- no savings\n");
    printf("DISJ: per-copy cost = Theta(bit_width) -- strong direct sum, no savings\n");
    printf("IP:   per-copy cost = Theta(bit_width) -- full rank, no savings\n");
    printf("GT:   per-copy cost = Theta(log bit_width) -- AMORTIZATION WORKS!\n");

    /* Demonstrate amortization efficiency index */
    printf("\n--- Amortization Efficiency Index (AEI) ---\n");
    size_t eq_samples[] = {ds_eq_n_deterministic(1, 16),
                            ds_eq_n_deterministic(2, 16),
                            ds_eq_n_deterministic(4, 16),
                            ds_eq_n_deterministic(8, 16)};
    size_t ns[] = {1, 2, 4, 8};

    double aei_eq = dsa_amortization_efficiency_index(eq_samples, ns, 4);
    printf("AEI(EQ_16) = %.2f\n", aei_eq);
    printf("  >1 means amortization savings exist.\n");

    /* Direct sum exponent */
    printf("\n--- Direct Sum Exponent ---\n");
    double alpha = ds_direct_sum_exponent(eq_samples, 4);
    printf("alpha(EQ) = %.2f\n", alpha);
    printf("  alpha=1: linear direct sum (D(f^n) ~ n)\n");
    printf("  alpha=0.5: sqrt direct sum (generic lower bound)\n");

    printf("\n=== Done ===\n");
    return 0;
}
