#include "info_complexity.h"
#include "info_distributions.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Example 1: Entropy and Mutual Information ===\n");
    srand(42);

    /* Binary entropy curve */
    printf("\nBinary entropy H(p):\n");
    for (int i = 0; i <= 10; i++) {
        double p = i / 10.0;
        printf("  H(%.1f) = %.6f\n", p, entropy_binary(p));
    }

    /* Mutual information for correlated distributions */
    printf("\nMutual information I(X;Y) for correlated binary variables:\n");
    for (double rho = 0.0; rho <= 1.0; rho += 0.2) {
        joint_distribution_t *jd = joint_dist_create_correlated(2, rho);
        double mi = joint_dist_mutual_info(jd);
        printf("  rho=%.1f: I(X;Y)=%.6f bits\n", rho, mi);
        joint_dist_destroy(jd);
    }

    /* KL divergence: distinguishability of distributions */
    printf("\nKL divergence examples:\n");
    double p[] = {0.9, 0.1};
    double q[] = {0.1, 0.9};
    double d_kl = kl_divergence(p, q, 2);
    printf("  D_KL((0.9,0.1) || (0.1,0.9)) = %.6f\n", d_kl);

    double jsd = jensen_shannon_divergence(p, q, 2);
    printf("  JSD((0.9,0.1) || (0.1,0.9)) = %.6f\n", jsd);

    printf("\n=== Done ===\n");
    return 0;
}