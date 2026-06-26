#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "discrepancy.h"
#include "disc_functions.h"

int main(void) {
    printf("=== Discrepancy Method: Full Pipeline Demo ===\n\n");
    printf("Function      | N        | disc(M)     | R_pub LB\n");
    printf("--------------+----------+-------------+-----------\n");
    for (size_t n = 3; n <= 6; n++) {
        disc_matrix_t *m = disc_func_disj(n);
        if (m) {
            double d = disc_optimal(m, 3);
            size_t lb = disc_lower_bound(m, 0.333);
            printf("DISJ_%-4zu     | %4zux%-4zu | %11.6f | %5zu bits\n",
                   n, m->nrows, m->ncols, d, lb);
            disc_matrix_destroy(m);
        }
    }
    printf("\n");
    for (size_t n = 3; n <= 6; n++) {
        disc_matrix_t *m = disc_func_ip(n);
        if (m) {
            double d = disc_optimal(m, 3);
            size_t lb = disc_lower_bound(m, 0.333);
            printf("IP_%-4zu      | %4zux%-4zu | %11.6f | %5zu bits\n",
                   n, m->nrows, m->ncols, d, lb);
            disc_matrix_destroy(m);
        }
    }
    printf("\n");
    for (size_t n = 3; n <= 6; n++) {
        disc_matrix_t *m = disc_func_gt(n);
        if (m) {
            double d = disc_optimal(m, 3);
            size_t lb = disc_lower_bound(m, 0.333);
            printf("GT_%-4zu      | %4zux%-4zu | %11.6f | %5zu bits\n",
                   n, m->nrows, m->ncols, d, lb);
            disc_matrix_destroy(m);
        }
    }
    printf("\n=== Interpretation ===\n");
    printf("DISJ: disc ~ 2^{-cn}, Omega(n) LB (tight)\n");
    printf("IP:   disc = 2^{-n/2} (Hadamard matrix)\n");
    printf("GT:   disc ~ 1/sqrt(N), Theta(log n) LB (tight)\n");
    return 0;
}
