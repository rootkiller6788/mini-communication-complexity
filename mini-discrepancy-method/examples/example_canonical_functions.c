#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "discrepancy.h"
#include "disc_functions.h"
#include "disc_spectral.h"
#include "disc_yao.h"

static void analyze(const char *name, disc_matrix_t *mat) {
    if (!mat) { printf("%-10s: NULL\n", name); return; }
    double disc = disc_optimal(mat, 5);
    double her  = herdisc(mat, 8);
    double detb = disc_determinant_bound(mat);
    size_t cc   = disc_lower_bound(mat, 0.333);
    size_t rk   = disc_rank_lower_bound(mat);
    size_t fs   = disc_fooling_set_size(mat);
    size_t cov  = disc_greedy_cover(mat, 200);
    printf("%-10s | %4zux%-4zu | disc=%.4f | her=%.4f | det=%.6f | CC>=%3zu | rk>=%2zu\n",
           name, mat->nrows, mat->ncols, disc, her, detb, cc, rk);
}

int main(void) {
    printf("=== Canonical Function Comparison ===\n\n");
    printf("Function   | Size        | disc(M)  | herdisc  | det bound | CC LB | rk LB\n");
    printf("-----------+-------------+----------+----------+-----------+-------+-------\n");
    for (size_t n = 3; n <= 5; n++) {
        char b[20];
        disc_matrix_t *md = disc_func_disj(n); snprintf(b,sizeof(b),"DISJ_%zu",n); analyze(b,md); disc_matrix_destroy(md);
        disc_matrix_t *mi = disc_func_ip(n);   snprintf(b,sizeof(b),"IP_%zu",n);   analyze(b,mi); disc_matrix_destroy(mi);
        disc_matrix_t *mg = disc_func_gt(n);   snprintf(b,sizeof(b),"GT_%zu",n);   analyze(b,mg); disc_matrix_destroy(mg);
        disc_matrix_t *me = disc_func_eq(n);   snprintf(b,sizeof(b),"EQ_%zu",n);   analyze(b,me); disc_matrix_destroy(me);
        disc_matrix_t *mx = disc_func_xor(n);  snprintf(b,sizeof(b),"XOR_%zu",n);  analyze(b,mx); disc_matrix_destroy(mx);
        printf("\n");
    }
    disc_matrix_t *ma = disc_func_maj(4); analyze("MAJ_4", ma); disc_matrix_destroy(ma);
    disc_matrix_t *mg = disc_func_ghd(3); analyze("GHD_3", mg); disc_matrix_destroy(mg);
    disc_matrix_t *mt = disc_func_andor_tree(2); analyze("ANDOR_2", mt); disc_matrix_destroy(mt);
    printf("\n=== Observations ===\n");
    printf("1. IP_n: disc = 2^{-n/2} (Hadamard) -- extremal\n");
    printf("2. GT_n: disc ~ 1/sqrt(N) -- tight Theta(log n)\n");
    printf("3. EQ_n: small disc but O(1) CC -- method fails\n");
    printf("4. DISJ_n: disc = 2^{-Omega(n)} -- tight Omega(n)\n");
    return 0;
}
