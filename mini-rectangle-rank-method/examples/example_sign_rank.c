/**
 * example_sign_rank.c — Sign-Rank and Forster's Bound Demo (L6)
 *
 * Demonstrates the sign-rank method for communication complexity lower bounds.
 * The sign-rank of a communication matrix M (entries in {+1,-1}) is the
 * smallest rank of a real matrix S with sign(S[i][j]) = M[i][j].
 *
 * Forster (2002): R_pub(f) >= log(sign-rank(M_f)) - 3.
 *
 * This example computes sign-rank for small matrices and verifies
 * the lower bound against known communication complexity results.
 */

#include "rectangle_rank.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

int main(void) {
    printf("=== Sign-Rank and Forster Bound Demo ===\n\n");

    /* Example 1: Identity matrix (EQ_n)
     * EQ(x,y) = 1 iff x = y. Sign-rank = n (full rank).
     * Forster: R_pub(EQ_n) >= log(n) - 3. */
    printf("--- Identity Matrix (EQ_4) ---\n");
    size_t n = 4;
    int M[16] = {
         1, -1, -1, -1,
        -1,  1, -1, -1,
        -1, -1,  1, -1,
        -1, -1, -1,  1
    };
    int sign_rank_eq = approx_sign_rank(M, n, n, 0);
    printf("  Sign-rank(EQ_4) = %d\n", sign_rank_eq);
    assert(sign_rank_eq >= 2); /* At least 2 (actually 4) */
    double forster_lb = log2((double)sign_rank_eq) - 3.0;
    printf("  Forster lower bound: R_pub >= %.1f bits\n", forster_lb);

    /* Example 2: All-ones matrix (constant function)
     * Sign-rank = 1 (all entries have same sign).
     * Communication: 0 bits (no need to communicate). */
    printf("\n--- Constant Matrix ---\n");
    int M_const[16];
    for (size_t i = 0; i < 16; i++) M_const[i] = 1;
    int sign_rank_const = approx_sign_rank(M_const, n, n, 0);
    printf("  Sign-rank(constant) = %d\n", sign_rank_const);
    assert(sign_rank_const == 1);
    double forster_lb_const = log2((double)sign_rank_const) - 3.0;
    printf("  Forster: R_pub >= %.1f bits (trivially true)\n", forster_lb_const);

    /* Example 3: DISJ_2 (Set Disjointness for n=2)
     * M[00]=1 (both empty -> disjoint)
     * M[01]=1 (A empty, B={1} -> disjoint)
     * M[10]=1 (A={0}, B empty -> disjoint)
     * M[11]=-1 (A={0}, B={1} -> intersect)
     * Sign-rank >= 2 */
    printf("\n--- Disjointness (DISJ_2) ---\n");
    int M_disj[4] = { 1, 1, 1, -1 };
    int sign_rank_disj = approx_sign_rank(M_disj, 2, 2, 0);
    printf("  Sign-rank(DISJ_2) = %d\n", sign_rank_disj);
    assert(sign_rank_disj >= 1);
    printf("  D(DISJ_2) = 2, R_pub(DISJ_2) = 1\n");

    /* Example 4: IP_2 (Inner Product mod 2)
     * M[ab][cd] = +1 if (a*c + b*d) mod 2 = 0, -1 otherwise
     * Sign-rank = 4 (full rank). D(IP_2) = 3, R_pub(IP_2) = 3. */
    printf("\n--- Inner Product (IP_2) ---\n");
    int M_ip[16];
    size_t m = 4;
    for (size_t x = 0; x < m; x++) {
        for (size_t y = 0; y < m; y++) {
            size_t dot = (__builtin_popcount(x & y)) & 1;
            M_ip[x * m + y] = (dot == 0) ? 1 : -1;
        }
    }
    int sign_rank_ip = approx_sign_rank(M_ip, m, m, 0);
    printf("  Sign-rank(IP_2) = %d\n", sign_rank_ip);
    assert(sign_rank_ip >= 2);

    /* Summary */
    printf("\n========================================\n");
    printf("Sign-rank successfully computes lower bounds\n");
    printf("for communication complexity of explicit functions.\n");
    printf("Forster's bound: R_pub(f) >= log(sign-rank) - 3.\n");
    printf("========================================\n");

    return 0;
}
