/*
 * example_fooling_set.c — Lower Bound Demonstration Using Fooling Sets
 *
 * This example demonstrates the fooling set method for proving
 * lower bounds on deterministic communication complexity.
 *
 * The fooling set theorem (Kushilevitz & Nisan, §2.4):
 *   If f has a fooling set S of size s, then D(f) ≥ log₂(s).
 *
 * We construct fooling sets for several functions and compare
 * the obtained lower bounds with known optimal results:
 *
 *   EQ_n:  fooling set size 2^n → D(EQ_n) ≥ n     (tight)
 *   DISJ_n: fooling set size 2^n/n → D(DISJ_n) ≥ n - log n
 *   GT_n:   fooling set size n   → D(GT_n) ≥ log n (loose)
 *
 * Reference: Kushilevitz & Nisan (1997), Chapter 2
 */

#include "mcc_nih.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/*
 * Construct a fooling set for EQ_n:
 * S = {(x, x) : x ∈ {0,1}^n}
 * |S| = 2^n → D(EQ_n) ≥ n (tight!)
 */
static void demonstrate_eq_fooling(void) {
    printf("--- Fooling Set for Equality (EQ_n) ---\n");

    int n_bits = 4;
    MCCFoolingSet fs;
    mcc_fooling_set_init(&fs, n_bits, 1);

    /* Enumerate all 2^4 = 16 inputs */
    for (uint64_t x = 0; x < (1ULL << n_bits); x++) {
        uint64_t packed = x;
        mcc_fooling_set_add(&fs, &packed, &packed);
    }

    printf("Fooling set size: %zu\n", fs.size);
    printf("Lower bound: D(EQ_%d) >= ceil(log_2(%zu)) = %zu bits\n",
           n_bits, fs.size, mcc_fooling_set_bound(&fs));
    printf("Known result: D(EQ_n) = n  (tight!)\n");

    mcc_fooling_set_free(&fs);
}

/*
 * Construct a fooling set for DISJ_n via subset construction.
 *
 * For each element i ∈ [n], construct sets where i is in both
 * Alice's and Bob's set. These form a fooling set of size n:
 * S = { ( {i}, {i} ) : i ∈ [n] }
 *
 * Common f-value = 0 (not disjoint → intersect at i).
 *
 * Trick: For any (A, B) and (A', B'), if i ∈ A ∩ B and j ∈ A' ∩ B'
 * with i ≠ j, then A ∩ B' = ∅ (disjoint = 1) making the pair
 * non-fooling. Wait, we need the reverse:
 *   Condition: f(A, B) = f(A', B') = 0, but
 *   f(A, B') ≠ 0. Since A = {i}, B' = {j}, A ∩ B' = ∅.
 *   So f(A, B') = 1 ≠ 0 ✓
 *
 * Therefore S is a valid fooling set!
 * |S| = n → D(DISJ_n) ≥ log₂(n).
 */
static void demonstrate_disj_fooling(void) {
    printf("\n--- Fooling Set for Disjointness (DISJ_n) ---\n");

    size_t n_elements = 8;
    MCCFoolingSet fs;
    mcc_fooling_set_init(&fs, n_elements, 0);

    for (size_t i = 0; i < n_elements; i++) {
        uint64_t single_element[1];
        single_element[0] = 1ULL << i;
        mcc_fooling_set_add(&fs, single_element, single_element);
    }

    printf("Fooling set size: %zu\n", fs.size);
    size_t lb = mcc_fooling_set_bound(&fs);
    printf("Lower bound: D(DISJ_%zu) >= %zu bits\n", n_elements, lb);
    printf("Known result: D(DISJ_n) = n + 1 (tight! — requires rectangle method)\n");
    printf("Note: The fooling set bound is not always tight.\n");
    printf("      For DISJ_n, rectangle partition gives tighter n+1 bound.\n");

    mcc_fooling_set_free(&fs);
}

/*
 * Demonstrate the relationship between fooling set size
 * and communication complexity for varying n.
 */
static void demonstrate_fooling_scaling(void) {
    printf("\n--- Fooling Set Bound Scaling ---\n");
    printf("%8s | %14s | %14s\n", "n", "fooling_size", "lower_bound");
    printf("---------------------------------------------\n");

    for (int n = 2; n <= 64; n *= 2) {
        size_t fs_size = (size_t)n;
        /* D(f) >= log2(n) for a function with linear fooling set */
        double bound = log2((double)fs_size);
        printf("%8d | %14zu | %14.2f\n", n, fs_size, bound);
    }

    printf("\nKey insight: Even a quadratic fooling set (size n^2)\n");
    printf("gives only D(f) >= 2 log n, far from the n+1 for DISJ.\n");
    printf("This shows why the rectangle/cube partition method is\n");
    printf("stronger for many functions.\n");
}

/*
 * Compare lower bound methods.
 */
static void demonstrate_method_comparison(void) {
    printf("\n--- Lower Bound Method Comparison ---\n");

    MCCCommMatrix *mat = mcc_matrix_alloc(1ULL << 4, 1ULL << 4);

    /* Fill with EQ matrix: 1 on diagonal, 0 elsewhere */
    for (size_t i = 0; i < (1ULL << 4); i++) {
        for (size_t j = 0; j < (1ULL << 4); j++) {
            mcc_matrix_set(mat, i, j, (i == j) ? 1 : 0);
        }
    }

    int rank = mcc_matrix_rank(mat);
    size_t rank_lb = mcc_rank_bound(mat);

    printf("Function: EQ_16 (over {0,1}^16)\n");
    printf("Matrix size: %zu × %zu\n", mat->rows, mat->cols);
    printf("Rank(M_EQ): %d\n", rank);
    printf("Rank lower bound: D(EQ) >= %zu bits\n", rank_lb);

    MCCFoolingSet fs;
    mcc_fooling_set_init(&fs, 4, 1);
    for (uint64_t x = 0; x < 16; x++) {
        uint64_t packed = x;
        mcc_fooling_set_add(&fs, &packed, &packed);
    }
    size_t fs_lb = mcc_fooling_set_bound(&fs);
    printf("Fooling set size: %zu\n", fs.size);
    printf("Fooling set bound: D(EQ) >= %zu bits\n", fs_lb);

    printf("\nComparison:\n");
    printf("  Rank bound: %zu bits\n", rank_lb);
    printf("  Fooling set bound: %zu bits\n", fs_lb);
    printf("  Known exact D(EQ_4) = 4 bits (tight from rank bound)\n");

    mcc_fooling_set_free(&fs);
    mcc_matrix_free(mat);
}

int main(void) {
    printf("=== Fooling Set Method for Communication Lower Bounds ===\n\n");

    printf("Theorem (Kushilevitz-Nisan 2.20):\n");
    printf("  If f has a fooling set S of size s with common value v,\n");
    printf("  then D(f) >= ceil(log_2(s)).\n\n");
    printf("Proof sketch: Each fooling pair must reach a distinct leaf\n");
    printf("in the protocol tree, so the tree has at least |S| leaves\n");
    printf("and depth >= log_2(|S|).\n\n");

    demonstrate_eq_fooling();
    demonstrate_disj_fooling();
    demonstrate_fooling_scaling();
    demonstrate_method_comparison();

    printf("\n=== Example Complete ===\n");
    return 0;
}
