/**
 * @file bench_lifting.c
 * @brief Performance Benchmarks for Lifting Theorem Operations
 *
 * Benchmarks key operations:
 * 1. Decision tree construction and evaluation
 * 2. GF(2) matrix rank computation
 * 3. Gadget composition and evaluation
 * 4. Fourier transform performance
 * 5. Monochrome rectangle partitioning
 */

#include "decision_tree.h"
#include "lifting_core.h"
#include "gadgets.h"
#include "communication_matrix.h"
#include "query_complexity.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <assert.h>

static double get_time_sec(void) {
    return (double)clock() / (double)CLOCKS_PER_SEC;
}

static void bench_dt_construction(void) {
    printf("--- Benchmark: Decision Tree Construction ---\n");
    for (size_t n = 2; n <= 8; n++) {
        bool_func_t *f = bool_func_from_name(n, "PARITY");
        if (!f) continue;
        double start = get_time_sec();
        decision_tree_t *dt = dt_greedy_build(f);
        double elapsed = get_time_sec() - start;
        printf("  n=%zu: %.6f sec (depth=%zu, leaves=%zu)\n",
               n, elapsed, dt_compute_depth(dt), dt_count_leaves(dt));
        dt_destroy(dt);
        bool_func_destroy(f);
    }
}

static void bench_gf2_rank(void) {
    printf("--- Benchmark: GF(2) Matrix Rank ---\n");
    for (size_t size = 4; size <= 64; size *= 2) {
        cc_matrix_t *mat = cc_matrix_create(size, size);
        if (!mat) continue;
        /* Fill with random-ish pattern */
        for (size_t r = 0; r < size; r++)
            for (size_t c = 0; c < size; c++)
                cc_matrix_set(mat, r, c, ((r * 7 + c * 13) % 3) == 0 ? 1 : 0);

        double start = get_time_sec();
        size_t rank = cc_matrix_rank_gf2(mat);
        double elapsed = get_time_sec() - start;
        printf("  %zux%zu: %.6f sec (rank=%zu)\n", size, size, elapsed, rank);
        cc_matrix_destroy(mat);
    }
}

static void bench_gadget_composition(void) {
    printf("--- Benchmark: Gadget Composition ---\n");
    for (size_t n = 2; n <= 16; n *= 2) {
        bool_func_t *f = bool_func_from_name(n, "PARITY");
        if (!f) continue;
        gadget_t *g = gadget_from_name("NAND", 0);
        composed_func_t *cf = composed_func_create(f, g);

        double start = get_time_sec();
        for (size_t iter = 0; iter < 10000; iter++) {
            size_t alice[16], bob[16];
            for (size_t i = 0; i < n; i++) {
                alice[i] = (iter + i) % 2;
                bob[i] = ((iter * 3 + i) % 2);
            }
            composed_func_eval(cf, alice, bob);
        }
        double elapsed = get_time_sec() - start;
        printf("  n=%zu: %.6f sec (10000 evals)\n", n, elapsed);

        composed_func_destroy(cf);
        bool_func_destroy(f);
        gadget_destroy(g);
    }
}

static void bench_fourier_transform(void) {
    printf("--- Benchmark: Walsh-Hadamard Transform ---\n");
    for (size_t n = 2; n <= 16; n++) {
        bool_func_t *f = bool_func_from_name(n, "PARITY");
        if (!f) continue;
        double start = get_time_sec();
        double *coeffs = dt_fourier_coefficients(f);
        double elapsed = get_time_sec() - start;
        printf("  n=%zu (2^%zu=%zu): %.6f sec\n",
               n, n, (size_t)1 << n, elapsed);
        free(coeffs);
        bool_func_destroy(f);
    }
}

static void bench_rectangle_partition(void) {
    printf("--- Benchmark: Rectangle Partition ---\n");
    for (size_t size = 2; size <= 8; size++) {
        cc_matrix_t *mat = cc_matrix_create(size, size);
        if (!mat) continue;
        for (size_t r = 0; r < size; r++)
            for (size_t c = 0; c < size; c++)
                cc_matrix_set(mat, r, c, ((r + c) % 2) ? 1 : 0);

        double start = get_time_sec();
        size_t pn = cc_matrix_partition_number_greedy(mat);
        double elapsed = get_time_sec() - start;
        printf("  %zux%zu: %.6f sec (partition#=%zu)\n",
               size, size, elapsed, pn);
        cc_matrix_destroy(mat);
    }
}

int main(void) {
    printf("=== Lifting Theorems: Performance Benchmarks ===\n\n");
    bench_dt_construction();
    printf("\n");
    bench_gf2_rank();
    printf("\n");
    bench_gadget_composition();
    printf("\n");
    bench_fourier_transform();
    printf("\n");
    bench_rectangle_partition();
    printf("\n=== Benchmarks Complete ===\n");
    return 0;
}