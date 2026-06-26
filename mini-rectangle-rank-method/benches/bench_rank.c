/**
 * @file bench_rank.c
 * @brief Performance benchmarks for rank computations.
 *
 * Build with: gcc -I../include bench_rank.c ../src/*.c -lm -o bench_rank
 */
#include "rank_bounds.h"
#include "matrix_factorization.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

static double get_time_sec(void) {
    return (double)clock() / (double)CLOCKS_PER_SEC;
}

int main(void) {
    printf("=== Rank Computation Benchmarks ===\n\n");

    /* GF(2) rank benchmark */
    for (size_t size = 64; size <= 512; size *= 2) {
        size_t N = size * size;
        uint8_t *data = (uint8_t *)malloc(N);
        if (!data) continue;
        for (size_t i = 0; i < N; i++)
            data[i] = (uint8_t)((i * 6364136223846793005ULL) & 1);

        double t0 = get_time_sec();
        size_t r = rank_gf2(data, size, size);
        double t1 = get_time_sec();
        printf("GF(2) rank %zux%zu: rank=%zu, time=%.4fs\n",
               size, size, r, t1 - t0);
        free(data);
    }

    /* Real rank benchmark */
    printf("\n");
    for (size_t size = 32; size <= 256; size *= 2) {
        real_matrix_t *mat = real_matrix_create(size, size);
        if (!mat) continue;
        for (size_t i = 0; i < size * size; i++)
            mat->data[i] = (double)((i * 6364136223846793005ULL) % 100) - 50.0;

        double t0 = get_time_sec();
        size_t r = rank_real(mat, 1e-8);
        double t1 = get_time_sec();
        printf("Real rank %zux%zu: rank=%zu, time=%.4fs\n",
               size, size, r, t1 - t0);
        real_matrix_destroy(mat);
    }

    /* gamma_2 benchmark */
    printf("\n");
    for (size_t size = 8; size <= 64; size *= 2) {
        real_matrix_t *mat = real_matrix_create(size, size);
        if (!mat) continue;
        for (size_t i = 0; i < size * size; i++)
            mat->data[i] = ((i % 2) == 0) ? 1.0 : -1.0;

        double t0 = get_time_sec();
        double g2 = gamma2_sdp(mat, 8, 100, 0.001);
        double t1 = get_time_sec();
        printf("gamma_2 %zux%zu: g2=%.3f, time=%.4fs\n",
               size, size, g2, t1 - t0);
        real_matrix_destroy(mat);
    }

    printf("\nBenchmarks complete.\n");
    return 0;
}
