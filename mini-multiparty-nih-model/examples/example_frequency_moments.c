/*
 * example_frequency_moments.c — Frequency Moments & Heavy Hitters
 *
 * This example demonstrates multiparty frequency moment computation
 * using AMS sketches and Count-Min sketches in the NIH model.
 *
 * Scenario: A distributed system with 3 monitoring nodes tracks
 * event frequencies. The coordinator needs F_0, F_1, F_2, F_inf
 * and heavy hitter detection with sublinear communication.
 *
 * Reference: Alon, Matias, Szegedy (JCSS 1999)
 *            Cormode, Muthukrishnan (J. Algorithms 2005)
 */

#include "mcc_nih.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Frequency Moments in Multiparty NIH Model ===\n\n");

    int k = 3;
    MCCStream streams[3];

    for (int i = 0; i < k; i++) {
        mcc_stream_init(&streams[i], i);
    }

    /* Node 1: events A, B, C, A, A */
    mcc_stream_add(&streams[0], 1, 1);  /* A: event 1 */
    mcc_stream_add(&streams[0], 2, 1);  /* B: event 2 */
    mcc_stream_add(&streams[0], 3, 1);  /* C: event 3 */
    mcc_stream_add(&streams[0], 1, 1);  /* A again */
    mcc_stream_add(&streams[0], 1, 1);  /* A again */

    /* Node 2: events B, C, D, B */
    mcc_stream_add(&streams[1], 2, 1);  /* B */
    mcc_stream_add(&streams[1], 3, 1);  /* C */
    mcc_stream_add(&streams[1], 4, 1);  /* D: event 4 */
    mcc_stream_add(&streams[1], 2, 1);  /* B again */

    /* Node 3: events A, D, E */
    mcc_stream_add(&streams[2], 1, 1);  /* A */
    mcc_stream_add(&streams[2], 4, 1);  /* D */
    mcc_stream_add(&streams[2], 5, 1);  /* E: event 5 */

    const MCCStream *stream_ptrs[3] = { &streams[0], &streams[1], &streams[2] };

    printf("Stream contents:\n");
    for (int i = 0; i < k; i++) {
        printf("  Node %d: %zu events\n", i, streams[i].length);
        for (size_t j = 0; j < streams[i].length; j++) {
            printf("    [%zu] element=%llu value=%lld\n",
                   j,
                   (unsigned long long)streams[i].elements[j].element_id,
                   (long long)streams[i].elements[j].value);
        }
    }

    printf("\n--- Exact Frequency Moments ---\n");
    size_t f0 = mcc_f0_compute(stream_ptrs, k);
    int64_t f1 = mcc_f1_compute(stream_ptrs, k);
    double f2 = mcc_f2_compute(stream_ptrs, k);
    int64_t finf = mcc_finf_compute(stream_ptrs, k);

    printf("F_0 (distinct elements): %zu\n", f0);
    printf("F_1 (total count):       %lld\n", (long long)f1);
    printf("F_2 (second moment):     %.1f\n", f2);
    printf("F_inf (max frequency):   %lld\n", (long long)finf);

    printf("\n--- AMS Sketch (F_2 estimation) ---\n");
    MCCAMSSketch ams;
    mcc_ams_sketch_init(&ams, 128, 42);

    for (int i = 0; i < k; i++) {
        MCCAMSSketch local;
        mcc_ams_sketch_init(&local, 128, (uint64_t)(42 + i * 100));

        for (size_t j = 0; j < streams[i].length; j++) {
            mcc_ams_sketch_update(&local,
                streams[i].elements[j].element_id,
                streams[i].elements[j].value);
        }

        mcc_ams_sketch_merge(&ams, &local);
        mcc_ams_sketch_free(&local);
    }

    double f2_est = mcc_ams_sketch_estimate(&ams);
    double f2_error = fabs(f2_est - f2) / f2 * 100.0;

    printf("True F_2:    %.1f\n", f2);
    printf("AMS estimate: %.1f\n", f2_est);
    printf("Relative error: %.2f%%\n", f2_error);
    printf("Communication per node: %zu × 64 bits = %zu bits\n",
           ams.num_counters, ams.num_counters * 64);
    printf("Total communication: %zu bits\n", k * ams.num_counters * 64);
    printf("vs. exact computation: %zu bits (all data)\n",
           (streams[0].length + streams[1].length + streams[2].length) * 64);

    mcc_ams_sketch_free(&ams);

    printf("\n--- Count-Min Sketch (Heavy Hitters) ---\n");
    MCCCountMinSketch cm;
    mcc_countmin_init(&cm, 0.1, 0.05, 0xFFFFFFFFFFFFFFC5ULL, 12345);

    for (int i = 0; i < k; i++) {
        MCCCountMinSketch local;
        mcc_countmin_init(&local, 0.1, 0.05,
            0xFFFFFFFFFFFFFFC5ULL, (uint64_t)(12345 + i * 200));

        for (size_t j = 0; j < streams[i].length; j++) {
            mcc_countmin_update(&local,
                streams[i].elements[j].element_id,
                streams[i].elements[j].value);
        }

        mcc_countmin_merge(&cm, &local);
        mcc_countmin_free(&local);
    }

    printf("Frequency estimates:\n");
    for (uint64_t eid = 1; eid <= 5; eid++) {
        int64_t est = mcc_countmin_query(&cm, eid);
        int64_t true_freq = 0;
        for (int i = 0; i < k; i++) {
            for (size_t j = 0; j < streams[i].length; j++) {
                if (streams[i].elements[j].element_id == eid) {
                    true_freq += streams[i].elements[j].value;
                }
            }
        }
        printf("  Element %llu: true=%lld, CM-estimate=%lld\n",
               (unsigned long long)eid,
               (long long)true_freq, (long long)est);
    }

    printf("CM sketch size: %zu rows × %zu cols = %zu counters\n",
           cm.depth, cm.width, cm.depth * cm.width);
    printf("Communication: %zu bits per node\n",
           cm.depth * cm.width * 64);

    mcc_countmin_free(&cm);

    printf("\n--- Communication Cost Summary ---\n");
    printf("Exact computation: O(k * N) bits "
           "(N = total stream length)\n");
    printf("AMS sketch: O(k / ε²) bits for F_2\n");
    printf("Count-Min: O(k / ε * log(1/δ)) bits for heavy hitters\n");
    printf("Key insight: sublinear communication achieves "
           "provable approximation guarantees!\n");

    for (int i = 0; i < k; i++) free(streams[i].elements);

    printf("\n=== Example Complete ===\n");
    return 0;
}
