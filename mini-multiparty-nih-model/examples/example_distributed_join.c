/*
 * example_distributed_join.c — Distributed Database Join in NIH Model
 *
 * This example demonstrates how the multiparty NIH communication model
 * applies to distributed database query optimization.
 *
 * Scenario: A global e-commerce platform has customer data partitioned
 * across 3 regional data centers (US, EU, APAC). The platform wants
 * to compute a customer-product join to detect cross-region fraud
 * patterns without moving all raw data to a central location.
 *
 * The NIH model captures the communication cost of computing the join
 * across partitioned relations using sketching techniques.
 *
 * Reference: Alon, Gibbons, Matias, Szegedy (PODS 2002)
 *            Cormode et al. (2012) — Synopses for Massive Data
 */

#include "mcc_nih.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int main(void) {
    printf("=== Distributed Database Join in NIH Communication Model ===\n\n");

    /* Simulate 3 data centers */
    int k = 3;
    MCCRelationFragment centers[3];
    const char *names[3] = {"US-East", "EU-West", "APAC-Tokyo"};

    for (int i = 0; i < k; i++) {
        mcc_relation_init(&centers[i], i);
    }

    /* Populate with sample customer-product transactions */
    MCCDatabaseTuple t;
    memset(&t, 0, sizeof(t));

    /* US-East transactions */
    t.key = 101; t.value = 500; t.score = 0.95;
    snprintf(t.label, sizeof(t.label), "cust_101");
    mcc_relation_add(&centers[0], &t);

    t.key = 102; t.value = 300; t.score = 0.80;
    snprintf(t.label, sizeof(t.label), "cust_102");
    mcc_relation_add(&centers[0], &t);

    t.key = 101; t.value = 450; t.score = 0.90;
    snprintf(t.label, sizeof(t.label), "cust_101_prod_B");
    mcc_relation_add(&centers[0], &t);

    /* EU-West transactions */
    t.key = 101; t.value = 250; t.score = 0.85;
    snprintf(t.label, sizeof(t.label), "cust_101_prod_C");
    mcc_relation_add(&centers[1], &t);

    t.key = 103; t.value = 700; t.score = 0.92;
    snprintf(t.label, sizeof(t.label), "cust_103");
    mcc_relation_add(&centers[1], &t);

    t.key = 102; t.value = 150; t.score = 0.75;
    snprintf(t.label, sizeof(t.label), "cust_102_prod_D");
    mcc_relation_add(&centers[1], &t);

    /* APAC-Tokyo transactions */
    t.key = 101; t.value = 600; t.score = 0.97;
    snprintf(t.label, sizeof(t.label), "cust_101_prod_E");
    mcc_relation_add(&centers[2], &t);

    t.key = 104; t.value = 350; t.score = 0.88;
    snprintf(t.label, sizeof(t.label), "cust_104");
    mcc_relation_add(&centers[2], &t);

    t.key = 101; t.value = 200; t.score = 0.70;
    snprintf(t.label, sizeof(t.label), "cust_101_prod_F");
    mcc_relation_add(&centers[2], &t);

    /* Print data distribution */
    printf("Data Distribution:\n");
    for (int i = 0; i < k; i++) {
        printf("  Data Center %s (Server %d):\n", names[i], i);
        for (size_t j = 0; j < centers[i].num_tuples; j++) {
            printf("    [%zu] key=%lld value=%lld score=%.2f label=%s\n",
                   j,
                   (long long)centers[i].tuples[j].key,
                   (long long)centers[i].tuples[j].value,
                   centers[i].tuples[j].score,
                   centers[i].tuples[j].label);
        }
    }

    printf("\n--- Communication Cost Analysis ---\n");
    size_t total_tuples = 0;
    for (int i = 0; i < k; i++) total_tuples += centers[i].num_tuples;

    printf("Total tuples across all centers: %zu\n", total_tuples);
    printf("Exact join communication (full data transfer):\n");
    printf("  = sum of (num_tuples_i * sizeof(tuple)) across %d centers\n", k);
    size_t full_comm = 0;
    for (int i = 0; i < k; i++) {
        size_t local = centers[i].num_tuples * sizeof(MCCDatabaseTuple) * 8;
        full_comm += local;
        printf("  Center %d: %zu tuples × %zu bits = %zu bits\n",
               i, centers[i].num_tuples,
               sizeof(MCCDatabaseTuple) * 8, local);
    }
    printf("  Total exact join communication: %zu bits\n", full_comm);

    const MCCRelationFragment *frags[3] = {
        &centers[0], &centers[1], &centers[2]
    };

    printf("\n--- Exact Join Result ---\n");
    int64_t exact = mcc_distributed_join_exact(frags, k);
    printf("Exact equi-join count (pairs from different servers): %lld\n",
           (long long)exact);

    printf("\n--- Approximate Join using AMS Sketch ---\n");
    size_t sketch_sizes[] = { 16, 64, 256 };
    for (int si = 0; si < 3; si++) {
        size_t ss = sketch_sizes[si];
        double est = mcc_distributed_join_ams(frags, k, ss);
        double error = fabs(est - (double)exact) / (double)(exact + 1e-10) * 100.0;
        size_t sketch_comm = (size_t)k * ss * 64;

        printf("  Sketch size %zu: estimate=%.2f, error=%.1f%%, "
               "communication=%zu bits\n",
               ss, est, error, sketch_comm);
    }

    printf("\n--- Approximate Join using Count-Min Sketch ---\n");
    double eps_values[] = { 0.5, 0.2, 0.1 };
    for (int ei = 0; ei < 3; ei++) {
        double eps = eps_values[ei];
        int64_t est = mcc_distributed_join_count(frags, k, eps, 0.01);
        double error = fabs((double)est - (double)exact) /
                       (double)(exact + 1e-10) * 100.0;

        size_t cm_width = (size_t)ceil(exp(1.0) / eps);
        size_t cm_depth = (size_t)ceil(log(100.0));
        size_t cm_comm = (size_t)k * cm_width * cm_depth * 64;

        printf("  eps=%.1f: estimate=%lld, error=%.1f%%, "
               "CM sketch size=%zu×%zu, communication=%zu bits\n",
               eps, (long long)est, error,
               cm_width, cm_depth, cm_comm);
    }

    printf("\n--- Communication Reduction Analysis ---\n");
    printf("Method              | Communication (bits) | Reduction\n");
    printf("--------------------|----------------------|----------\n");
    printf("Exact transfer      | %20zu | 1×\n", full_comm);

    size_t best_sketch_comm = (size_t)k * 16 * 64; /* smallest sketch */
    printf("AMS sketch (t=16)   | %20zu | %.0f×\n",
           best_sketch_comm,
           (double)full_comm / (double)best_sketch_comm);

    size_t cm_comm = (size_t)k *
        (size_t)ceil(exp(1.0) / 0.5) *
        (size_t)ceil(log(100.0)) * 64;
    printf("Count-Min (eps=0.5) | %20zu | %.0f×\n",
           cm_comm,
           (double)full_comm / (double)cm_comm);

    printf("\nKey insight: Communication complexity of distributed joins\n");
    printf("can be reduced from O(data_size) to O(1/eps^2) using\n");
    printf("linear sketches, at the cost of controlled approximation error.\n");
    printf("This is a direct application of multiparty NIH communication\n");
    printf("complexity theory to database systems.\n");

    for (int i = 0; i < k; i++) free(centers[i].tuples);

    printf("\n=== Example Complete ===\n");
    return 0;
}
