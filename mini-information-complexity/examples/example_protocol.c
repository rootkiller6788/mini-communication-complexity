#include "info_complexity.h"
#include "info_distributions.h"
#include "info_protocols.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

int main(void) {
    printf("=== Example 3: Empirical IC Estimation and Protocol Simulation ===\n");
    srand((unsigned)time(NULL));

    /* Create a uniform joint distribution over 4x4 inputs */
    joint_distribution_t *jd = joint_dist_create_uniform(4, 4);
    printf("Joint distribution: uniform over 4x4, entropy = %.4f\n",
           joint_dist_entropy(jd));

    /* Build and evaluate a simple protocol */
    ic_det_protocol_t *proto = ic_proto_build_eq(4);
    printf("Protocol: depth = %zu, nodes = %zu, leaves = %zu\n",
           ic_det_proto_depth(proto), proto->num_nodes, proto->num_leaves);

    /* Sample from the distribution */
    printf("\nSampled inputs and protocol outputs:\n");
    for (int s = 0; s < 8; s++) {
        size_t x, y;
        joint_dist_sample(jd, &x, &y);
        cc_transcript_t *t = cc_transcript_create(64);
        int out = ic_det_proto_evaluate(proto, x, y, NULL, NULL, t);
        printf("  (x=%zu, y=%zu) -> output=%d, transcript_len=%zu\n",
               x, y, out, t->length);
        cc_transcript_destroy(t);
    }

    /* Compute empirical entropy from samples */
    empirical_distribution_t *ed = empirical_dist_create(4, 4);
    size_t xs[1000], ys[1000];
    joint_dist_sample_n(jd, xs, ys, 1000);
    empirical_dist_add_samples(ed, xs, ys, 1000);
    double H_plug = empirical_dist_entropy_plugin(ed);
    double H_mm = empirical_dist_entropy_miller_madow(ed);
    double H_cs = empirical_dist_entropy_chao_shen(ed);
    printf("\nEntropy estimators (1000 samples, 16 bins):\n");
    printf("  Plug-in:     %.4f\n", H_plug);
    printf("  Miller-Madow: %.4f\n", H_mm);
    printf("  Chao-Shen:   %.4f\n", H_cs);

    /* Alias sampling demo */
    double dist[] = {0.1, 0.2, 0.3, 0.4};
    alias_sampler_t *as = alias_sampler_create(dist, 4);
    size_t counts[4] = {0};
    for (int s = 0; s < 10000; s++) {
        size_t sample = alias_sampler_sample(as);
        counts[sample]++;
    }
    printf("\nAlias sampler (10000 draws):\n");
    for (int i = 0; i < 4; i++)
        printf("  P[%d]=%.1f: got %zu (expected %.1f)\n",
               i, dist[i], counts[i], dist[i] * 10000.0);
    alias_sampler_destroy(as);

    /* Cleanup */
    empirical_dist_destroy(ed);
    ic_det_proto_destroy(proto);
    joint_dist_destroy(jd);

    printf("\n=== Done ===\n");
    return 0;
}