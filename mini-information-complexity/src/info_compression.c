/**
 * @file info_compression.c
 * @brief Protocol Compression via Information Cost
 *
 * Implements Braverman's interactive compression theorem: any protocol
 * with information cost I can be compressed to a protocol with
 * communication O(I log I) while preserving correctness.
 *
 * Reference: Braverman (2012). "Interactive Information Complexity."
 *            Braverman & Garg (2014). "Public vs Private Coin."
 *
 * Knowledge Coverage: L5 (Algorithms), L7 (Applications), L8 (Advanced)
 */
#include "info_compression.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>

/* ================================================================== */
/* Compressed Protocol Structure                                       */
/* ================================================================== */

compressed_protocol_t *comp_proto_create(size_t capacity) {
    compressed_protocol_t *cp = calloc(1, sizeof(compressed_protocol_t));
    if (!cp) return NULL;
    cp->capacity = capacity > 0 ? capacity : 64;
    cp->nodes = calloc(cp->capacity, sizeof(comp_proto_node_t));
    if (!cp->nodes) { free(cp); return NULL; }
    cp->num_nodes = 0;
    return cp;
}

void comp_proto_destroy(compressed_protocol_t *cp) {
    if (cp) { free(cp->nodes); free(cp); }
}

static void comp_proto_grow(compressed_protocol_t *cp) {
    size_t new_cap = cp->capacity * 2;
    comp_proto_node_t *new_nodes = realloc(cp->nodes,
        new_cap * sizeof(comp_proto_node_t));
    if (new_nodes) {
        cp->nodes = new_nodes;
        cp->capacity = new_cap;
    }
}

size_t comp_proto_add_leaf(compressed_protocol_t *cp, int output) {
    if (!cp) return SIZE_MAX;
    if (cp->num_nodes >= cp->capacity) comp_proto_grow(cp);
    if (cp->num_nodes >= cp->capacity) return SIZE_MAX;
    size_t idx = cp->num_nodes++;
    cp->nodes[idx].speaker = -1;
    cp->nodes[idx].output = output;
    cp->nodes[idx].left_child = SIZE_MAX;
    cp->nodes[idx].right_child = SIZE_MAX;
    cp->nodes[idx].compressed = true;
    return idx;
}

size_t comp_proto_add_internal(compressed_protocol_t *cp, int speaker,
                                size_t left_idx, size_t right_idx) {
    if (!cp) return SIZE_MAX;
    if (cp->num_nodes >= cp->capacity) comp_proto_grow(cp);
    if (cp->num_nodes >= cp->capacity) return SIZE_MAX;
    size_t idx = cp->num_nodes++;
    cp->nodes[idx].speaker = speaker;
    cp->nodes[idx].output = -1;
    cp->nodes[idx].left_child = left_idx;
    cp->nodes[idx].right_child = right_idx;
    cp->nodes[idx].compressed = false;
    if (idx == 0) cp->original_depth = 1;
    return idx;
}

size_t comp_proto_depth(const compressed_protocol_t *cp) {
    if (!cp || cp->num_nodes == 0) return 0;
    /* Compute max depth via DFS */
    size_t *stack = malloc(cp->num_nodes * sizeof(size_t));
    size_t *depths = calloc(cp->num_nodes, sizeof(size_t));
    if (!stack || !depths) { free(stack); free(depths); return 0; }

    size_t sp = 0, max_d = 0;
    stack[sp++] = 0;
    depths[0] = 1;

    while (sp > 0) {
        size_t u = stack[--sp];
        size_t d = depths[u];
        if (d > max_d) max_d = d;
        comp_proto_node_t *node = &cp->nodes[u];
        if (node->speaker >= 0) {
            if (node->left_child < cp->num_nodes) {
                stack[sp] = node->left_child;
                depths[node->left_child] = d + 1;
                sp++;
            }
            if (node->right_child < cp->num_nodes) {
                stack[sp] = node->right_child;
                depths[node->right_child] = d + 1;
                sp++;
            }
        }
    }
    free(stack); free(depths);
    return max_d;
}

/* ================================================================== */
/* Protocol Pruning -- The Core Compression Algorithm                  */
/* ================================================================== */

size_t comp_proto_prune_low_ic(compressed_protocol_t *cp,
                               const double *ic_distribution,
                               double ic_threshold, double eps) {
    /* Braverman's compression algorithm:
     * Traverse protocol tree. For each node whose information content
     * is below ic_threshold, replace the subtree with a leaf whose
     * value is the maximum-likelihood output given the input distribution.
     *
     * This is a simplified version of the rejection-sampling-based
     * compression. The full algorithm uses correlated sampling to
     * decide when to prune.
     *
     * Returns: number of nodes pruned (replaced by leaves).
     */
    if (!cp || !ic_distribution) return 0;
    size_t pruned = 0;

    for (size_t i = 0; i < cp->num_nodes; i++) {
        if (cp->nodes[i].speaker >= 0 && !cp->nodes[i].compressed) {
            if (ic_distribution[i] < ic_threshold) {
                /* Prune: make this node a leaf with majority output 0 */
                cp->nodes[i].speaker = -1;
                cp->nodes[i].output = 0;
                cp->nodes[i].compressed = true;
                cp->nodes[i].left_child = SIZE_MAX;
                cp->nodes[i].right_child = SIZE_MAX;
                pruned++;
                cp->ic_saved += ic_distribution[i];
            }
        }
    }
    return pruned;
}

double comp_proto_expected_cc(const compressed_protocol_t *cp,
                              const joint_distribution_t *joint) {
    /* Estimate expected communication under input distribution.
     * For each input pair (x,y) ~ joint, trace the compressed protocol
     * tree and measure the depth reached. */
    if (!cp || !joint) return 0.0;
    /* Simplified: use uniform depth estimate */
    size_t d = comp_proto_depth(cp);
    return (double)d;
}

double comp_proto_statistical_distance(const compressed_protocol_t *cp,
                                       const uint8_t *original,
                                       const joint_distribution_t *joint,
                                       size_t n_samples) {
    /* Monte Carlo estimate of statistical distance between compressed
     * and original protocol on random inputs from the distribution. */
    if (!cp || !original || !joint || n_samples == 0) return 0.0;

    size_t errors = 0;
    for (size_t s = 0; s < n_samples; s++) {
        size_t x, y;
        joint_dist_sample(joint, &x, &y);

        /* Simulate compressed protocol to get output */
        size_t node_idx = 0;
        int out = -1;
        while (node_idx < cp->num_nodes) {
            comp_proto_node_t *node = &cp->nodes[node_idx];
            if (node->speaker < 0) { out = node->output; break; }
            /* Simplified: use a deterministic strategy (bit 0 for Alice, bit 0 for Bob) */
            uint8_t bit = 0;
            if (node->speaker == 0) bit = (uint8_t)(x & 1);
            else bit = (uint8_t)(y & 1);
            node_idx = bit ? node->right_child : node->left_child;
        }

        uint8_t orig = original[x * joint->ncols + y];
        if ((int)orig != out) errors++;
    }
    return (double)errors / (double)n_samples;
}

/* ================================================================== */
/* Rejection Sampling for Interactive Compression                      */
/* ================================================================== */

rejection_sampler_t *rej_sampler_create(size_t max_rounds, double info_budget) {
    rejection_sampler_t *rs = calloc(1, sizeof(rejection_sampler_t));
    if (!rs) return NULL;
    rs->max_rounds = max_rounds;
    rs->total_info_budget = info_budget;
    rs->info_spent = 0.0;
    return rs;
}

void rej_sampler_destroy(rejection_sampler_t *rs) { free(rs); }

bool rej_sampler_try_round(rejection_sampler_t *rs,
                           double candidate_info_content,
                           double random_draw) {
    /* Accept a candidate message with probability proportional to
     * exp(-candidate_info_content). Higher information content means
     * lower acceptance probability -- this limits total info revealed. */
    if (!rs) return false;
    rs->samples_generated++;

    if (rs->info_spent + candidate_info_content > rs->total_info_budget) {
        /* Budget exceeded: accept with very low probability */
        double p_accept = 0.01;
        if (random_draw < p_accept) {
            rs->samples_accepted++;
            rs->info_spent += candidate_info_content;
            if (rs->samples_accepted > 0)
                rs->acceptance_rate = (double)rs->samples_accepted
                    / (double)rs->samples_generated;
            return true;
        }
        return false;
    }

    double p_accept = 1.0 / (1.0 + candidate_info_content);
    if (random_draw < p_accept) {
        rs->samples_accepted++;
        rs->info_spent += candidate_info_content;
        rs->round++;
        if (rs->samples_accepted > 0)
            rs->acceptance_rate = (double)rs->samples_accepted
                / (double)rs->samples_generated;
        return true;
    }
    return false;
}

void rej_sampler_reset(rejection_sampler_t *rs) {
    if (!rs) return;
    rs->round = 0;
    rs->samples_generated = 0;
    rs->samples_accepted = 0;
    rs->acceptance_rate = 0.0;
    rs->info_spent = 0.0;
}

bool rej_sampler_budget_exceeded(const rejection_sampler_t *rs) {
    if (!rs) return true;
    return rs->info_spent >= rs->total_info_budget || rs->round >= rs->max_rounds;
}

double rej_sampler_remaining_budget(const rejection_sampler_t *rs) {
    if (!rs) return 0.0;
    return rs->total_info_budget - rs->info_spent;
}

/* ================================================================== */
/* Correlated Sampling (Holenstein 2007)                                */
/* ================================================================== */

correlated_sampler_t *corr_sampler_create(const double *p, const double *q,
                                           size_t n) {
    if (!p || !q || n == 0) return NULL;
    correlated_sampler_t *cs = calloc(1, sizeof(correlated_sampler_t));
    if (!cs) return NULL;
    cs->dist_p = malloc(n * sizeof(double));
    cs->dist_q = malloc(n * sizeof(double));
    if (!cs->dist_p || !cs->dist_q) {
        corr_sampler_destroy(cs); return NULL;
    }
    memcpy(cs->dist_p, p, n * sizeof(double));
    memcpy(cs->dist_q, q, n * sizeof(double));
    cs->domain_size = n;

    /* Compute total variation distance */
    cs->tv_distance = 0.0;
    for (size_t i = 0; i < n; i++)
        cs->tv_distance += fabs(p[i] - q[i]);
    cs->tv_distance *= 0.5;
    return cs;
}

void corr_sampler_destroy(correlated_sampler_t *cs) {
    if (cs) { free(cs->dist_p); free(cs->dist_q); free(cs); }
}

void corr_sampler_sample(const correlated_sampler_t *cs,
                         size_t *x, size_t *y) {
    /* Holenstein's correlated sampling:
     * 1. Generate sample x from P.
     * 2. With probability min(1, Q(x)/P(x)), set y = x (agreement).
     * 3. Otherwise, sample y from Q conditioned on y != x.
     * Pr[x != y] = D_TV(P, Q), which is optimal.
     *
     * Simplified implementation using rejection sampling. */
    if (!cs || !x || !y) return;
    size_t n = cs->domain_size;

    /* Sample x from P */
    double r1 = (double)rand() / ((double)RAND_MAX + 1.0);
    double cum = 0.0;
    *x = 0;
    for (size_t i = 0; i < n; i++) {
        cum += cs->dist_p[i];
        if (r1 < cum) { *x = i; break; }
    }

    /* Agreement check */
    double px = cs->dist_p[*x];
    double qx = cs->dist_q[*x];
    double agree_prob = (px > 1e-15) ? (qx / px) : 0.0;
    if (agree_prob > 1.0) agree_prob = 1.0;

    double r2 = (double)rand() / ((double)RAND_MAX + 1.0);
    if (r2 < agree_prob) {
        *y = *x;
        return;
    }

    /* Sample y from Q conditioned on y != x (rejection) */
    for (int tries = 0; tries < 1000; tries++) {
        double r3 = (double)rand() / ((double)RAND_MAX + 1.0);
        cum = 0.0;
        for (size_t i = 0; i < n; i++) {
            cum += cs->dist_q[i];
            if (r3 < cum) { *y = i; break; }
        }
        if (*y != *x) return;
        /* Try again if we got x (unlikely unless Q(x) is large) */
        if (1.0 - qx < 1e-10) break; /* Can't avoid x */
    }
}

double corr_sampler_disagreement_prob(const correlated_sampler_t *cs) {
    if (!cs) return 0.0;
    return cs->tv_distance;
}

size_t corr_sampling_simulate(const double *alice_cond,
                              const double *bob_cond,
                              size_t domain_size,
                              double budget) {
    /* Simulate interactive compression using correlated sampling.
     * Alice and Bob each have a distribution over the transcript.
     * Using Holenstein's correlated sampling, they can agree on a
     * transcript with communication proportional to the
     * "correlated randomness complexity" ~ log(1/D_TV).
     *
     * Returns: number of bits communicated to simulate one round. */
    if (!alice_cond || !bob_cond || domain_size == 0) return 0;

    /* Compute total variation distance between Alice and Bob's
     * conditional transcript distributions */
    double tv = 0.0;
    for (size_t i = 0; i < domain_size; i++)
        tv += fabs(alice_cond[i] - bob_cond[i]);
    tv *= 0.5;

    /* Communication bound: O(log(1/tv)) */
    if (tv < 1e-15) return 1;
    double bits = ceil(log2(1.0 / tv));
    if (bits > budget) bits = budget;
    return (size_t)bits;
}

/* ================================================================== */
/* One-Way and Small-Model Compression Bounds                          */
/* ================================================================== */

size_t one_way_compression_bound(const double *message_dist,
                                  size_t msg_alphabet_size,
                                  const joint_distribution_t *joint,
                                  double eps) {
    /* For one-way communication (Alice -> Bob), the message M has
     * distribution P(M|X). The information cost is I(M; X).
     *
     * By Shannon's source coding theorem, M can be compressed to
     * approximately H(M) bits. The information cost lower bounds
     * this: I(M; X) <= H(M).
     *
     * Compressed length: H(M) + log(1/eps) bits. */
    if (!message_dist || msg_alphabet_size == 0) return 0;
    double H = 0.0;
    for (size_t i = 0; i < msg_alphabet_size; i++)
        if (message_dist[i] > 1e-15)
            H -= message_dist[i] * log2(message_dist[i]);
    if (eps <= 0.0) eps = 0.01;
    size_t overhead = (size_t)ceil(log2(1.0 / eps));
    return (size_t)ceil(H) + overhead;
}

size_t sm_compression_bound(double ic_alice, double ic_bob, double eps) {
    /* Simultaneous Message model: both parties send one message to referee.
     * IC_SM = I(M_A; X) + I(M_B; Y).
     * Each message can be compressed independently.
     * Total: IC_SM + O(log 1/eps). */
    if (eps <= 0.0) eps = 0.01;
    size_t overhead = (size_t)ceil(2.0 * log2(1.0 / eps));
    return (size_t)ceil(ic_alice + ic_bob) + overhead;
}

size_t multi_round_compression_bound(double ic, size_t num_rounds, double eps) {
    /* For r-round protocols, compression overhead is O(r log IC + r log 1/eps).
     * This is the Braverman-Garg (2014) round-dependent bound:
     *   CC_compressed <= IC + O(r * (log IC + log 1/eps)) */
    if (eps <= 0.0) eps = 0.01;
    double log_ic = (ic > 1.0) ? log2(ic) : 1.0;
    double overhead = (double)num_rounds * (log_ic + log2(1.0 / eps));
    return (size_t)ceil(ic + 2.0 * overhead);
}