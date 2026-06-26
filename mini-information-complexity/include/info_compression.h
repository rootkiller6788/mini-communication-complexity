/**
 * @file info_compression.h
 * @brief Protocol Compression via Information Cost
 *
 * Reference: Braverman (2012). Interactive Information Complexity.
 *            Braverman & Garg (2014). Public vs Private Coin.
 */

#ifndef INFO_COMPRESSION_H
#define INFO_COMPRESSION_H

#include "info_complexity.h"
#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct comp_proto_node_t {
    int speaker;
    int output;
    size_t left_child;
    size_t right_child;
    bool compressed;
} comp_proto_node_t;

typedef struct {
    comp_proto_node_t *nodes;
    size_t num_nodes;
    size_t capacity;
    size_t original_depth;
    size_t compressed_depth;
    double info_cost;
    double ic_saved;
} compressed_protocol_t;

compressed_protocol_t *comp_proto_create(size_t capacity);
void comp_proto_destroy(compressed_protocol_t *cp);
size_t comp_proto_add_leaf(compressed_protocol_t *cp, int output);
size_t comp_proto_add_internal(compressed_protocol_t *cp, int speaker, size_t left_idx, size_t right_idx);
size_t comp_proto_depth(const compressed_protocol_t *cp);
size_t comp_proto_prune_low_ic(compressed_protocol_t *cp, const double *ic_distribution, double ic_threshold, double eps);
double comp_proto_expected_cc(const compressed_protocol_t *cp, const joint_distribution_t *joint);
double comp_proto_statistical_distance(const compressed_protocol_t *cp, const uint8_t *original, const joint_distribution_t *joint, size_t n_samples);

typedef struct {
    size_t round;
    size_t max_rounds;
    double acceptance_rate;
    size_t samples_generated;
    size_t samples_accepted;
    double total_info_budget;
    double info_spent;
} rejection_sampler_t;

rejection_sampler_t *rej_sampler_create(size_t max_rounds, double info_budget);
void rej_sampler_destroy(rejection_sampler_t *rs);
bool rej_sampler_try_round(rejection_sampler_t *rs, double candidate_info_content, double random_draw);
void rej_sampler_reset(rejection_sampler_t *rs);
bool rej_sampler_budget_exceeded(const rejection_sampler_t *rs);
double rej_sampler_remaining_budget(const rejection_sampler_t *rs);

typedef struct {
    double *dist_p;
    double *dist_q;
    size_t domain_size;
    double tv_distance;
} correlated_sampler_t;

correlated_sampler_t *corr_sampler_create(const double *p, const double *q, size_t n);
void corr_sampler_destroy(correlated_sampler_t *cs);
void corr_sampler_sample(const correlated_sampler_t *cs, size_t *x, size_t *y);
double corr_sampler_disagreement_prob(const correlated_sampler_t *cs);
size_t corr_sampling_simulate(const double *alice_cond, const double *bob_cond, size_t domain_size, double budget);

size_t one_way_compression_bound(const double *message_dist, size_t msg_alphabet_size, const joint_distribution_t *joint, double eps);
size_t sm_compression_bound(double ic_alice, double ic_bob, double eps);
size_t multi_round_compression_bound(double ic, size_t num_rounds, double eps);

#ifdef __cplusplus
}
#endif

#endif /* INFO_COMPRESSION_H */
