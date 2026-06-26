/**
 * @file info_protocols.h
 * @brief Protocol Structures for Information Complexity Analysis
 *
 * Reference: Kushilevitz & Nisan (1997); Braverman (2012).
 *
 * Defines protocol representations used for information cost
 * computation: deterministic trees, randomized protocol DAGs,
 * and the transcript generation model.
 *
 * Knowledge Coverage: L1 (Definitions), L2 (Core Concepts), L3 (Structures)
 */

#ifndef INFO_PROTOCOLS_H
#define INFO_PROTOCOLS_H

#include "info_complexity.h"
#include "info_distributions.h"
#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct ic_proto_node {
    int type;
    int output;
    size_t child0;
    size_t child1;
    size_t parent;
    size_t depth;
} ic_proto_node_t;

typedef struct {
    ic_proto_node_t *nodes;
    size_t num_nodes;
    size_t capacity;
    size_t root_idx;
    size_t max_depth;
    size_t num_leaves;
} ic_det_protocol_t;

ic_det_protocol_t *ic_det_proto_create(size_t capacity);
void ic_det_proto_destroy(ic_det_protocol_t *dp);
size_t ic_det_proto_add_leaf(ic_det_protocol_t *dp, int output);
size_t ic_det_proto_add_alice_node(ic_det_protocol_t *dp, size_t child0, size_t child1);
size_t ic_det_proto_add_bob_node(ic_det_protocol_t *dp, size_t child0, size_t child1);
void ic_det_proto_set_root(ic_det_protocol_t *dp, size_t root_idx);
size_t ic_det_proto_depth(const ic_det_protocol_t *dp);

int ic_det_proto_evaluate(const ic_det_protocol_t *dp,
                           size_t x, size_t y,
                           const uint8_t *alice_bits,
                           const uint8_t *bob_bits,
                           cc_transcript_t *transcript);

ic_det_protocol_t *ic_det_proto_from_matrix(const uint8_t *mat,
                                              size_t nrows, size_t ncols);

double ic_det_proto_exact_ic(const ic_det_protocol_t *dp,
                              const joint_distribution_t *jd,
                              size_t xs, size_t ys);

double ic_det_proto_transcript_entropy(const ic_det_protocol_t *dp,
                                        const joint_distribution_t *jd,
                                        size_t xs, size_t ys);

typedef struct {
    size_t *rows;
    size_t *cols;
    size_t num_rows;
    size_t num_cols;
    uint8_t value;
    double measure;
} ic_rectangle_t;

ic_rectangle_t *ic_rect_create(size_t max_rows, size_t max_cols, uint8_t value);
void ic_rect_destroy(ic_rectangle_t *rect);
bool ic_rect_contains(const ic_rectangle_t *rect, size_t x, size_t y);
void ic_rect_add_row(ic_rectangle_t *rect, size_t row);
void ic_rect_add_col(ic_rectangle_t *rect, size_t col);
double ic_rect_compute_measure(const ic_rectangle_t *rect, const joint_distribution_t *jd);
bool ic_rect_is_monochromatic(const ic_rectangle_t *rect, const uint8_t *matrix, size_t nrows, size_t ncols);

typedef struct {
    ic_rectangle_t **rects;
    size_t num_rects;
    size_t capacity;
} ic_rectangle_partition_t;

ic_rectangle_partition_t *ic_rect_part_create(size_t capacity);
void ic_rect_part_destroy(ic_rectangle_partition_t *rp);
void ic_rect_part_add(ic_rectangle_partition_t *rp, ic_rectangle_t *rect);
ic_rectangle_partition_t *ic_rect_part_from_protocol(const ic_det_protocol_t *dp, const uint8_t *matrix, size_t nrows, size_t ncols);
double ic_rect_part_entropy(const ic_rectangle_partition_t *rp, const joint_distribution_t *jd);

typedef struct {
    ic_det_protocol_t **protocols;
    double *probs;
    size_t num_protocols;
    double error;
} ic_rand_protocol_t;

ic_rand_protocol_t *ic_rand_proto_create(size_t num_protocols);
void ic_rand_proto_destroy(ic_rand_protocol_t *rp);
void ic_rand_proto_set(ic_rand_protocol_t *rp, size_t idx, ic_det_protocol_t *proto, double prob);
int ic_rand_proto_evaluate(const ic_rand_protocol_t *rp, size_t x, size_t y, cc_transcript_t *transcript);
double ic_rand_proto_estimate_error(const ic_rand_protocol_t *rp, size_t nrows, size_t ncols, size_t n_trials);
double ic_rand_proto_ic(const ic_rand_protocol_t *rp, const joint_distribution_t *jd, size_t xs, size_t ys);

ic_det_protocol_t *ic_proto_build_eq(size_t n);
ic_det_protocol_t *ic_proto_build_disj(size_t n);
ic_det_protocol_t *ic_proto_build_ip(size_t n);
ic_det_protocol_t *ic_proto_build_gt(size_t n);
ic_rand_protocol_t *ic_proto_build_eq_randomized(size_t n, double eps);
cc_transcript_t *ic_proto_simulate(const ic_det_protocol_t *dp, size_t x, size_t y, const uint8_t *alice_strategy, const uint8_t *bob_strategy);

#ifdef __cplusplus
}
#endif

#endif /* INFO_PROTOCOLS_H */
