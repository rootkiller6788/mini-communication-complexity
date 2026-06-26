/**
 * @file protocol_partition.h
 * @brief Communication Protocol Trees and Rectangle Partitions
 *
 * Reference: Yao (1979), Kushilevitz & Nisan (1997), Chapter 2.
 *
 * A deterministic communication protocol for f: X x Y -> {0,1}
 * is a binary tree where each internal node is labeled by a player
 * and each leaf is labeled with an output value.
 *
 * Every protocol induces a partition of the communication matrix
 * into monochromatic rectangles. D(f) = ceil(log2(C^P(f))) where
 * C^P(f) is the minimum number of monochromatic rectangles in
 * a partition of M_f.
 */

#ifndef PROTOCOL_PARTITION_H
#define PROTOCOL_PARTITION_H

#include "rank_bounds.h"
#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================== *
 *  Rectangle Data Structures (L1, L3)
 * ================================================================== */

/**
 * @brief A combinatorial rectangle R = A x B subset of X x Y.
 * A monochromatic rectangle has all entries equal.
 */
typedef struct {
    size_t nrows, ncols;
    size_t *row_indices;
    size_t n_rows;
    size_t *col_indices;
    size_t n_cols;
    int value;
} rectangle_t;

rectangle_t *rectangle_create(size_t max_rows, size_t max_cols);
void rectangle_destroy(rectangle_t *rect);
bool rectangle_is_monochromatic(const rectangle_t *rect,
                                const pm1_matrix_t *mat);
bool rectangle_is_combinatorial(const rectangle_t *rect);

/**
 * @brief A rectangle cover (partition) of the communication matrix.
 * A partition is a set of disjoint monochromatic rectangles covering M_f.
 */
typedef struct {
    rectangle_t **rectangles;
    size_t n_rectangles;
    size_t capacity;
    size_t matrix_nrows, matrix_ncols;
} rectangle_cover_t;

rectangle_cover_t *rectangle_cover_create(size_t nrows, size_t ncols,
                                           size_t capacity);
void rectangle_cover_destroy(rectangle_cover_t *cover);
bool rectangle_cover_add(rectangle_cover_t *cover, const rectangle_t *rect);
bool rectangle_cover_is_valid(const rectangle_cover_t *cover,
                               const pm1_matrix_t *mat);
bool rectangle_cover_is_partition(const rectangle_cover_t *cover,
                                   const pm1_matrix_t *mat);

/* ================================================================== *
 *  Protocol Tree Data Structures (L1, L3)
 * ================================================================== */

typedef enum {
    PLAYER_ALICE = 0,
    PLAYER_BOB   = 1,
    PLAYER_LEAF  = 2
} player_t;

/**
 * @brief A node in the protocol tree.
 * Internal: player sends bit based on their input.
 * Leaf: output value (0 or 1).
 */
typedef struct protocol_node_t {
    player_t player;
    size_t input_bit;
    int output_value;
    struct protocol_node_t *left;
    struct protocol_node_t *right;
    size_t node_id;
} protocol_node_t;

protocol_node_t *protocol_node_create_leaf(int value);
protocol_node_t *protocol_node_create_internal(player_t player,
                                                size_t input_bit);
void protocol_node_destroy(protocol_node_t *node);
size_t protocol_node_count(const protocol_node_t *node);
size_t protocol_depth(const protocol_node_t *node);

/**
 * @brief A complete protocol tree.
 */
typedef struct {
    protocol_node_t *root;
    size_t nrows, ncols;
    size_t depth;
    size_t n_leaves;
} protocol_tree_t;

protocol_tree_t *protocol_tree_create(size_t nrows, size_t ncols);
void protocol_tree_destroy(protocol_tree_t *tree);

/* ================================================================== *
 *  Protocol <-> Rectangle Partition (L4)
 * ================================================================== */

rectangle_cover_t *protocol_to_partition(const protocol_tree_t *tree,
                                          const pm1_matrix_t *mat);
protocol_tree_t *partition_to_protocol(const rectangle_cover_t *cover);
size_t rectangle_cover_cc_bound(const rectangle_cover_t *cover);

/* ================================================================== *
 *  Explicit Protocol Construction (L2, L5)
 * ================================================================== */

protocol_tree_t *protocol_eq_build(size_t n);
protocol_tree_t *protocol_gt_build(size_t n);
protocol_tree_t *protocol_ip_build(size_t n);
int protocol_simulate(const protocol_tree_t *tree,
                      const uint8_t *x, const uint8_t *y);
bool protocol_verify(const protocol_tree_t *tree,
                     const pm1_matrix_t *mat);
void protocol_print(const protocol_tree_t *tree);

/* ================================================================== *
 *  Rectangle Covering Number Lower Bounds (L4)
 * ================================================================== */

size_t rectangle_cover_lower_bound(const pm1_matrix_t *mat);
rectangle_cover_t *rectangle_cover_greedy(const pm1_matrix_t *mat);
double fractional_cover_lower_bound(const pm1_matrix_t *mat);

#ifdef __cplusplus
}
#endif

#endif /* PROTOCOL_PARTITION_H */
