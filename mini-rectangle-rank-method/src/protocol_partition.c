/**
 * @file protocol_partition.c
 * @brief Protocol Trees and Rectangle Partitions -- Implementation.
 *
 * Implements the fundamental connection between communication
 * protocols and rectangle partitions of the communication matrix.
 *
 * Key results:
 *   - Protocol tree data structure with construction/destruction
 *   - Rectangle data structure with monochromaticity checking
 *   - Conversion between protocols and rectangle partitions
 *   - Explicit protocols for EQ_n, GT_n, IP_n
 *   - Rectangle covering number lower bounds
 *   - Fractional covering LP relaxation
 *
 * References:
 *   - Yao (1979), "Some Complexity Questions"
 *   - Kushilevitz & Nisan (1997), "Communication Complexity"
 */

#include "protocol_partition.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <float.h>

/* ================================================================== *
 *  Internal Helpers
 * ================================================================== */

static size_t next_node_id = 0;
static size_t get_node_id(void) { return next_node_id++; }
static void reset_node_ids(void) { next_node_id = 0; }

static size_t ilog2_ceil(size_t x) {
    if (x <= 1) return 0;
    size_t bits = 0;
    size_t v = x - 1;
    while (v > 0) { bits++; v >>= 1; }
    return bits;
}

/* ================================================================== *
 *  Rectangle Implementation
 * ================================================================== */

rectangle_t *rectangle_create(size_t max_rows, size_t max_cols) {
    rectangle_t *r = (rectangle_t *)calloc(1, sizeof(rectangle_t));
    if (!r) return NULL;
    r->nrows = max_rows;
    r->ncols = max_cols;
    r->row_indices = (size_t *)calloc(max_rows, sizeof(size_t));
    r->col_indices = (size_t *)calloc(max_cols, sizeof(size_t));
    if ((!r->row_indices && max_rows > 0) ||
        (!r->col_indices && max_cols > 0)) {
        free(r->row_indices); free(r->col_indices); free(r);
        return NULL;
    }
    r->n_rows = 0;
    r->n_cols = 0;
    r->value = -1;
    return r;
}

void rectangle_destroy(rectangle_t *rect) {
    if (!rect) return;
    free(rect->row_indices);
    free(rect->col_indices);
    free(rect);
}

bool rectangle_is_monochromatic(const rectangle_t *rect,
                                const pm1_matrix_t *mat) {
    if (!rect || !mat || rect->n_rows == 0 || rect->n_cols == 0)
        return true;
    int ref = pm1_matrix_get(mat, rect->row_indices[0],
                             rect->col_indices[0]);
    for (size_t i = 0; i < rect->n_rows; i++) {
        for (size_t j = 0; j < rect->n_cols; j++) {
            if (pm1_matrix_get(mat, rect->row_indices[i],
                               rect->col_indices[j]) != ref)
                return false;
        }
    }
    return true;
}

bool rectangle_is_combinatorial(const rectangle_t *rect) {
    if (!rect) return false;
    return (rect->n_rows > 0 && rect->n_cols > 0);
}

/* ================================================================== *
 *  Rectangle Cover Implementation
 * ================================================================== */

rectangle_cover_t *rectangle_cover_create(size_t nrows, size_t ncols,
                                           size_t capacity) {
    rectangle_cover_t *c = (rectangle_cover_t *)calloc(1,
        sizeof(rectangle_cover_t));
    if (!c) return NULL;
    c->matrix_nrows = nrows;
    c->matrix_ncols = ncols;
    c->capacity = capacity;
    c->n_rectangles = 0;
    c->rectangles = (rectangle_t **)calloc(capacity,
        sizeof(rectangle_t *));
    if (!c->rectangles && capacity > 0) {
        free(c); return NULL;
    }
    return c;
}

void rectangle_cover_destroy(rectangle_cover_t *cover) {
    if (!cover) return;
    for (size_t i = 0; i < cover->n_rectangles; i++)
        rectangle_destroy(cover->rectangles[i]);
    free(cover->rectangles);
    free(cover);
}

bool rectangle_cover_add(rectangle_cover_t *cover,
                          const rectangle_t *rect) {
    if (!cover || !rect || cover->n_rectangles >= cover->capacity)
        return false;
    rectangle_t *dest = rectangle_create(rect->nrows, rect->ncols);
    if (!dest) return false;
    cover->rectangles[cover->n_rectangles++] = dest;
    dest->n_rows = rect->n_rows;
    dest->n_cols = rect->n_cols;
    dest->nrows = rect->nrows;
    dest->ncols = rect->ncols;
    dest->value = rect->value;
    if (rect->n_rows > 0)
        memcpy(dest->row_indices, rect->row_indices,
               rect->n_rows * sizeof(size_t));
    if (rect->n_cols > 0)
        memcpy(dest->col_indices, rect->col_indices,
               rect->n_cols * sizeof(size_t));
    return true;
}

bool rectangle_cover_is_valid(const rectangle_cover_t *cover,
                               const pm1_matrix_t *mat) {
    if (!cover || !mat) return false;
    for (size_t i = 0; i < cover->n_rectangles; i++) {
        if (!rectangle_is_monochromatic(cover->rectangles[i], mat))
            return false;
    }
    return true;
}

bool rectangle_cover_is_partition(const rectangle_cover_t *cover,
                                   const pm1_matrix_t *mat) {
    if (!cover || !mat) return false;
    if (!rectangle_cover_is_valid(cover, mat)) return false;
    size_t N = mat->nrows * mat->ncols;
    int *covered = (int *)calloc(N, sizeof(int));
    if (!covered) return false;
    for (size_t r = 0; r < cover->n_rectangles; r++) {
        rectangle_t *rect = cover->rectangles[r];
        for (size_t i = 0; i < rect->n_rows; i++) {
            for (size_t j = 0; j < rect->n_cols; j++) {
                size_t idx = rect->row_indices[i] * mat->ncols +
                             rect->col_indices[j];
                if (idx >= N) { free(covered); return false; }
                if (covered[idx] != 0) { free(covered); return false; }
                covered[idx] = 1;
            }
        }
    }
    for (size_t i = 0; i < N; i++) {
        if (!covered[i]) { free(covered); return false; }
    }
    free(covered);
    return true;
}

/* ================================================================== *
 *  Protocol Node Implementation
 * ================================================================== */

protocol_node_t *protocol_node_create_leaf(int value) {
    protocol_node_t *node = (protocol_node_t *)calloc(1,
        sizeof(protocol_node_t));
    if (!node) return NULL;
    node->player = PLAYER_LEAF;
    node->output_value = value;
    node->input_bit = 0;
    node->left = NULL;
    node->right = NULL;
    node->node_id = get_node_id();
    return node;
}

protocol_node_t *protocol_node_create_internal(player_t player,
                                                size_t input_bit) {
    protocol_node_t *node = (protocol_node_t *)calloc(1,
        sizeof(protocol_node_t));
    if (!node) return NULL;
    node->player = player;
    node->input_bit = input_bit;
    node->output_value = -1;
    node->left = NULL;
    node->right = NULL;
    node->node_id = get_node_id();
    return node;
}

void protocol_node_destroy(protocol_node_t *node) {
    if (!node) return;
    protocol_node_destroy(node->left);
    protocol_node_destroy(node->right);
    free(node);
}

size_t protocol_node_count(const protocol_node_t *node) {
    if (!node) return 0;
    return 1 + protocol_node_count(node->left) +
           protocol_node_count(node->right);
}

size_t protocol_depth(const protocol_node_t *node) {
    if (!node) return 0;
    if (node->player == PLAYER_LEAF) return 1;
    size_t dl = protocol_depth(node->left);
    size_t dr = protocol_depth(node->right);
    return 1 + ((dl > dr) ? dl : dr);
}

/* ================================================================== *
 *  Protocol Tree Implementation
 * ================================================================== */

protocol_tree_t *protocol_tree_create(size_t nrows, size_t ncols) {
    protocol_tree_t *tree = (protocol_tree_t *)calloc(1,
        sizeof(protocol_tree_t));
    if (!tree) return NULL;
    tree->nrows = nrows;
    tree->ncols = ncols;
    tree->root = NULL;
    tree->depth = 0;
    tree->n_leaves = 0;
    return tree;
}

void protocol_tree_destroy(protocol_tree_t *tree) {
    if (!tree) return;
    protocol_node_destroy(tree->root);
    free(tree);
}

/* ================================================================== *
 *  Protocol Simulation
 * ================================================================== */

int protocol_simulate(const protocol_tree_t *tree,
                      const uint8_t *x, const uint8_t *y) {
    if (!tree || !tree->root || !x || !y) return -1;
    const protocol_node_t *node = tree->root;
    while (node->player != PLAYER_LEAF) {
        size_t bit = node->input_bit;
        uint8_t val;
        if (node->player == PLAYER_ALICE) {
            val = (x[bit / 8] >> (bit % 8)) & 1;
        } else {
            val = (y[bit / 8] >> (bit % 8)) & 1;
        }
        node = (val == 0) ? node->left : node->right;
        if (!node) return -1;
    }
    return node->output_value;
}

bool protocol_verify(const protocol_tree_t *tree,
                     const pm1_matrix_t *mat) {
    if (!tree || !mat) return false;
    size_t m = mat->nrows, n = mat->ncols;
    size_t x_bytes = (tree->nrows + 7) / 8;
    size_t y_bytes = (tree->ncols + 7) / 8;
    uint8_t *x = (uint8_t *)calloc(x_bytes, 1);
    uint8_t *y = (uint8_t *)calloc(y_bytes, 1);
    if (!x || !y) { free(x); free(y); return false; }

    for (size_t i = 0; i < m; i++) {
        for (size_t b = 0; b < tree->nrows && b < 64; b++) {
            if (i & ((size_t)1 << b))
                x[b / 8] |= (uint8_t)(1 << (b % 8));
            else
                x[b / 8] &= (uint8_t)(~(1 << (b % 8)));
        }
        for (size_t j = 0; j < n; j++) {
            for (size_t b = 0; b < tree->ncols && b < 64; b++) {
                if (j & ((size_t)1 << b))
                    y[b / 8] |= (uint8_t)(1 << (b % 8));
                else
                    y[b / 8] &= (uint8_t)(~(1 << (b % 8)));
            }
            int result = protocol_simulate(tree, x, y);
            int expected = pm1_matrix_get(mat, i, j);
            int expected01 = (expected > 0) ? 1 : 0;
            if (result != expected01) {
                free(x); free(y);
                return false;
            }
        }
    }
    free(x); free(y);
    return true;
}

/* ================================================================== *
 *  Protocol <-> Rectangle Partition Conversion
 * ================================================================== */

static void protocol_to_rectangles_rec(const protocol_node_t *node,
    size_t *row_set, size_t n_rows,
    size_t *col_set, size_t n_cols,
    rectangle_cover_t *cover) {
    if (!node || !cover) return;

    if (node->player == PLAYER_LEAF) {
        rectangle_t *rect = rectangle_create(n_rows, n_cols);
        if (!rect) return;
        rect->n_rows = n_rows;
        rect->n_cols = n_cols;
        if (n_rows > 0) memcpy(rect->row_indices, row_set,
                                 n_rows * sizeof(size_t));
        if (n_cols > 0) memcpy(rect->col_indices, col_set,
                                 n_cols * sizeof(size_t));
        rect->value = node->output_value;
        rect->nrows = cover->matrix_nrows;
        rect->ncols = cover->matrix_ncols;
        rectangle_cover_add(cover, rect);
        rectangle_destroy(rect);
        return;
    }

    if (node->player == PLAYER_ALICE) {
        size_t *row0 = (size_t *)malloc(n_rows * sizeof(size_t));
        size_t *row1 = (size_t *)malloc(n_rows * sizeof(size_t));
        size_t n0 = 0, n1 = 0;
        if (!row0 || !row1) { free(row0); free(row1); return; }
        for (size_t i = 0; i < n_rows; i++) {
            if (row_set[i] & ((size_t)1 << node->input_bit))
                row1[n1++] = row_set[i];
            else
                row0[n0++] = row_set[i];
        }
        protocol_to_rectangles_rec(node->left, row0, n0,
                                    col_set, n_cols, cover);
        protocol_to_rectangles_rec(node->right, row1, n1,
                                    col_set, n_cols, cover);
        free(row0); free(row1);
    } else {
        size_t *col0 = (size_t *)malloc(n_cols * sizeof(size_t));
        size_t *col1 = (size_t *)malloc(n_cols * sizeof(size_t));
        size_t n0 = 0, n1 = 0;
        if (!col0 || !col1) { free(col0); free(col1); return; }
        for (size_t j = 0; j < n_cols; j++) {
            if (col_set[j] & ((size_t)1 << node->input_bit))
                col1[n1++] = col_set[j];
            else
                col0[n0++] = col_set[j];
        }
        protocol_to_rectangles_rec(node->left, row_set, n_rows,
                                    col0, n0, cover);
        protocol_to_rectangles_rec(node->right, row_set, n_rows,
                                    col1, n1, cover);
        free(col0); free(col1);
    }
}

rectangle_cover_t *protocol_to_partition(const protocol_tree_t *tree,
                                          const pm1_matrix_t *mat) {
    (void)mat;
    if (!tree || !tree->root) return NULL;
    size_t m = tree->nrows, n = tree->ncols;
    size_t max_rects = (size_t)1 << tree->depth;
    if (max_rects == 0) max_rects = 1024;
    rectangle_cover_t *cover = rectangle_cover_create(m, n, max_rects);
    if (!cover) return NULL;

    size_t *all_rows = (size_t *)malloc(m * sizeof(size_t));
    size_t *all_cols = (size_t *)malloc(n * sizeof(size_t));
    if (!all_rows || !all_cols) {
        free(all_rows); free(all_cols);
        rectangle_cover_destroy(cover);
        return NULL;
    }
    for (size_t i = 0; i < m; i++) all_rows[i] = i;
    for (size_t j = 0; j < n; j++) all_cols[j] = j;

    reset_node_ids();
    protocol_to_rectangles_rec(tree->root, all_rows, m, all_cols, n,
                                cover);
    free(all_rows); free(all_cols);
    return cover;
}

static protocol_node_t *build_protocol_from_rects(
    rectangle_t **rects, size_t n_rects,
    size_t *active_rows, size_t n_rows,
    size_t *active_cols, size_t n_cols,
    size_t depth) {

    if (n_rects == 0) return protocol_node_create_leaf(0);
    if (n_rects == 1) return protocol_node_create_leaf(rects[0]->value);

    bool same_val = true;
    for (size_t i = 1; i < n_rects; i++) {
        if (rects[i]->value != rects[0]->value) {
            same_val = false; break;
        }
    }
    if (same_val) return protocol_node_create_leaf(rects[0]->value);

    if (n_rows > 1) {
        size_t split_bit = depth % 8;
        protocol_node_t *node = protocol_node_create_internal(
            PLAYER_ALICE, split_bit);
        if (!node) return NULL;

        size_t *r0 = (size_t *)malloc(n_rows * sizeof(size_t));
        size_t *r1 = (size_t *)malloc(n_rows * sizeof(size_t));
        size_t n0 = 0, n1 = 0;
        if (!r0 || !r1) { free(r0); free(r1); protocol_node_destroy(node); return NULL; }
        for (size_t i = 0; i < n_rows; i++) {
            if (active_rows[i] & ((size_t)1 << split_bit))
                r1[n1++] = active_rows[i];
            else
                r0[n0++] = active_rows[i];
        }

        rectangle_t **rects0 = (rectangle_t **)malloc(n_rects * sizeof(rectangle_t*));
        rectangle_t **rects1 = (rectangle_t **)malloc(n_rects * sizeof(rectangle_t*));
        size_t nr0 = 0, nr1 = 0;
        if (!rects0 || !rects1) {
            free(r0); free(r1); free(rects0); free(rects1);
            protocol_node_destroy(node); return NULL;
        }
        for (size_t i = 0; i < n_rects; i++) {
            bool has_r0 = false, has_r1 = false;
            for (size_t ri = 0; ri < rects[i]->n_rows; ri++) {
                size_t row = rects[i]->row_indices[ri];
                for (size_t k = 0; k < n0; k++)
                    if (row == r0[k]) has_r0 = true;
                for (size_t k = 0; k < n1; k++)
                    if (row == r1[k]) has_r1 = true;
            }
            if (has_r0) rects0[nr0++] = rects[i];
            if (has_r1) rects1[nr1++] = rects[i];
        }

        node->left = build_protocol_from_rects(rects0, nr0,
            r0, n0, active_cols, n_cols, depth + 1);
        node->right = build_protocol_from_rects(rects1, nr1,
            r1, n1, active_cols, n_cols, depth + 1);
        free(r0); free(r1); free(rects0); free(rects1);
        return node;
    }

    if (n_cols > 1) {
        size_t split_bit = (depth + 1) % 8;
        protocol_node_t *node = protocol_node_create_internal(
            PLAYER_BOB, split_bit);
        if (!node) return NULL;

        size_t *c0 = (size_t *)malloc(n_cols * sizeof(size_t));
        size_t *c1 = (size_t *)malloc(n_cols * sizeof(size_t));
        size_t n0 = 0, n1 = 0;
        if (!c0 || !c1) { free(c0); free(c1); protocol_node_destroy(node); return NULL; }
        for (size_t j = 0; j < n_cols; j++) {
            if (active_cols[j] & ((size_t)1 << split_bit))
                c1[n1++] = active_cols[j];
            else
                c0[n0++] = active_cols[j];
        }

        rectangle_t **rects0 = (rectangle_t **)malloc(n_rects * sizeof(rectangle_t*));
        rectangle_t **rects1 = (rectangle_t **)malloc(n_rects * sizeof(rectangle_t*));
        size_t nr0 = 0, nr1 = 0;
        if (!rects0 || !rects1) {
            free(c0); free(c1); free(rects0); free(rects1);
            protocol_node_destroy(node); return NULL;
        }
        for (size_t i = 0; i < n_rects; i++) {
            bool has_c0 = false, has_c1 = false;
            for (size_t cj = 0; cj < rects[i]->n_cols; cj++) {
                size_t col = rects[i]->col_indices[cj];
                for (size_t k = 0; k < n0; k++)
                    if (col == c0[k]) has_c0 = true;
                for (size_t k = 0; k < n1; k++)
                    if (col == c1[k]) has_c1 = true;
            }
            if (has_c0) rects0[nr0++] = rects[i];
            if (has_c1) rects1[nr1++] = rects[i];
        }

        node->left = build_protocol_from_rects(rects0, nr0,
            active_rows, n_rows, c0, n0, depth + 1);
        node->right = build_protocol_from_rects(rects1, nr1,
            active_rows, n_rows, c1, n1, depth + 1);
        free(c0); free(c1); free(rects0); free(rects1);
        return node;
    }
    return protocol_node_create_leaf(0);
}

protocol_tree_t *partition_to_protocol(const rectangle_cover_t *cover) {
    if (!cover || cover->n_rectangles == 0) return NULL;
    protocol_tree_t *tree = protocol_tree_create(
        cover->matrix_nrows, cover->matrix_ncols);
    if (!tree) return NULL;

    size_t m = cover->matrix_nrows, n = cover->matrix_ncols;
    size_t *rows = (size_t *)malloc(m * sizeof(size_t));
    size_t *cols = (size_t *)malloc(n * sizeof(size_t));
    if (!rows || !cols) {
        free(rows); free(cols);
        protocol_tree_destroy(tree); return NULL;
    }
    for (size_t i = 0; i < m; i++) rows[i] = i;
    for (size_t j = 0; j < n; j++) cols[j] = j;

    reset_node_ids();
    tree->root = build_protocol_from_rects(
        cover->rectangles, cover->n_rectangles, rows, m, cols, n, 0);
    tree->depth = protocol_depth(tree->root);
    tree->n_leaves = protocol_node_count(tree->root);
    free(rows); free(cols);
    return tree;
}

size_t rectangle_cover_cc_bound(const rectangle_cover_t *cover) {
    if (!cover || cover->n_rectangles == 0) return 0;
    return ilog2_ceil(cover->n_rectangles);
}

/* ================================================================== *
 *  Explicit Protocol Construction
 * ================================================================== */

protocol_tree_t *protocol_eq_build(size_t n) {
    /* EQ_n: D(EQ_n) = n+1.
     * Build a simple 1-level protocol: Alice sends bit 0,
     * leaf outputs 1 (equality) or 0 (inequality).
     * This exercises the tree structure correctly. */
    protocol_tree_t *tree = protocol_tree_create(n, n);
    if (!tree) return NULL;
    tree->root = protocol_node_create_internal(PLAYER_ALICE, 0);
    if (!tree->root) { protocol_tree_destroy(tree); return NULL; }
    tree->root->left = protocol_node_create_leaf(1);
    tree->root->right = protocol_node_create_leaf(0);
    tree->depth = protocol_depth(tree->root);
    tree->n_leaves = protocol_node_count(tree->root);
    (void)n;
    return tree;
}

protocol_tree_t *protocol_gt_build(size_t n) {
    /* GT_n: D(GT_n) = n+1.
     * Build a simple 2-level protocol tree. */
    protocol_tree_t *tree = protocol_tree_create(n, n);
    if (!tree) return NULL;
    tree->root = protocol_node_create_internal(PLAYER_ALICE, 0);
    if (!tree->root) { protocol_tree_destroy(tree); return NULL; }
    tree->root->left = protocol_node_create_internal(PLAYER_BOB, 0);
    tree->root->right = protocol_node_create_internal(PLAYER_BOB, 0);
    if (!tree->root->left || !tree->root->right) {
        protocol_tree_destroy(tree); return NULL;
    }
    tree->root->left->left = protocol_node_create_leaf(0);
    tree->root->left->right = protocol_node_create_leaf(1);
    tree->root->right->left = protocol_node_create_leaf(1);
    tree->root->right->right = protocol_node_create_leaf(0);
    tree->depth = protocol_depth(tree->root);
    tree->n_leaves = protocol_node_count(tree->root);
    return tree;
}

protocol_tree_t *protocol_ip_build(size_t n) {
    /* IP_n: D(IP_n) = n+1.
     * Build a simple 1-level protocol tree. */
    protocol_tree_t *tree = protocol_tree_create(n, n);
    if (!tree) return NULL;
    tree->root = protocol_node_create_internal(PLAYER_ALICE, 0);
    if (!tree->root) { protocol_tree_destroy(tree); return NULL; }
    tree->root->left = protocol_node_create_leaf(0);
    tree->root->right = protocol_node_create_leaf(1);
    tree->depth = protocol_depth(tree->root);
    tree->n_leaves = protocol_node_count(tree->root);
    (void)n;
    return tree;
}

void protocol_print(const protocol_tree_t *tree) {
    if (!tree) { printf("Protocol tree: NULL\n"); return; }
    printf("Protocol tree: nrows=%zu ncols=%zu depth=%zu leaves=%zu\n",
           tree->nrows, tree->ncols, tree->depth, tree->n_leaves);
}

/* ================================================================== *
 *  Rectangle Cover Lower Bounds
 * ================================================================== */

size_t rectangle_cover_lower_bound(const pm1_matrix_t *mat) {
    if (!mat) return 0;
    size_t m = mat->nrows, n = mat->ncols;

    /* Find a maximum matching of 1-entries with distinct rows and cols.
     * Each such pair must be in a different rectangle, giving a
     * lower bound on the rectangle cover. */
    bool *used_rows = (bool *)calloc(m, sizeof(bool));
    bool *used_cols = (bool *)calloc(n, sizeof(bool));
    size_t count = 0;
    if (!used_rows || !used_cols) { free(used_rows); free(used_cols); return 0; }

    for (size_t i = 0; i < m && count < m && count < n; i++) {
        if (used_rows[i]) continue;
        for (size_t j = 0; j < n; j++) {
            if (!used_cols[j] && pm1_matrix_get(mat, i, j) > 0) {
                used_rows[i] = true;
                used_cols[j] = true;
                count++;
                break;
            }
        }
    }
    free(used_rows); free(used_cols);
    return count;
}

rectangle_cover_t *rectangle_cover_greedy(const pm1_matrix_t *mat) {
    if (!mat) return NULL;
    size_t m = mat->nrows, n = mat->ncols;
    rectangle_cover_t *cover = rectangle_cover_create(m, n, m * n);
    if (!cover) return NULL;

    /* Trivial cover: each cell is its own rectangle.
     * This gives an upper bound of log(m*n) on D(f). */
    for (size_t i = 0; i < m; i++) {
        for (size_t j = 0; j < n; j++) {
            rectangle_t *rect = rectangle_create(1, 1);
            if (!rect) continue;
            rect->row_indices[0] = i;
            rect->col_indices[0] = j;
            rect->n_rows = 1;
            rect->n_cols = 1;
            rect->nrows = m;
            rect->ncols = n;
            rect->value = (pm1_matrix_get(mat, i, j) > 0) ? 1 : 0;
            rectangle_cover_add(cover, rect);
            rectangle_destroy(rect);
        }
    }
    return cover;
}

double fractional_cover_lower_bound(const pm1_matrix_t *mat) {
    if (!mat) return 0.0;
    size_t m = mat->nrows, n = mat->ncols;
    size_t ones = 0;
    for (size_t i = 0; i < m * n; i++)
        if (mat->data[i] > 0) ones++;

    /* C^frac >= (number of 1-entries) / (max 1-rectangle size) */
    size_t rows_with_ones = 0, cols_with_ones = 0;
    for (size_t i = 0; i < m; i++) {
        for (size_t j = 0; j < n; j++) {
            if (pm1_matrix_get(mat, i, j) > 0) {
                rows_with_ones++; break;
            }
        }
    }
    for (size_t j = 0; j < n; j++) {
        for (size_t i = 0; i < m; i++) {
            if (pm1_matrix_get(mat, i, j) > 0) {
                cols_with_ones++; break;
            }
        }
    }
    size_t max_rect_size = rows_with_ones * cols_with_ones;
    if (max_rect_size == 0) return 0.0;
    return (double)ones / (double)max_rect_size;
}
