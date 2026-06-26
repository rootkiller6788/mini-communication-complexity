/**
 * @file cc_protocol.c
 * @brief Implementation of Yao's Two-Party Deterministic Communication Model.
 *
 * This file implements the core abstractions of communication complexity:
 * communication matrices, protocol trees, combinatorial rectangles, and
 * fundamental complexity measures.
 *
 * Reference: Kushilevitz & Nisan (1997) — "Communication Complexity"
 *            Yao, A.C. (1979) — STOC '79 foundational paper.
 */

#include "cc_protocol.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>

/* ================================================================== *
 *  Communication Matrix Implementation
 * ================================================================== */

cc_matrix_t *cc_matrix_create(size_t nrows, size_t ncols) {
    cc_matrix_t *mat = (cc_matrix_t *)calloc(1, sizeof(cc_matrix_t));
    if (!mat) return NULL;

    mat->num_rows = nrows;
    mat->num_cols = ncols;
    mat->num_outputs = 2;  /* Default: Boolean output */

    if (nrows > 0 && ncols > 0) {
        mat->data = (uint8_t *)calloc(nrows * ncols, sizeof(uint8_t));
        if (!mat->data) {
            free(mat);
            return NULL;
        }
    } else {
        mat->data = NULL;
    }
    return mat;
}

void cc_matrix_destroy(cc_matrix_t *mat) {
    if (!mat) return;
    free(mat->data);
    free(mat);
}

void cc_matrix_set(cc_matrix_t *mat, size_t row, size_t col, uint8_t val) {
    if (!mat || !mat->data) return;
    if (row >= mat->num_rows || col >= mat->num_cols) return;
    mat->data[row * mat->num_cols + col] = val;
}

uint8_t cc_matrix_get(const cc_matrix_t *mat, size_t row, size_t col) {
    if (!mat || !mat->data) return UINT8_MAX;
    if (row >= mat->num_rows || col >= mat->num_cols) return UINT8_MAX;
    return mat->data[row * mat->num_cols + col];
}

void cc_matrix_fill(cc_matrix_t *mat, cc_func_t func, void *ctx) {
    if (!mat || !mat->data || !func) return;
    for (size_t r = 0; r < mat->num_rows; r++) {
        for (size_t c = 0; c < mat->num_cols; c++) {
            mat->data[r * mat->num_cols + c] = func(r, c, ctx);
        }
    }
}

/**
 * @brief GF(2) Gaussian elimination for rank computation.
 *
 * We treat each row as a vector over GF(2), packed into 64-bit words.
 * Standard Gaussian elimination to compute the rank.
 *
 * Complexity: O(min(R,C) * R * C / 64)
 */
static size_t gf2_rank(const uint8_t *data, size_t nrows, size_t ncols) {
    if (nrows == 0 || ncols == 0) return 0;

    /* Allocate working copy: we'll modify rows in-place */
    size_t nwords = (ncols + 63) / 64;
    uint64_t **rows = (uint64_t **)calloc(nrows, sizeof(uint64_t *));
    if (!rows) return 0;

    for (size_t i = 0; i < nrows; i++) {
        rows[i] = (uint64_t *)calloc(nwords, sizeof(uint64_t));
        if (!rows[i]) {
            for (size_t j = 0; j < i; j++) free(rows[j]);
            free(rows);
            return 0;
        }
        /* Pack row i from uint8_t data into 64-bit words */
        for (size_t j = 0; j < ncols; j++) {
            if (data[i * ncols + j] & 1) {
                rows[i][j / 64] |= ((uint64_t)1) << (j % 64);
            }
        }
    }

    size_t rank = 0;
    size_t pivot_col = 0;

    for (size_t col_word = 0; col_word < nwords && pivot_col < ncols; col_word++) {
        for (size_t bit = 0; bit < 64 && pivot_col < ncols; bit++, pivot_col++) {
            /* Find a row with bit set at pivot_col */
            size_t pivot_row = rank;
            while (pivot_row < nrows &&
                   !(rows[pivot_row][col_word] & (((uint64_t)1) << bit))) {
                pivot_row++;
            }

            if (pivot_row == nrows) continue;  /* No pivot in this column */

            /* Swap rows */
            if (pivot_row != rank) {
                uint64_t *tmp = rows[rank];
                rows[rank] = rows[pivot_row];
                rows[pivot_row] = tmp;
            }

            /* Eliminate pivot column in all other rows */
            uint64_t mask = ((uint64_t)1) << bit;
            for (size_t r = 0; r < nrows; r++) {
                if (r != rank && (rows[r][col_word] & mask)) {
                    for (size_t w = col_word; w < nwords; w++) {
                        rows[r][w] ^= rows[rank][w];
                    }
                }
            }
            rank++;
        }
    }

    /* Cleanup */
    for (size_t i = 0; i < nrows; i++) free(rows[i]);
    free(rows);

    return rank;
}

size_t cc_matrix_log_rank(const cc_matrix_t *mat) {
    if (!mat || !mat->data) return 0;
    size_t rank = gf2_rank(mat->data, mat->num_rows, mat->num_cols);
    /* Compute ceil(log2(rank)).
     * For rank=0: bound is 0. For rank=1: ceil(log2(1))=0.
     * For rank>1: ceil(log2(rank)) = floor(log2(rank-1)) + 1 */
    if (rank <= 1) return 0;
    size_t log2_ceil = 0;
    size_t val = rank - 1;
    while (val > 0) {
        log2_ceil++;
        val >>= 1;
    }
    return log2_ceil;
}

size_t cc_matrix_count_monochrome_rects(const cc_matrix_t *mat) {
    if (!mat || !mat->data || mat->num_rows == 0 || mat->num_cols == 0) return 0;
    size_t count = 0;

    /* Naive O(n²·m²) enumeration of all rectangles */
    for (size_t r1 = 0; r1 < mat->num_rows; r1++) {
        for (size_t r2 = r1; r2 < mat->num_rows; r2++) {
            for (size_t c1 = 0; c1 < mat->num_cols; c1++) {
                for (size_t c2 = c1; c2 < mat->num_cols; c2++) {
                    uint8_t val = cc_matrix_get(mat, r1, c1);
                    bool mono = true;
                    for (size_t r = r1; r <= r2 && mono; r++) {
                        for (size_t c = c1; c <= c2 && mono; c++) {
                            if (cc_matrix_get(mat, r, c) != val) {
                                mono = false;
                            }
                        }
                    }
                    if (mono) count++;
                }
            }
        }
    }
    return count;
}

/* ================================================================== *
 *  Protocol Tree Implementation
 * ================================================================== */

static cc_proto_node_t *proto_node_create(cc_player_t player, uint8_t output) {
    cc_proto_node_t *node = (cc_proto_node_t *)calloc(1, sizeof(cc_proto_node_t));
    if (!node) return NULL;
    node->player = player;
    node->output = output;
    node->children[0] = NULL;
    node->children[1] = NULL;
    node->bit_sent = 0;
    return node;
}

cc_protocol_t *cc_protocol_create(void) {
    cc_protocol_t *proto = (cc_protocol_t *)calloc(1, sizeof(cc_protocol_t));
    if (!proto) return NULL;
    proto->root = proto_node_create(CC_PLAYER_LEAF, 0);
    if (!proto->root) {
        free(proto);
        return NULL;
    }
    proto->depth = 0;
    proto->num_nodes = 1;
    return proto;
}

static void proto_node_destroy(cc_proto_node_t *node) {
    if (!node) return;
    proto_node_destroy(node->children[0]);
    proto_node_destroy(node->children[1]);
    free(node);
}

void cc_protocol_destroy(cc_protocol_t *proto) {
    if (!proto) return;
    proto_node_destroy(proto->root);
    free(proto);
}

bool cc_protocol_add_leaf(cc_protocol_t *proto, const uint8_t *path,
                          size_t depth, uint8_t output) {
    if (!proto || !path) return false;

    cc_proto_node_t *curr = proto->root;
    for (size_t i = 0; i < depth; i++) {
        if (curr->player == CC_PLAYER_LEAF) {
            /* Convert leaf to internal node — need to know who speaks */
            return false;  /* Cannot extend a leaf; use proper construction */
        }
        uint8_t dir = path[i] & 1;
        if (!curr->children[dir]) {
            /* Create intermediate internal nodes along the path */
            cc_player_t spkr = (i % 2 == 0) ? CC_PLAYER_ALICE : CC_PLAYER_BOB;
            curr->children[dir] = proto_node_create(spkr, 0);
            proto->num_nodes++;
        }
        curr = curr->children[dir];
    }

    /* Replace current node with leaf */
    curr->player = CC_PLAYER_LEAF;
    curr->output = output & 1;

    /* Update depth */
    if (depth + 1 > proto->depth) {
        proto->depth = depth + 1;
    }
    return true;
}

/**
 * @brief Recursively count leaf nodes in the protocol tree.
 */
static size_t count_leaves_rec(const cc_proto_node_t *node) {
    if (!node) return 0;
    if (node->player == CC_PLAYER_LEAF) return 1;
    return count_leaves_rec(node->children[0]) +
           count_leaves_rec(node->children[1]);
}

size_t cc_protocol_num_leaves(const cc_protocol_t *proto) {
    if (!proto || !proto->root) return 0;
    return count_leaves_rec(proto->root);
}

/**
 * @brief Recursively compute the depth of the protocol tree.
 */
static size_t node_depth(const cc_proto_node_t *node) {
    if (!node) return 0;
    if (node->player == CC_PLAYER_LEAF) return 0;
    size_t d0 = node_depth(node->children[0]);
    size_t d1 = node_depth(node->children[1]);
    return 1 + (d0 > d1 ? d0 : d1);
}

size_t cc_protocol_depth(const cc_protocol_t *proto) {
    if (!proto || !proto->root) return 0;
    return node_depth(proto->root);
}

uint8_t cc_protocol_execute(const cc_protocol_t *proto,
                             size_t x, size_t y,
                             cc_player_strategy_t alice_next,
                             cc_player_strategy_t bob_next,
                             void *ctx) {
    if (!proto || !proto->root) return UINT8_MAX;

    uint8_t history[256];  /* Sufficient for protocols up to 256 bits */
    size_t hist_len = 0;
    const cc_proto_node_t *curr = proto->root;

    while (curr && curr->player != CC_PLAYER_LEAF) {
        uint8_t bit;
        if (curr->player == CC_PLAYER_ALICE) {
            if (!alice_next) return UINT8_MAX;
            bit = alice_next(x, history, hist_len, ctx);
        } else {
            if (!bob_next) return UINT8_MAX;
            bit = bob_next(y, history, hist_len, ctx);
        }
        if (hist_len < 256) {
            history[hist_len++] = bit;
        }
        curr = curr->children[bit & 1];
    }

    if (!curr) return UINT8_MAX;
    return curr->output;
}

bool cc_protocol_verify(const cc_protocol_t *proto,
                         size_t nrows, size_t ncols,
                         cc_func_t f, void *ctx) {
    if (!proto || !f) return false;

    for (size_t x = 0; x < nrows; x++) {
        for (size_t y = 0; y < ncols; y++) {
            /* For verification, we need the protocol to have built-in
             * strategies. We use a simple approach: the protocol tree
             * is traversed with strategies that follow the prescribed
             * bits based on x and y. This requires the protocol to
             * be "hard-coded" for a specific function. */
            uint8_t result = cc_protocol_execute(proto, x, y, NULL, NULL, ctx);
            uint8_t expected = f(x, y, ctx);
            if (result != expected) {
                return false;
            }
        }
    }
    return true;
}

/**
 * @brief Recursively traverse the protocol tree to collect all root-to-leaf
 *        paths. Each path is a sequence of bits (0 = left, 1 = right).
 *
 * For a protocol of depth d on inputs |X| × |Y|, each leaf corresponds
 * to a monochromatic rectangle (the set of inputs that follow that path).
 * The rectangle's rows are those x ∈ X whose Alice-strategy produces the
 * correct bits at Alice-nodes along the path; similarly for y and Bob-nodes.
 *
 * This function extracts each leaf as a cc_rectangle_t. Since we don't
 * know the full input domains here, we attach the path bits so that
 * the caller can compute the row/col subsets.
 */
static void collect_leaf_paths(const cc_proto_node_t *node,
                                uint8_t *path, size_t depth,
                                cc_rectangle_t ***rects_out,
                                size_t *num_rects, size_t *cap_rects) {
    if (!node) return;

    if (node->player == CC_PLAYER_LEAF) {
        /* Create rectangle with the path as metadata.
         * The row_indices stores the path length and bits for Alice;
         * col_indices stores the bits for Bob. This compact representation
         * avoids needing the full domain upfront. */
        if (*num_rects >= *cap_rects) {
            size_t new_cap = (*cap_rects == 0) ? 16 : (*cap_rects * 2);
            cc_rectangle_t **new_r = (cc_rectangle_t **)
                realloc(*rects_out, new_cap * sizeof(cc_rectangle_t *));
            if (!new_r) return;
            *rects_out = new_r;
            *cap_rects = new_cap;
        }

        /* Encode: row_indices[0] = depth, rest = path bits */
        size_t *row_enc = (size_t *)malloc((depth + 1) * sizeof(size_t));
        size_t *col_enc = (size_t *)malloc((depth + 1) * sizeof(size_t));
        if (!row_enc || !col_enc) {
            free(row_enc); free(col_enc);
            return;
        }
        row_enc[0] = depth;
        col_enc[0] = depth;
        for (size_t i = 0; i < depth; i++) {
            row_enc[i + 1] = path[i];  /* Bit taken (Alice or Bob) */
            col_enc[i + 1] = path[i];
        }

        (*rects_out)[*num_rects] = cc_rectangle_create(
            depth + 1, depth + 1, row_enc, col_enc, node->output);
        (*num_rects)++;
        return;
    }

    /* Internal node: recurse left (bit 0) and right (bit 1) */
    if (depth < 256) {
        path[depth] = 0;
        collect_leaf_paths(node->children[0], path, depth + 1,
                          rects_out, num_rects, cap_rects);
        path[depth] = 1;
        collect_leaf_paths(node->children[1], path, depth + 1,
                          rects_out, num_rects, cap_rects);
    }
}

cc_rectangle_t **cc_protocol_extract_rectangles(const cc_protocol_t *proto,
                                                  size_t *num_rects) {
    *num_rects = 0;
    if (!proto || !proto->root) return NULL;

    uint8_t path[256];
    cc_rectangle_t **rects = NULL;
    size_t cap = 0;

    collect_leaf_paths(proto->root, path, 0, &rects, num_rects, &cap);
    return rects;
}

size_t cc_matrix_rect_partition(const cc_matrix_t *mat,
                                const cc_protocol_t *proto) {
    (void)mat;
    (void)proto;
    return cc_protocol_num_leaves(proto);
}

/* ------------------------------------------------------------------ *
 *  Deterministic Communication Complexity — Protocol Search
 * ------------------------------------------------------------------ */

/**
 * @brief Recursively count nodes in a protocol subtree.
 *
 * Used to compute the total number of nodes in a protocol tree
 * after construction.
 */
static size_t count_nodes_recursive(const cc_proto_node_t *n) {
    if (!n) return 0;
    if (n->player == CC_PLAYER_LEAF) return 1;
    return 1 + count_nodes_recursive(n->children[0]) +
               count_nodes_recursive(n->children[1]);
}

/**
 * @brief Simplify a protocol tree: contract redundancies.
 *
 * If both children of an internal node are leaves with the same
 * output, contract the node into a single leaf (the bit sent by
 * the speaker was irrelevant). This reduces the protocol to
 * a minimal form.
 *
 * Returns the depth of the simplified subtree.
 */
static size_t simplify_protocol_tree(cc_proto_node_t *node) {
    if (!node) return 0;
    if (node->player == CC_PLAYER_LEAF) return 0;

    size_t d0 = simplify_protocol_tree(node->children[0]);
    size_t d1 = simplify_protocol_tree(node->children[1]);

    /* Check if both children are identical leaves → contract */
    if (node->children[0] && node->children[1] &&
        node->children[0]->player == CC_PLAYER_LEAF &&
        node->children[1]->player == CC_PLAYER_LEAF &&
        node->children[0]->output == node->children[1]->output) {
        uint8_t out = node->children[0]->output;
        proto_node_destroy(node->children[0]);
        proto_node_destroy(node->children[1]);
        node->children[0] = node->children[1] = NULL;
        node->player = CC_PLAYER_LEAF;
        node->output = out;
        return 0;
    }

    return 1 + (d0 > d1 ? d0 : d1);
}

/**
 * @brief Build a protocol tree from a partition of the matrix.
 *
 * Given a function f and its communication matrix, this implements
 * the following algorithmic protocol construction:
 *
 * 1. If all rows are identical in the communication matrix, then
 *    Bob knows f(x,y) just from y and a single bit from Alice
 *    telling which equivalence class x belongs to.
 *
 * 2. Otherwise, Alice sends a bit splitting her input domain into
 *    two parts. Recursively construct sub-protocols.
 *
 * This is a constructive version of the partition bound proof.
 * For any matrix M_f, this algorithm produces a correct protocol
 * whose depth is at most the log of the number of distinct columns.
 *
 * Reference: Kushilevitz & Nisan (1997), Lemma 1.13
 * (Protocol = partition into monochromatic rectangles).
 *
 * @return true if a correct protocol was built.
 */
static bool build_protocol_from_matrix(cc_proto_node_t *node,
                                        const cc_matrix_t *mat,
                                        size_t *row_subset, size_t num_rows,
                                        size_t *col_subset, size_t num_cols,
                                        size_t depth, size_t max_depth) {
    if (!node || !mat) return false;
    if (num_rows == 0 || num_cols == 0) return false;
    if (depth > max_depth) return false;

    /* Check if all entries are the same value → leaf */
    uint8_t first_val = cc_matrix_get(mat, row_subset[0], col_subset[0]);
    bool all_same = true;
    for (size_t i = 0; i < num_rows && all_same; i++) {
        for (size_t j = 0; j < num_cols && all_same; j++) {
            if (cc_matrix_get(mat, row_subset[i], col_subset[j]) != first_val) {
                all_same = false;
            }
        }
    }

    if (all_same) {
        node->player = CC_PLAYER_LEAF;
        node->output = first_val;
        return true;
    }

    /* Try Alice split (partition rows into 2 groups)
     * Strategy: find a row r* that differs from row_subset[0]
     * on some column, then split based on agreement with row 0. */
    if (depth % 2 == 0) {
        node->player = CC_PLAYER_ALICE;

        /* Partition rows: those that agree with row 0 on column 0,
         * and those that differ */
        size_t *left_rows = (size_t *)malloc(num_rows * sizeof(size_t));
        size_t *right_rows = (size_t *)malloc(num_rows * sizeof(size_t));
        size_t nleft = 0, nright = 0;
        if (!left_rows || !right_rows) {
            free(left_rows);
            free(right_rows);
            return false;
        }

        for (size_t i = 0; i < num_rows; i++) {
            if (cc_matrix_get(mat, row_subset[i], col_subset[0]) == first_val) {
                left_rows[nleft++] = row_subset[i];
            } else {
                right_rows[nright++] = row_subset[i];
            }
        }

        /* If trivial split (all in one side), use column-based split instead */
        if (nleft == 0 || nright == 0) {
            /* Split by column: rows where col 0 differs from col j */
            nleft = 0; nright = 0;
            size_t pivot_col = (num_cols > 1) ? 1 : 0;
            for (size_t i = 0; i < num_rows; i++) {
                if (cc_matrix_get(mat, row_subset[i], col_subset[0]) ==
                    cc_matrix_get(mat, row_subset[i], col_subset[pivot_col])) {
                    left_rows[nleft++] = row_subset[i];
                } else {
                    right_rows[nright++] = row_subset[i];
                }
            }
        }

        /* Recursive construction */
        node->children[0] = proto_node_create(CC_PLAYER_LEAF, 0);
        node->children[1] = proto_node_create(CC_PLAYER_LEAF, 0);
        if (!node->children[0] || !node->children[1]) {
            free(left_rows); free(right_rows);
            return false;
        }

        bool ok0 = build_protocol_from_matrix(
            node->children[0], mat,
            left_rows, nleft, col_subset, num_cols,
            depth + 1, max_depth);
        bool ok1 = build_protocol_from_matrix(
            node->children[1], mat,
            right_rows, nright, col_subset, num_cols,
            depth + 1, max_depth);

        free(left_rows);
        free(right_rows);

        if (ok0 && ok1) {
            simplify_protocol_tree(node);
            return true;
        }
        proto_node_destroy(node->children[0]);
        proto_node_destroy(node->children[1]);
        node->children[0] = node->children[1] = NULL;
    }

    /* Bob split: partition columns */
    node->player = CC_PLAYER_BOB;

    size_t *left_cols = (size_t *)malloc(num_cols * sizeof(size_t));
    size_t *right_cols = (size_t *)malloc(num_cols * sizeof(size_t));
    size_t nleft = 0, nright = 0;
    if (!left_cols || !right_cols) {
        free(left_cols);
        free(right_cols);
        return false;
    }

    for (size_t j = 0; j < num_cols; j++) {
        if (cc_matrix_get(mat, row_subset[0], col_subset[j]) == first_val) {
            left_cols[nleft++] = col_subset[j];
        } else {
            right_cols[nright++] = col_subset[j];
        }
    }

    if (nleft == 0 || nright == 0) {
        /* Use row-based alternative */
        nleft = 0; nright = 0;
        size_t pivot_row = (num_rows > 1) ? 1 : 0;
        for (size_t j = 0; j < num_cols; j++) {
            if (cc_matrix_get(mat, row_subset[0], col_subset[j]) ==
                cc_matrix_get(mat, row_subset[pivot_row], col_subset[j])) {
                left_cols[nleft++] = col_subset[j];
            } else {
                right_cols[nright++] = col_subset[j];
            }
        }
    }

    node->children[0] = proto_node_create(CC_PLAYER_LEAF, 0);
    node->children[1] = proto_node_create(CC_PLAYER_LEAF, 0);
    if (!node->children[0] || !node->children[1]) {
        free(left_cols); free(right_cols);
        return false;
    }

    bool ok0 = build_protocol_from_matrix(
        node->children[0], mat,
        row_subset, num_rows, left_cols, nleft,
        depth + 1, max_depth);
    bool ok1 = build_protocol_from_matrix(
        node->children[1], mat,
        row_subset, num_rows, right_cols, nright,
        depth + 1, max_depth);

    free(left_cols);
    free(right_cols);

    if (ok0 && ok1) {
        simplify_protocol_tree(node);
        return true;
    }
    proto_node_destroy(node->children[0]);
    proto_node_destroy(node->children[1]);
    node->children[0] = node->children[1] = NULL;

    return false;
}

size_t cc_compute_deterministic_complexity(
    cc_func_t f, size_t nrows, size_t ncols,
    size_t max_depth, void *ctx,
    cc_protocol_t **proto_out) {
    if (!f) return SIZE_MAX;

    /* Build the communication matrix */
    cc_matrix_t *mat = cc_matrix_create(nrows, ncols);
    if (!mat) return SIZE_MAX;
    cc_matrix_fill(mat, f, ctx);

    /* Allocate row/col index arrays for the recursive construction */
    size_t *all_rows = (size_t *)malloc(nrows * sizeof(size_t));
    size_t *all_cols = (size_t *)malloc(ncols * sizeof(size_t));
    if (!all_rows || !all_cols) {
        free(all_rows);
        free(all_cols);
        cc_matrix_destroy(mat);
        return SIZE_MAX;
    }
    for (size_t i = 0; i < nrows; i++) all_rows[i] = i;
    for (size_t j = 0; j < ncols; j++) all_cols[j] = j;

    /* Try increasing depths */
    for (size_t d = 0; d <= max_depth; d++) {
        cc_protocol_t *candidate = cc_protocol_create();
        if (!candidate) continue;

        if (build_protocol_from_matrix(candidate->root, mat,
                                        all_rows, nrows, all_cols, ncols,
                                        0, d)) {
            /* Simplify the constructed tree */
            candidate->depth = simplify_protocol_tree(candidate->root);
            /* Recompute depth */
            candidate->depth = cc_protocol_depth(candidate);
            candidate->num_nodes = count_nodes_recursive(candidate->root);

            /* Verify correctness */
            bool correct = true;
            for (size_t x = 0; x < nrows && correct; x++) {
                for (size_t y = 0; y < ncols && correct; y++) {
                    /* Simulate using the natural strategy:
                     * Alice and Bob follow the bits of x,y */
                    const cc_proto_node_t *cur = candidate->root;
                    size_t alice_pos = 0, bob_pos = 0;
                    size_t abits = 0, bbits = 0;
                    /* Determine bits needed */
                    { size_t t = nrows - 1; while (t > 0) { abits++; t >>= 1; } }
                    { size_t t = ncols - 1; while (t > 0) { bbits++; t >>= 1; } }
                    if (abits == 0) abits = 1;
                    if (bbits == 0) bbits = 1;

                    while (cur && cur->player != CC_PLAYER_LEAF) {
                        uint8_t bit;
                        if (cur->player == CC_PLAYER_ALICE && alice_pos < abits) {
                            bit = (x >> (abits - 1 - alice_pos)) & 1;
                            alice_pos++;
                        } else if (cur->player == CC_PLAYER_BOB && bob_pos < bbits) {
                            bit = (y >> (bbits - 1 - bob_pos)) & 1;
                            bob_pos++;
                        } else {
                            bit = 0;
                        }
                        cur = cur->children[bit & 1];
                    }

                    uint8_t expected = f(x, y, ctx);
                    if (!cur || cur->output != expected) {
                        correct = false;
                    }
                }
            }

            if (correct) {
                free(all_rows);
                free(all_cols);
                cc_matrix_destroy(mat);
                if (proto_out) *proto_out = candidate;
                else cc_protocol_destroy(candidate);
                return candidate->depth;
            }
        }
        cc_protocol_destroy(candidate);
    }

    free(all_rows);
    free(all_cols);
    cc_matrix_destroy(mat);
    return SIZE_MAX;
}

size_t cc_compute_oneway_complexity(cc_func_t f,
                                     size_t nrows, size_t ncols,
                                     size_t max_msg_len,
                                     void *ctx) {
    if (!f) return SIZE_MAX;

    /* In a one-way protocol, Alice computes some function g: X → {0,1}^k
     * and sends g(x) to Bob. Bob computes h(g(x), y) = f(x, y).
     *
     * The one-way complexity is the minimum k such that such g, h exist.
     * D¹(f) = ⌈log₂(χ(f))⌉ where χ(f) is the coloring number of the
     * characteristic graph G_f where vertices are Alice's inputs and
     * edge (x₁,x₂) exists if ∃y: f(x₁,y) ≠ f(x₂,y).
     */

    /* Compute the characteristic graph coloring */
    size_t *color = (size_t *)calloc(nrows, sizeof(size_t));
    if (!color) return SIZE_MAX;

    /* Greedy coloring */
    for (size_t i = 0; i < nrows; i++) {
        /* Find the smallest color not conflicting with assigned neighbors */
        bool *used = (bool *)calloc(nrows, sizeof(bool));
        for (size_t j = 0; j < i; j++) {
            /* Check if x_i and x_j conflict (∃y: f(x_i,y) ≠ f(x_j,y)) */
            bool conflict = false;
            for (size_t y = 0; y < ncols && !conflict; y++) {
                if (f(i, y, ctx) != f(j, y, ctx)) {
                    conflict = true;
                }
            }
            if (conflict && color[j] < nrows) {
                used[color[j]] = true;
            }
        }
        /* Assign smallest unused color */
        size_t c = 0;
        while (c < nrows && used[c]) c++;
        color[i] = c;
        free(used);
    }

    /* Number of colors used */
    size_t num_colors = 0;
    for (size_t i = 0; i < nrows; i++) {
        if (color[i] >= num_colors) num_colors = color[i] + 1;
    }

    /* Bits needed = ceil(log2(num_colors)) */
    size_t bits = 0;
    size_t val = num_colors;
    if (val <= 1) bits = 1;
    else {
        while (val > 0) { bits++; val >>= 1; }
        if ((num_colors & (num_colors - 1)) == 0 && num_colors > 1) bits--;
    }

    free(color);

    if (bits > max_msg_len) return SIZE_MAX;
    return bits;
}

/* ------------------------------------------------------------------ *
 *  Strategy Helpers
 * ------------------------------------------------------------------ */

uint8_t cc_strategy_alice_send_x(size_t x, const uint8_t *hist,
                                  size_t hist_len, void *ctx) {
    (void)ctx;
    (void)hist;
    /* Send the hist_len-th bit of x (MSB first).
     *
     * This implements the universal one-way protocol where Alice
     * sends her entire input x bit by bit. For |X| = 2^n, this
     * requires n bits of communication.
     *
     * The strategy: count significant bits of x, then send bits
     * from most significant to least significant. */
    /* Count significant bits */
    size_t sig_bits = 0;
    size_t tmp = x;
    while (tmp > 0) { sig_bits++; tmp >>= 1; }
    if (sig_bits == 0) sig_bits = 1;

    if (hist_len >= sig_bits) return 0;  /* All bits sent */

    /* Send the (sig_bits - 1 - hist_len)-th bit, MSB first */
    size_t bit_pos = sig_bits - 1 - hist_len;
    return (x >> bit_pos) & 1;
}

uint8_t cc_strategy_bob_lookup(size_t y, const uint8_t *hist,
                                size_t hist_len, void *ctx) {
    (void)y;
    /* Bob reconstructs Alice's input x from the communication history
     * and then evaluates f(x, y) to produce the output bit.
     *
     * The history contains Alice's transmitted bits of x (MSB first).
     * Bob decodes x from hist[0..hist_len-1] and then applies the
     * function pointer stored in ctx to compute f(x, y).
     *
     * The ctx is an array of two pointers:
     *   ctx[0] = (cc_func_t) f  (the function to evaluate)
     *   ctx[1] = (void*) fctx    (context for f)
     *
     * This universal one-way protocol achieves communication cost
     * ⌈log₂(|X|)⌉ by having Alice send her entire input x. */
    if (!ctx) return 0;

    /* Reconstruct x from the communication history (MSB first) */
    size_t x = 0;
    for (size_t i = 0; i < hist_len; i++) {
        x = (x << 1) | (hist[i] & 1);
    }

    /* ctx is a void*[2] array: { f_ptr, f_ctx } */
    void **ctx_arr = (void **)ctx;
    cc_func_t f = (cc_func_t)ctx_arr[0];
    void *fctx = ctx_arr[1];

    return f(x, y, fctx);
}

/* ================================================================== *
 *  Combinatorial Rectangle Implementation
 * ================================================================== */

cc_rectangle_t *cc_rectangle_create(size_t nrows, size_t ncols,
                                    size_t *row_indices, size_t *col_indices,
                                    uint8_t output) {
    cc_rectangle_t *rect = (cc_rectangle_t *)calloc(1, sizeof(cc_rectangle_t));
    if (!rect) return NULL;
    rect->num_rows = nrows;
    rect->num_cols = ncols;
    rect->row_indices = row_indices;
    rect->col_indices = col_indices;
    rect->output = output;
    return rect;
}

void cc_rectangle_destroy(cc_rectangle_t *rect) {
    if (!rect) return;
    free(rect->row_indices);
    free(rect->col_indices);
    free(rect);
}

bool cc_rectangle_is_monochrome(const cc_rectangle_t *rect,
                                const cc_matrix_t *mat) {
    if (!rect || !mat) return false;
    for (size_t i = 0; i < rect->num_rows; i++) {
        for (size_t j = 0; j < rect->num_cols; j++) {
            if (cc_matrix_get(mat, rect->row_indices[i],
                             rect->col_indices[j]) != rect->output) {
                return false;
            }
        }
    }
    return true;
}
