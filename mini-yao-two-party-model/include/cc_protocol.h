/**
 * @file cc_protocol.h
 * @brief Communication Complexity — Yao's Two-Party Model: Core Definitions
 *
 * Reference: Kushilevitz & Nisan (1997), "Communication Complexity", Chapter 1.
 *            Yao, A.C. (1979), "Some Complexity Questions Related to Distributive Computing".
 *
 * This module defines the fundamental abstractions of the two-party
 * deterministic communication model: the communication matrix, protocol
 * trees, combinatorial rectangles, and measures of communication cost.
 *
 * Knowledge Coverage: L1 (Definitions), L2 (Core Concepts), L3 (Math Structures)
 *
 * A deterministic two-party protocol for a function f: X × Y → {0,1}
 * is a binary tree where:
 *   - Each internal node is labeled by either Alice or Bob
 *   - For an Alice-node, edges are labeled by 0..|X|-1 (her input)
 *   - For a Bob-node,   edges are labeled by 0..|Y|-1 (his input)
 *   - Leaves are labeled by the output {0,1}
 * The communication cost is the depth of the tree.
 *
 * The communication matrix M_f[x][y] = f(x,y). A protocol partitions the
 * matrix into monochromatic combinatorial rectangles.
 */

#ifndef CC_PROTOCOL_H
#define CC_PROTOCOL_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  L1: Communication Matrix — the fundamental data structure
 * ------------------------------------------------------------------ */

/**
 * @brief A communication matrix over an arbitrary input alphabet.
 *
 * For a function f: X × Y → Z, the matrix M has |X| rows and |Y| columns.
 * M[x][y] = f(x,y).
 *
 * This is a dense row-major representation. For sparse settings, see
 * the rectilinear decomposition in cc_lower_bounds.h.
 */
typedef struct {
    size_t num_rows;      /**< |X| — Alice's input domain size */
    size_t num_cols;      /**< |Y| — Bob's input domain size   */
    size_t num_outputs;   /**< |Z| — size of the output alphabet */
    uint8_t *data;        /**< Row-major matrix of outputs, size num_rows * num_cols */
} cc_matrix_t;

/**
 * @brief Allocate and initialize a communication matrix.
 *
 * @param nrows  Number of rows (Alice's inputs).
 * @param ncols  Number of columns (Bob's inputs).
 * @return       Newly allocated matrix (zero-filled), or NULL on failure.
 *
 * Complexity: O(nrows * ncols) time and space.
 */
cc_matrix_t *cc_matrix_create(size_t nrows, size_t ncols);

/**
 * @brief Free a communication matrix and all its resources.
 */
void cc_matrix_destroy(cc_matrix_t *mat);

/**
 * @brief Set the value at (row, col).
 *
 * @param mat   Matrix to modify.
 * @param row   Alice input index.
 * @param col   Bob input index.
 * @param val   Output value (should be < mat->num_outputs conceptually).
 *
 * Complexity: O(1).
 */
void cc_matrix_set(cc_matrix_t *mat, size_t row, size_t col, uint8_t val);

/**
 * @brief Get the value at (row, col).
 *
 * @return f(row, col), or UINT8_MAX if out of bounds.
 */
uint8_t cc_matrix_get(const cc_matrix_t *mat, size_t row, size_t col);

/**
 * @brief Fill the matrix using a user-provided function f(x, y).
 */
typedef uint8_t (*cc_func_t)(size_t x, size_t y, void *ctx);
void cc_matrix_fill(cc_matrix_t *mat, cc_func_t func, void *ctx);

/**
 * @brief Compute the log-rank of the communication matrix.
 *
 * The rank lower bound states that D(f) ≥ log₂(rank(M_f)) for any
 * Boolean function f.  This function computes the GF(2) rank and
 * returns ceil(log2(rank + 1)).
 *
 * Complexity: O(min(n,m) * n * m) using Gaussian elimination over GF(2).
 */
size_t cc_matrix_log_rank(const cc_matrix_t *mat);

/**
 * @brief Count monochromatic rectangles in the matrix (naive enumeration).
 *
 * A monochromatic rectangle is a submatrix A × B where all entries
 * have the same value. This counts all maximal such rectangles.
 *
 * Complexity: O(n² * m²) — exponential enumeration, for small instances.
 */
size_t cc_matrix_count_monochrome_rects(const cc_matrix_t *mat);

/* ------------------------------------------------------------------ *
 *  L2: Protocol Tree — deterministic communication protocol
 * ------------------------------------------------------------------ */

/** @brief Which player "speaks" at a given protocol node. */
typedef enum {
    CC_PLAYER_ALICE = 0,  /**< Alice sends a bit based on her input x */
    CC_PLAYER_BOB   = 1,  /**< Bob   sends a bit based on his input y   */
    CC_PLAYER_LEAF  = 2   /**< Leaf node: protocol terminates with output */
} cc_player_t;

/**
 * @brief A node in the protocol tree.
 *
 * Internal nodes: player != LEAF, children[0] and children[1] are subtrees.
 * Leaf nodes:     player == LEAF, output ∈ {0,1} is the protocol result.
 *
 * A leaf is reached by following the path determined by the bits
 * communicated so far. A protocol with depth d can distinguish up
 * to 2^d different inputs per player.
 */
typedef struct cc_proto_node {
    cc_player_t player;               /**< Who speaks (LEAF for terminal) */
    uint8_t     output;               /**< Valid only if player == LEAF */
    uint8_t     bit_sent;             /**< For internal nodes: the bit communicated */
    struct cc_proto_node *children[2]; /**< Subtrees for bit 0 and bit 1 */
} cc_proto_node_t;

/**
 * @brief A deterministic communication protocol.
 *
 * The protocol is a binary tree. Alice and Bob traverse the tree
 * together: at each internal node, the designated player sends one
 * bit (corresponding to which subtree to follow). The leaf reached
 * gives the output.
 *
 * The communication cost is the depth of the tree (longest root-to-leaf path).
 */
typedef struct {
    cc_proto_node_t *root;  /**< Root of the protocol tree */
    size_t depth;           /**< Depth (communication cost) */
    size_t num_nodes;       /**< Total number of nodes in the tree */
} cc_protocol_t;

/**
 * @brief Create an empty protocol (only a leaf, output 0).
 */
cc_protocol_t *cc_protocol_create(void);

/**
 * @brief Free a protocol tree recursively.
 */
void cc_protocol_destroy(cc_protocol_t *proto);

/**
 * @brief Add a leaf to the protocol tree at the given path.
 *
 * @param proto  Protocol to extend.
 * @param path   Array of bits (0=left, 1=right) describing the path.
 * @param depth  Length of path.
 * @param output Output value for the new leaf.
 * @return       true on success, false if path already occupied.
 *
 * This builds the tree lazily: internal nodes are created as needed.
 */
bool cc_protocol_add_leaf(cc_protocol_t *proto, const uint8_t *path,
                          size_t depth, uint8_t output);

/**
 * @brief Execute a deterministic protocol on a specific input pair.
 *
 * @param proto  The protocol to execute.
 * @param x      Alice's input.
 * @param y      Bob's input.
 * @param alice_next  Callback: given (x, history), Alice returns which child (0/1).
 * @param bob_next    Callback: given (y, history), Bob   returns which child (0/1).
 * @param ctx    User context passed to callbacks.
 * @return       Protocol output (0 or 1), or UINT8_MAX on error.
 */
typedef uint8_t (*cc_player_strategy_t)(size_t input, const uint8_t *history,
                                        size_t hist_len, void *ctx);

uint8_t cc_protocol_execute(const cc_protocol_t *proto,
                            size_t x, size_t y,
                            cc_player_strategy_t alice_next,
                            cc_player_strategy_t bob_next,
                            void *ctx);

/**
 * @brief Verify that a protocol correctly computes a given function.
 *
 * Tests all input pairs (x,y) ∈ X × Y and checks that protocol
 * output equals f(x,y).
 *
 * @return true if the protocol computes f correctly on all inputs.
 */
bool cc_protocol_verify(const cc_protocol_t *proto,
                        size_t nrows, size_t ncols,
                        cc_func_t f, void *ctx);

/**
 * @brief Compute the communication cost (depth) of the protocol tree.
 */
size_t cc_protocol_depth(const cc_protocol_t *proto);

/**
 * @brief Count the number of leaves in the protocol tree.
 */
size_t cc_protocol_num_leaves(const cc_protocol_t *proto);

/* ------------------------------------------------------------------ *
 *  L2 / L3: Combinatorial Rectangles
 * ------------------------------------------------------------------ */

/**
 * @brief A combinatorial rectangle: the Cartesian product of
 *        a subset of Alice's inputs and a subset of Bob's inputs.
 *
 * Every leaf of a deterministic protocol corresponds to a combinatorial
 * rectangle where all inputs lead to the same output (monochromatic).
 */
typedef struct {
    size_t num_rows;      /**< Size of Alice's subset */
    size_t num_cols;      /**< Size of Bob's subset   */
    size_t *row_indices;  /**< Indices of Alice's inputs in this rectangle */
    size_t *col_indices;  /**< Indices of Bob's   inputs in this rectangle */
    uint8_t output;       /**< The output value for all entries in this rect */
} cc_rectangle_t;

/**
 * @brief Create a rectangle from row/col index arrays.
 *
 * Takes ownership of the arrays (they will be freed by cc_rectangle_destroy).
 */
cc_rectangle_t *cc_rectangle_create(size_t nrows, size_t ncols,
                                    size_t *row_indices, size_t *col_indices,
                                    uint8_t output);

/**
 * @brief Free a rectangle.
 */
void cc_rectangle_destroy(cc_rectangle_t *rect);

/**
 * @brief Check if a rectangle is monochromatic in a given matrix.
 *
 * @return true if all entries M[x][y] for (x,y) ∈ rect equal rect->output.
 */
bool cc_rectangle_is_monochrome(const cc_rectangle_t *rect,
                                const cc_matrix_t *mat);

/**
 * @brief Extract all leaf-rectangles from a protocol tree.
 *
 * Each leaf corresponds to a monochromatic rectangle.
 *
 * @param proto     The protocol tree.
 * @param num_rects Output: number of rectangles extracted.
 * @return          Array of rectangles (caller frees each, then the array).
 */
cc_rectangle_t **cc_protocol_extract_rectangles(const cc_protocol_t *proto,
                                                 size_t *num_rects);

/**
 * @brief Partition the communication matrix into monochromatic rectangles
 *        induced by a protocol.  Returns the number of rectangles.
 *
 * A correct protocol induces a partition where every rectangle is
 * monochromatic. The number of leaves = number of rectangles.
 *
 * This is the fundamental property: D(f) ≥ log₂(C^P(f)) where
 * C^P(f) is the minimum number of rectangles in any partition.
 */
size_t cc_matrix_rect_partition(const cc_matrix_t *mat,
                                const cc_protocol_t *proto);

/* ------------------------------------------------------------------ *
 *  L1 / L2: Communication Complexity Measures
 * ------------------------------------------------------------------ */

/**
 * @brief The deterministic communication complexity of a function f
 *        is the minimum depth of any protocol computing f.
 *
 * This function attempts to find the optimal protocol via exhaustive
 * search over protocol trees of increasing depth.  For functions on
 * n-bit inputs, D(f) ≤ n+1 always.
 *
 * @param f        The function to analyze.
 * @param nrows    |X| = 2^n (Alice's input domain).
 * @param ncols    |Y| = 2^n (Bob's input domain).
 * @param max_depth Maximum depth to search (to bound computation).
 * @param ctx      Context for f.
 * @param proto_out If non-NULL, receives the optimal protocol found.
 * @return         D(f) — the deterministic communication complexity,
 *                 or SIZE_MAX if no protocol found within max_depth.
 *
 * Warning: Exhaustive search is doubly exponential in max_depth.
 *          Use only for small instances (n ≤ 3, max_depth ≤ 4).
 */
size_t cc_compute_deterministic_complexity(
    cc_func_t f, size_t nrows, size_t ncols,
    size_t max_depth, void *ctx,
    cc_protocol_t **proto_out);

/**
 * @brief The one-way communication complexity D¹(f) is the minimum
 *        depth when only Alice may send messages (Bob cannot speak).
 *
 * One-way protocols have the form: Alice sends k bits, Bob outputs f(x,y).
 * D¹(f) = ⌈log₂(χ(f))⌉ where χ(f) is the chromatic number of the
 * characteristic graph.
 *
 * @return D¹(f), or SIZE_MAX if not found.
 */
size_t cc_compute_oneway_complexity(cc_func_t f,
                                    size_t nrows, size_t ncols,
                                    size_t max_msg_len,
                                    void *ctx);

/* ------------------------------------------------------------------ *
 *  L6: Strategy Helpers for Common Canonical Functions
 * ------------------------------------------------------------------ */

/**
 * @brief Alice strategy for the trivial "Alice sends x" protocol.
 *
 * This is the universal one-way protocol: Alice sends her entire input.
 * Communication cost = ⌈log₂(|X|)⌉ bits.
 */
uint8_t cc_strategy_alice_send_x(size_t x, const uint8_t *hist,
                                  size_t hist_len, void *ctx);

/**
 * @brief Bob strategy for a lookup-table protocol: Bob receives
 *        Alice's input and computes f(x,y).
 *
 * The context must point to a cc_func_t + its ctx, encoded as two pointers.
 */
uint8_t cc_strategy_bob_lookup(size_t y, const uint8_t *hist,
                                size_t hist_len, void *ctx);

#ifdef __cplusplus
}
#endif

#endif /* CC_PROTOCOL_H */
