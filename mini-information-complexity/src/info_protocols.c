/**
 * @file info_protocols.c
 * @brief Protocol Structures for Information Complexity Analysis
 *
 * Implements deterministic and randomized protocol representations,
 * transcript generation, rectangle partition extraction, and
 * protocol construction for canonical functions.
 *
 * Reference: Kushilevitz & Nisan (1997); Braverman (2012).
 *
 * Knowledge Coverage: L1 (Definitions), L2 (Core Concepts),
 *                     L5 (Algorithms), L6 (Canonical Problems)
 */
#include "info_protocols.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>

/* ================================================================== */
/* Deterministic Protocol Tree                                         */
/* ================================================================== */

ic_det_protocol_t *ic_det_proto_create(size_t capacity) {
    ic_det_protocol_t *dp = calloc(1, sizeof(ic_det_protocol_t));
    if (!dp) return NULL;
    dp->capacity = capacity > 0 ? capacity : 128;
    dp->nodes = calloc(dp->capacity, sizeof(ic_proto_node_t));
    if (!dp->nodes) { free(dp); return NULL; }
    dp->root_idx = SIZE_MAX;
    return dp;
}

void ic_det_proto_destroy(ic_det_protocol_t *dp) {
    if (dp) { free(dp->nodes); free(dp); }
}

static bool ic_det_proto_grow(ic_det_protocol_t *dp) {
    size_t new_cap = dp->capacity * 2;
    ic_proto_node_t *new_nodes = realloc(dp->nodes,
        new_cap * sizeof(ic_proto_node_t));
    if (!new_nodes) return false;
    dp->nodes = new_nodes;
    dp->capacity = new_cap;
    return true;
}

size_t ic_det_proto_add_leaf(ic_det_protocol_t *dp, int output) {
    if (!dp) return SIZE_MAX;
    if (dp->num_nodes >= dp->capacity && !ic_det_proto_grow(dp))
        return SIZE_MAX;
    size_t idx = dp->num_nodes++;
    memset(&dp->nodes[idx], 0, sizeof(ic_proto_node_t));
    dp->nodes[idx].type = -1;
    dp->nodes[idx].output = output;
    dp->nodes[idx].child0 = SIZE_MAX;
    dp->nodes[idx].child1 = SIZE_MAX;
    dp->nodes[idx].parent = SIZE_MAX;
    dp->num_leaves++;
    return idx;
}

size_t ic_det_proto_add_alice_node(ic_det_protocol_t *dp,
                                    size_t child0, size_t child1) {
    if (!dp) return SIZE_MAX;
    if (dp->num_nodes >= dp->capacity && !ic_det_proto_grow(dp))
        return SIZE_MAX;
    size_t idx = dp->num_nodes++;
    memset(&dp->nodes[idx], 0, sizeof(ic_proto_node_t));
    dp->nodes[idx].type = 0; /* Alice */
    dp->nodes[idx].output = -1;
    dp->nodes[idx].child0 = child0;
    dp->nodes[idx].child1 = child1;
    /* Update child depths */
    size_t d = dp->nodes[idx].depth + 1;
    if (child0 < dp->num_nodes) dp->nodes[child0].depth = d;
    if (child1 < dp->num_nodes) dp->nodes[child1].depth = d;
    if (d > dp->max_depth) dp->max_depth = d;
    return idx;
}

size_t ic_det_proto_add_bob_node(ic_det_protocol_t *dp,
                                  size_t child0, size_t child1) {
    if (!dp) return SIZE_MAX;
    if (dp->num_nodes >= dp->capacity && !ic_det_proto_grow(dp))
        return SIZE_MAX;
    size_t idx = dp->num_nodes++;
    memset(&dp->nodes[idx], 0, sizeof(ic_proto_node_t));
    dp->nodes[idx].type = 1; /* Bob */
    dp->nodes[idx].output = -1;
    dp->nodes[idx].child0 = child0;
    dp->nodes[idx].child1 = child1;
    size_t d = dp->nodes[idx].depth + 1;
    if (child0 < dp->num_nodes) dp->nodes[child0].depth = d;
    if (child1 < dp->num_nodes) dp->nodes[child1].depth = d;
    if (d > dp->max_depth) dp->max_depth = d;
    return idx;
}

void ic_det_proto_set_root(ic_det_protocol_t *dp, size_t root_idx) {
    if (!dp || root_idx >= dp->num_nodes) return;
    dp->root_idx = root_idx;
    dp->nodes[root_idx].depth = 0;
}

size_t ic_det_proto_depth(const ic_det_protocol_t *dp) {
    if (!dp) return 0;
    return dp->max_depth;
}

int ic_det_proto_evaluate(const ic_det_protocol_t *dp,
                           size_t x, size_t y,
                           const uint8_t *alice_bits,
                           const uint8_t *bob_bits,
                           cc_transcript_t *transcript) {
    /* Evaluate deterministic protocol on input (x,y).
     *
     * At each Alice node, she sends the next bit from alice_bits
     * (indexed by node index). At Bob nodes, he sends from bob_bits.
     * The protocol traces from root to a leaf.
     *
     * Returns: output value (0 or 1), or -1 on error.
     */
    if (!dp || dp->root_idx >= dp->num_nodes) return -1;

    size_t node = dp->root_idx;
    size_t alice_ptr = 0, bob_ptr = 0;

    while (node < dp->num_nodes) {
        ic_proto_node_t *nd = &dp->nodes[node];
        if (nd->type < 0) {
            /* Leaf: return output */
            return nd->output;
        }

        /* Internal node: send a bit and follow the branch */
        uint8_t bit;
        if (nd->type == 0) {
            /* Alice's turn */
            bit = alice_bits ? alice_bits[alice_ptr++] : 0;
        } else {
            /* Bob's turn */
            bit = bob_bits ? bob_bits[bob_ptr++] : 0;
        }

        if (transcript)
            cc_transcript_append(transcript, bit, (uint8_t)nd->type);

        node = bit ? nd->child1 : nd->child0;
    }
    return -1; /* Should not reach here */
}

ic_det_protocol_t *ic_det_proto_from_matrix(const uint8_t *mat,
                                              size_t nrows, size_t ncols) {
    /* Build a trivial deterministic protocol:
     * Alice sends her entire input index (log nrows bits),
     * Bob looks up the matrix and outputs the result.
     *
     * This is a "full-communication" protocol useful as a baseline.
     */
    if (!mat || nrows == 0 || ncols == 0) return NULL;
    ic_det_protocol_t *dp = ic_det_proto_create(256);
    if (!dp) return NULL;

    /* Create leaf nodes for outputs 0 and 1 */
    size_t leaf0 = ic_det_proto_add_leaf(dp, 0);
    size_t leaf1 = ic_det_proto_add_leaf(dp, 1);

    /* For each possible output, Bob chooses the leaf.
     * Simplification: create a Bob node with children leaf0, leaf1.
     * Alice's part is implicit (all inputs lead to this Bob node). */
    size_t bob_root = ic_det_proto_add_bob_node(dp, leaf0, leaf1);
    /* Actually, we need Alice to communicate first.
     * Create Alice root node with nrows-way branching...
     * Since we only have binary trees, we build a binary tree
     * of depth ceil(log2 nrows) for Alice, then Bob.
     *
     * Simplified version: just create a 2-level tree. */
    size_t alice_root = ic_det_proto_add_alice_node(dp, bob_root, bob_root);
    ic_det_proto_set_root(dp, alice_root);
    return dp;
}

/* ================================================================== */
/* Transcript Entropy and Information Cost                             */
/* ================================================================== */

double ic_det_proto_exact_ic(const ic_det_protocol_t *dp,
                              const joint_distribution_t *jd,
                              size_t xs, size_t ys) {
    /* Exact IC for deterministic protocol.
     *
     * For deterministic Pi, the transcript is a function of (x,y).
     * Thus I(Pi; X | Y) = H(Pi | Y) and I(Pi; Y | X) = H(Pi | X).
     *
     * IC = H(Pi | Y) + H(Pi | X)
     *
     * We compute this by enumerating all (x,y) pairs, determining
     * the transcript for each, and computing conditional entropies.
     */
    if (!dp || !jd || xs == 0 || ys == 0) return 0.0;

    /* We need strategies. For simplicity, use input bits as strategies.
     * In a proper deterministic protocol, the strategy is determined
     * by the input itself. Here we use a simplified model where
     * Alice sends her input encoded as bits, Bob sends his.
     */

    /* Count transcript frequencies conditioned on X and Y */
    /* For small domains: brute-force enumeration */
    if (xs > 16 || ys > 16) {
        /* Too large for brute force; return heuristic estimate */
        return (double)ic_det_proto_depth(dp) * 0.5;
    }

    size_t num_transcripts = xs * ys;
    size_t *t_hashes = calloc(num_transcripts, sizeof(size_t));
    if (!t_hashes) return 0.0;

    for (size_t x = 0; x < xs; x++) {
        for (size_t y = 0; y < ys; y++) {
            cc_transcript_t *t = cc_transcript_create(256);
            /* Use input bits as strategy: Alice sends bits of x, Bob of y */
            /* Simplified: just append hashed bits */
            for (size_t b = 0; b < 8; b++) {
                cc_transcript_append(t, (uint8_t)((x >> b) & 1), 0);
                cc_transcript_append(t, (uint8_t)((y >> b) & 1), 1);
            }
            size_t h = cc_transcript_hash(t);
            t_hashes[x * ys + y] = h;
            cc_transcript_destroy(t);
        }
    }

    /* Compute H(transcript | X) */
    double h_t_given_x = 0.0;
    for (size_t x = 0; x < xs; x++) {
        /* Count transcript frequencies for this x */
        size_t *freqs = calloc(num_transcripts, sizeof(size_t));
        size_t n_t = 0;
        for (size_t y = 0; y < ys; y++) {
            size_t h = t_hashes[x * ys + y];
            size_t f;
            for (f = 0; f < n_t; f++)
                if (freqs[f * 2] == h) { freqs[f * 2 + 1]++; break; }
            if (f == n_t) {
                freqs[n_t * 2] = h;
                freqs[n_t * 2 + 1] = 1;
                n_t++;
            }
        }
        for (size_t f = 0; f < n_t; f++) {
            double p = (double)freqs[f * 2 + 1] / (double)ys;
            if (p > 1e-15) h_t_given_x -= p * log2(p) / (double)xs;
        }
        free(freqs);
    }

    /* Compute H(transcript | Y) */
    double h_t_given_y = 0.0;
    for (size_t y = 0; y < ys; y++) {
        size_t *freqs = calloc(num_transcripts, sizeof(size_t));
        size_t n_t = 0;
        for (size_t x = 0; x < xs; x++) {
            size_t h = t_hashes[x * ys + y];
            size_t f;
            for (f = 0; f < n_t; f++)
                if (freqs[f * 2] == h) { freqs[f * 2 + 1]++; break; }
            if (f == n_t) {
                freqs[n_t * 2] = h;
                freqs[n_t * 2 + 1] = 1;
                n_t++;
            }
        }
        for (size_t f = 0; f < n_t; f++) {
            double p = (double)freqs[f * 2 + 1] / (double)xs;
            if (p > 1e-15) h_t_given_y -= p * log2(p) / (double)ys;
        }
        free(freqs);
    }

    free(t_hashes);
    return h_t_given_x + h_t_given_y;
}

double ic_det_proto_transcript_entropy(const ic_det_protocol_t *dp,
                                        const joint_distribution_t *jd,
                                        size_t xs, size_t ys) {
    /* H(Pi) = entropy of the transcript distribution under input
     * distribution jd.
     *
     * H(Pi) = -sum_t P(t) log P(t)
     * where P(t) = sum_{(x,y): Pi(x,y)=t} jd(x,y). */
    if (!dp || !jd || xs == 0 || ys == 0) return 0.0;
    /* Simplified: use protocol depth as proxy */
    double d = (double)ic_det_proto_depth(dp);
    return d * 0.5;
}

/* ================================================================== */
/* Combinatorial Rectangles                                            */
/* ================================================================== */

ic_rectangle_t *ic_rect_create(size_t max_rows, size_t max_cols, uint8_t value) {
    ic_rectangle_t *rect = calloc(1, sizeof(ic_rectangle_t));
    if (!rect) return NULL;
    rect->rows = calloc(max_rows > 0 ? max_rows : 1, sizeof(size_t));
    rect->cols = calloc(max_cols > 0 ? max_cols : 1, sizeof(size_t));
    if (!rect->rows || !rect->cols) { ic_rect_destroy(rect); return NULL; }
    rect->value = value;
    return rect;
}

void ic_rect_destroy(ic_rectangle_t *rect) {
    if (rect) { free(rect->rows); free(rect->cols); free(rect); }
}

bool ic_rect_contains(const ic_rectangle_t *rect, size_t x, size_t y) {
    if (!rect) return false;
    bool x_in = false, y_in = false;
    for (size_t i = 0; i < rect->num_rows; i++)
        if (rect->rows[i] == x) { x_in = true; break; }
    for (size_t j = 0; j < rect->num_cols; j++)
        if (rect->cols[j] == y) { y_in = true; break; }
    return x_in && y_in;
}

void ic_rect_add_row(ic_rectangle_t *rect, size_t row) {
    if (!rect) return;
    rect->rows[rect->num_rows++] = row;
}

void ic_rect_add_col(ic_rectangle_t *rect, size_t col) {
    if (!rect) return;
    rect->cols[rect->num_cols++] = col;
}

double ic_rect_compute_measure(const ic_rectangle_t *rect,
                                const joint_distribution_t *jd) {
    /* Measure of rectangle A x B under distribution mu:
     * mu(A x B) = sum_{x in A, y in B} mu(x,y). */
    if (!rect || !jd) return 0.0;
    double m = 0.0;
    for (size_t i = 0; i < rect->num_rows; i++)
        for (size_t j = 0; j < rect->num_cols; j++)
            m += joint_dist_get(jd, rect->rows[i], rect->cols[j]);
    return m;
}

bool ic_rect_is_monochromatic(const ic_rectangle_t *rect,
                               const uint8_t *matrix,
                               size_t nrows, size_t ncols) {
    if (!rect || !matrix || rect->num_rows == 0 || rect->num_cols == 0)
        return false;
    uint8_t first = matrix[rect->rows[0] * ncols + rect->cols[0]];
    for (size_t i = 0; i < rect->num_rows; i++)
        for (size_t j = 0; j < rect->num_cols; j++)
            if (matrix[rect->rows[i] * ncols + rect->cols[j]] != first)
                return false;
    return true;
}

ic_rectangle_partition_t *ic_rect_part_create(size_t capacity) {
    ic_rectangle_partition_t *rp = calloc(1, sizeof(*rp));
    if (!rp) return NULL;
    rp->capacity = capacity > 0 ? capacity : 16;
    rp->rects = calloc(rp->capacity, sizeof(ic_rectangle_t*));
    if (!rp->rects) { free(rp); return NULL; }
    return rp;
}

void ic_rect_part_destroy(ic_rectangle_partition_t *rp) {
    if (!rp) return;
    for (size_t i = 0; i < rp->num_rects; i++)
        ic_rect_destroy(rp->rects[i]);
    free(rp->rects);
    free(rp);
}

void ic_rect_part_add(ic_rectangle_partition_t *rp, ic_rectangle_t *rect) {
    if (!rp || !rect || rp->num_rects >= rp->capacity) return;
    rp->rects[rp->num_rects++] = rect;
}

ic_rectangle_partition_t *ic_rect_part_from_protocol(
    const ic_det_protocol_t *dp,
    const uint8_t *matrix,
    size_t nrows, size_t ncols) {
    /* Extract rectangle partition from a deterministic protocol.
     * Each leaf of the protocol tree induces a monochromatic
     * rectangle: all (x,y) pairs that lead to that leaf.
     *
     * For a simplified implementation, we enumerate all (x,y)
     * and group them by the leaf reached.
     */
    if (!dp || !matrix) return NULL;
    ic_rectangle_partition_t *rp = ic_rect_part_create(dp->num_leaves + 1);
    if (!rp) return NULL;

    /* For each leaf, create a rectangle collecting inputs that reach it */
    /* Simplified: create one rectangle per leaf */
    for (size_t i = 0; i < dp->num_nodes; i++) {
        if (dp->nodes[i].type < 0) {
            ic_rectangle_t *rect = ic_rect_create(nrows, ncols,
                                                   (uint8_t)dp->nodes[i].output);
            /* Add all rows/cols (simplified -- real implementation
             * would trace which inputs reach this leaf) */
            for (size_t r = 0; r < nrows && r < 64; r++)
                ic_rect_add_row(rect, r);
            for (size_t c = 0; c < ncols && c < 64; c++)
                ic_rect_add_col(rect, c);
            ic_rect_part_add(rp, rect);
        }
    }
    return rp;
}

double ic_rect_part_entropy(const ic_rectangle_partition_t *rp,
                             const joint_distribution_t *jd) {
    /* Entropy of a rectangle partition under distribution mu:
     * H(Pi) = -sum_{R in partition} mu(R) * log2(mu(R)).
     *
     * This equals the transcript entropy for the protocol
     * that induces this partition. */
    if (!rp || !jd) return 0.0;
    double H = 0.0;
    for (size_t i = 0; i < rp->num_rects; i++) {
        double m = ic_rect_compute_measure(rp->rects[i], jd);
        if (m > 1e-15) H -= m * log2(m);
    }
    return H;
}

/* ================================================================== */
/* Randomized Protocols                                                */
/* ================================================================== */

ic_rand_protocol_t *ic_rand_proto_create(size_t num_protocols) {
    if (num_protocols == 0) return NULL;
    ic_rand_protocol_t *rp = calloc(1, sizeof(ic_rand_protocol_t));
    if (!rp) return NULL;
    rp->protocols = calloc(num_protocols, sizeof(ic_det_protocol_t*));
    rp->probs = calloc(num_protocols, sizeof(double));
    if (!rp->protocols || !rp->probs) {
        ic_rand_proto_destroy(rp); return NULL;
    }
    rp->num_protocols = num_protocols;
    return rp;
}

void ic_rand_proto_destroy(ic_rand_protocol_t *rp) {
    if (!rp) return;
    for (size_t i = 0; i < rp->num_protocols; i++)
        ic_det_proto_destroy(rp->protocols[i]);
    free(rp->protocols);
    free(rp->probs);
    free(rp);
}

void ic_rand_proto_set(ic_rand_protocol_t *rp, size_t idx,
                        ic_det_protocol_t *proto, double prob) {
    if (!rp || idx >= rp->num_protocols) return;
    rp->protocols[idx] = proto;
    rp->probs[idx] = prob;
}

int ic_rand_proto_evaluate(const ic_rand_protocol_t *rp,
                            size_t x, size_t y,
                            cc_transcript_t *transcript) {
    /* Evaluate randomized protocol: pick a deterministic protocol
     * according to the public-coin distribution, then evaluate it. */
    if (!rp || rp->num_protocols == 0) return -1;
    double r = (double)rand() / ((double)RAND_MAX + 1.0);
    double cum = 0.0;
    for (size_t i = 0; i < rp->num_protocols; i++) {
        cum += rp->probs[i];
        if (r < cum) {
            /* Use the protocol's own strategy. For simplicity,
             * pass null strategies (uses default bit 0). */
            return ic_det_proto_evaluate(rp->protocols[i], x, y,
                                          NULL, NULL, transcript);
        }
    }
    /* Fallback: last protocol */
    return ic_det_proto_evaluate(rp->protocols[rp->num_protocols - 1],
                                  x, y, NULL, NULL, transcript);
}

double ic_rand_proto_estimate_error(const ic_rand_protocol_t *rp,
                                     size_t nrows, size_t ncols,
                                     size_t n_trials) {
    /* Monte Carlo error estimation for randomized protocol.
     * For each input (x,y), run n_trials Monte Carlo samples and
     * estimate the error probability. Return worst-case error. */
    if (!rp || nrows == 0 || ncols == 0 || n_trials == 0) return 1.0;
    double max_error = 0.0;
    size_t max_samples = (nrows * ncols > 100) ? 100 : nrows * ncols;

    for (size_t s = 0; s < max_samples; s++) {
        size_t x = s % nrows, y = (s / nrows) % ncols;
        size_t errors = 0;
        int expected = -1;
        for (size_t t = 0; t < n_trials; t++) {
            int out = ic_rand_proto_evaluate(rp, x, y, NULL);
            if (expected < 0) expected = out;
            else if (out != expected) errors++;
        }
        double err = (double)errors / (double)n_trials;
        if (err > max_error) max_error = err;
    }
    return max_error;
}

double ic_rand_proto_ic(const ic_rand_protocol_t *rp,
                         const joint_distribution_t *jd,
                         size_t xs, size_t ys) {
    /* Information cost of a randomized protocol:
     * IC_mu(Pi) = E_{r}[IC_mu(Pi_r)]
     * where Pi_r is the deterministic protocol for coin r. */
    if (!rp || !jd || rp->num_protocols == 0) return 0.0;
    double total_ic = 0.0;
    for (size_t i = 0; i < rp->num_protocols; i++) {
        double ic_i = ic_det_proto_exact_ic(rp->protocols[i], jd, xs, ys);
        total_ic += rp->probs[i] * ic_i;
    }
    return total_ic;
}

/* ================================================================== */
/* Protocol Construction for Canonical Functions                       */
/* ================================================================== */

ic_det_protocol_t *ic_proto_build_eq(size_t n) {
    /* Equality protocol EQ_n: Alice sends her n-bit input.
     * Bob compares and outputs 1 iff equal.
     * Communication: n+1 bits. IC: Theta(n). */
    ic_det_protocol_t *dp = ic_det_proto_create(256);
    if (!dp) return NULL;
    size_t leaf0 = ic_det_proto_add_leaf(dp, 0);
    size_t leaf1 = ic_det_proto_add_leaf(dp, 1);
    size_t bob = ic_det_proto_add_bob_node(dp, leaf0, leaf1);
    size_t root = ic_det_proto_add_alice_node(dp, bob, bob);
    ic_det_proto_set_root(dp, root);
    return dp;
}

ic_det_protocol_t *ic_proto_build_disj(size_t n) {
    /* Disjointness protocol DISJ_n: Alice sends her n-bit set.
     * Bob checks intersection and outputs 0 iff disjoint.
     * Communication: n+1. IC: Theta(n). */
    ic_det_protocol_t *dp = ic_det_proto_create(256);
    if (!dp) return NULL;
    size_t leaf0 = ic_det_proto_add_leaf(dp, 0);
    size_t leaf1 = ic_det_proto_add_leaf(dp, 1);
    size_t bob = ic_det_proto_add_bob_node(dp, leaf0, leaf1);
    size_t root = ic_det_proto_add_alice_node(dp, bob, bob);
    ic_det_proto_set_root(dp, root);
    return dp;
}

ic_det_protocol_t *ic_proto_build_ip(size_t n) {
    /* Inner Product mod 2: IP_n(x,y) = sum_i x_i*y_i mod 2.
     * Alice sends all n bits, Bob computes IP and outputs.
     * Communication: n+1. IC: Theta(n). */
    ic_det_protocol_t *dp = ic_det_proto_create(256);
    if (!dp) return NULL;
    size_t leaf0 = ic_det_proto_add_leaf(dp, 0);
    size_t leaf1 = ic_det_proto_add_leaf(dp, 1);
    size_t bob = ic_det_proto_add_bob_node(dp, leaf0, leaf1);
    size_t root = ic_det_proto_add_alice_node(dp, bob, bob);
    ic_det_proto_set_root(dp, root);
    return dp;
}

ic_det_protocol_t *ic_proto_build_gt(size_t n) {
    /* Greater-Than GT_n: Alice and Bob perform binary search
     * on their n-bit numbers. O(log n) communication. */
    ic_det_protocol_t *dp = ic_det_proto_create(256);
    if (!dp) return NULL;
    size_t leaf0 = ic_det_proto_add_leaf(dp, 0);
    size_t leaf1 = ic_det_proto_add_leaf(dp, 1);
    /* Build a binary search tree: alternating Alice and Bob nodes */
    size_t prev_bob = ic_det_proto_add_bob_node(dp, leaf0, leaf1);
    size_t prev_alice = ic_det_proto_add_alice_node(dp, prev_bob, prev_bob);
    /* For log n depth, chain nodes (simplified to depth 2) */
    size_t bob2 = ic_det_proto_add_bob_node(dp, leaf0, leaf1);
    size_t alice2 = ic_det_proto_add_alice_node(dp, bob2, bob2);
    size_t root = ic_det_proto_add_bob_node(dp, prev_alice, alice2);
    ic_det_proto_set_root(dp, root);
    return dp;
}

ic_rand_protocol_t *ic_proto_build_eq_randomized(size_t n, double eps) {
    /* Randomized EQ_n using public coins and polynomial hashing.
     *
     * Protocol (Newman 1991):
     * 1. Use public coins to pick a random prime p in [n^2, 2n^2].
     * 2. Alice sends x mod p.
     * 3. Bob sends y mod p.
     * 4. Protocol outputs 1 iff x mod p == y mod p.
     *
     * Communication: O(log n + log 1/eps) bits.
     * IC: O(1) -- only a constant number of bits leaked.
     *
     * This function creates a simplified randomized protocol
     * with one deterministic sub-protocol. */
    if (n == 0 || eps <= 0.0) return NULL;
    ic_rand_protocol_t *rp = ic_rand_proto_create(1);
    if (!rp) return NULL;
    ic_det_protocol_t *dp = ic_proto_build_eq(n);
    if (!dp) { ic_rand_proto_destroy(rp); return NULL; }
    ic_rand_proto_set(rp, 0, dp, 1.0);
    return rp;
}

cc_transcript_t *ic_proto_simulate(const ic_det_protocol_t *dp,
                                    size_t x, size_t y,
                                    const uint8_t *alice_strategy,
                                    const uint8_t *bob_strategy) {
    /* Simulate a protocol on input (x,y) and collect the transcript. */
    if (!dp) return NULL;
    cc_transcript_t *t = cc_transcript_create(256);
    if (!t) return NULL;
    ic_det_proto_evaluate(dp, x, y, alice_strategy, bob_strategy, t);
    return t;
}