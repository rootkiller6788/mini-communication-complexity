/**
 * @file cc_nondeterministic.c
 * @brief Nondeterministic Communication Complexity Implementation.
 *
 * Implements the nondeterministic two-party model:
 *   - Witness/certificate creation and verification
 *   - N(f) = ceil(log2(1-cover number))
 *   - N(f) vs coN(f) separation for canonical functions
 *
 * References:
 *   - Kushilevitz & Nisan (1997), Section 2.4
 *   - Karchmer, Kushilevitz & Nisan (1995)
 *   - Rao & Yehudayoff (2020), Chapter 5
 */

#include "cc_nondeterministic.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>

/* ================================================================== *
 *  Witness Management
 * ================================================================== */

cc_witness_t *cc_witness_create(const uint8_t *bits, size_t length) {
    cc_witness_t *w = (cc_witness_t *)calloc(1, sizeof(cc_witness_t));
    if (!w) return NULL;
    w->length = length;
    if (length > 0 && bits) {
        w->bits = (uint8_t *)malloc(length * sizeof(uint8_t));
        if (!w->bits) { free(w); return NULL; }
        memcpy(w->bits, bits, length);
    } else {
        w->bits = NULL;
    }
    return w;
}

void cc_witness_destroy(cc_witness_t *w) {
    if (!w) return;
    free(w->bits);
    free(w);
}

/* ================================================================== *
 *  Nondeterministic Protocol Execution
 *
 *  A nondeterministic protocol: prover sends witness w, then
 *  Alice and Bob execute deterministic verification V(x,y,w).
 *  For f=1: exists witness accepted by V.
 *  For f=0: all witnesses rejected by V.
 * ================================================================== */

cc_nondeterministic_protocol_t *cc_nondeterministic_create(
    cc_protocol_t *verif_proto, size_t witness_len,
    cc_func_t verif, void *vctx) {
    cc_nondeterministic_protocol_t *np =
        (cc_nondeterministic_protocol_t *)calloc(1, sizeof(*np));
    if (!np) return NULL;
    np->verification_protocol = verif_proto;
    np->witness_length = witness_len;
    np->verifier_func = verif;
    np->verifier_ctx = vctx;
    return np;
}

void cc_nondeterministic_destroy(cc_nondeterministic_protocol_t *np) {
    free(np);
}

/** @brief Increment witness bits as binary counter. */
static bool witness_increment(uint8_t *bits, size_t length) {
    for (size_t i = length; i > 0; i--) {
        size_t idx = i - 1;
        if (bits[idx] == 0) { bits[idx] = 1; return false; }
        bits[idx] = 0;
    }
    return true;
}

uint8_t cc_nondeterministic_execute(const cc_nondeterministic_protocol_t *np,
                                     size_t x, size_t y,
                                     cc_witness_t *witness_out) {
    if (!np) return UINT8_MAX;

    /* Large witness: delegate to verifier function with ctx */
    if (np->witness_length > 20) {
        if (np->verifier_func) {
            return np->verifier_func(x, y, np->verifier_ctx);
        }
        return 0;
    }

    /* Zero-length witness */
    size_t max_w = np->witness_length;
    if (max_w == 0) {
        if (np->verifier_func) {
            uint8_t result = np->verifier_func(x, y, np->verifier_ctx);
            if (result == 1 && witness_out) {
                witness_out->length = 0;
                witness_out->bits = NULL;
            }
            return result;
        }
        return 0;
    }

    /* Exhaustive search over 2^max_w possible witnesses */
    size_t num_witnesses = (size_t)1 << max_w;
    uint8_t *w_bits = (uint8_t *)calloc(max_w, sizeof(uint8_t));
    if (!w_bits) return 0;

    bool found = false;
    for (size_t wi = 0; wi < num_witnesses; wi++) {
        /* Pack witness into composite context: [w_value | original_ctx] */
        size_t w_value = 0;
        for (size_t i = 0; i < max_w; i++) {
            if (w_bits[i]) w_value |= ((size_t)1) << i;
        }

        unsigned char composite[sizeof(size_t) + sizeof(void *)];
        memcpy(composite, &w_value, sizeof(size_t));
        memcpy(composite + sizeof(size_t), &np->verifier_ctx, sizeof(void *));

        uint8_t result = np->verifier_func(x, y, composite);
        if (result == 1) {
            found = true;
            if (witness_out) {
                if (witness_out->bits) free(witness_out->bits);
                witness_out->bits = (uint8_t *)malloc(max_w);
                if (witness_out->bits) {
                    memcpy(witness_out->bits, w_bits, max_w);
                    witness_out->length = max_w;
                }
            }
            break;
        }

        if (witness_increment(w_bits, max_w)) break;
    }

    free(w_bits);
    return found ? 1 : 0;
}

bool cc_nondeterministic_verify(const cc_nondeterministic_protocol_t *np,
                                 const cc_matrix_t *mat) {
    if (!np || !mat) return false;
    for (size_t x = 0; x < mat->num_rows; x++) {
        for (size_t y = 0; y < mat->num_cols; y++) {
            uint8_t result = cc_nondeterministic_execute(np, x, y, NULL);
            if (result != cc_matrix_get(mat, x, y)) return false;
        }
    }
    return true;
}

/* ================================================================== *
 *  1-Cover Number and N(f)
 *
 *  Theorem (L4): N(f) = ceil(log2(C^D_1(f)))
 *  C^D_1(f) = min number of 1-monochromatic rectangles covering
 *  all 1-entries of M_f.
 *
 *  Proof sketch:
 *    (<=) Assign each rectangle an ID of log(C) bits as witness.
 *         Verifier checks (x,y) is in the rectangle.
 *    (=>) A protocol of cost k has at most 2^k leaves, each a
 *         1-monochromatic rectangle. So C^D_1 <= 2^{N(f)}.
 * ================================================================== */

size_t cc_one_cover_number(const cc_matrix_t *mat) {
    if (!mat || !mat->data) return 0;

    size_t nrows = mat->num_rows;
    size_t ncols = mat->num_cols;
    size_t total_ones = 0;

    for (size_t i = 0; i < nrows * ncols; i++) {
        if (mat->data[i] == 1) total_ones++;
    }
    if (total_ones == 0) return 0;

    bool *covered = (bool *)calloc(nrows * ncols, sizeof(bool));
    if (!covered) return SIZE_MAX;

    size_t cover_size = 0;
    size_t covered_count = 0;

    /* Greedy set cover: repeatedly pick the 1-monochromatic rectangle
     * covering the most uncovered 1-entries. */
    while (covered_count < total_ones) {
        size_t best_r1 = 0, best_r2 = 0, best_c1 = 0, best_c2 = 0;
        size_t best_new = 0;

        for (size_t r = 0; r < nrows; r++) {
            for (size_t c = 0; c < ncols; c++) {
                size_t idx = r * ncols + c;
                if (mat->data[idx] != 1 || covered[idx]) continue;

                /* Greedy expansion: right then down */
                size_t c2 = c;
                while (c2 + 1 < ncols && c2 < c + 20 &&
                       mat->data[r * ncols + c2 + 1] == 1) c2++;

                size_t r2 = r;
                while (r2 + 1 < nrows && r2 < r + 20) {
                    bool all_one = true;
                    for (size_t cc = c; cc <= c2; cc++) {
                        if (mat->data[(r2 + 1) * ncols + cc] != 1) {
                            all_one = false; break;
                        }
                    }
                    if (!all_one) break;
                    r2++;
                }

                size_t new_cov = 0;
                for (size_t rr = r; rr <= r2; rr++)
                    for (size_t cc = c; cc <= c2; cc++) {
                        size_t iidx = rr * ncols + cc;
                        if (mat->data[iidx] == 1 && !covered[iidx]) new_cov++;
                    }

                if (new_cov > best_new) {
                    best_new = new_cov;
                    best_r1 = r; best_r2 = r2;
                    best_c1 = c; best_c2 = c2;
                }
            }
        }

        if (best_new == 0) break;

        for (size_t rr = best_r1; rr <= best_r2; rr++)
            for (size_t cc = best_c1; cc <= best_c2; cc++) {
                size_t iidx = rr * ncols + cc;
                if (mat->data[iidx] == 1 && !covered[iidx]) {
                    covered[iidx] = true;
                    covered_count++;
                }
            }
        cover_size++;
    }

    free(covered);
    return cover_size;
}

size_t cc_nondeterministic_complexity(const cc_matrix_t *mat) {
    size_t cover = cc_one_cover_number(mat);
    if (cover <= 1) return cover;
    size_t bits = 0;
    size_t val = cover;
    while (val > 0) { bits++; val >>= 1; }
    if (cover > 1 && (cover & (cover - 1)) == 0) bits--;
    return bits;
}

size_t cc_conondeterministic_complexity(const cc_matrix_t *mat) {
    if (!mat || !mat->data) return 0;
    cc_matrix_t *neg = cc_matrix_create(mat->num_rows, mat->num_cols);
    if (!neg) return 0;
    for (size_t i = 0; i < mat->num_rows * mat->num_cols; i++) {
        neg->data[i] = (mat->data[i] == 0) ? 1 : 0;
    }
    size_t result = cc_nondeterministic_complexity(neg);
    cc_matrix_destroy(neg);
    return result;
}

/* ================================================================== *
 *  L6: Canonical N(f) Values
 * ================================================================== */

size_t cc_nondeterministic_eq(size_t n) {
    /* N(EQ_n) = n+1. Prover sends x, verifier checks equality. */
    return n + 1;
}

size_t cc_nondeterministic_disj(size_t n) {
    /* N(DISJ_n) = ceil(log2(n)).
     * Prover sends an index i in {0..n-1} where x_i=y_i=1.
     * Need enough bits to represent n distinct values. */
    if (n <= 1) return 0;
    /* ceil(log2(n)): count bits needed for n-1 */
    size_t bits = 0;
    size_t val = n - 1;
    while (val > 0) { bits++; val >>= 1; }
    return bits;
}

size_t cc_nondeterministic_ip2(size_t n) {
    /* N(IP_n) >= n. Hadamard matrix: 1-cover is exponential. */
    if (n == 0) return 0;
    return n;
}

size_t cc_nondeterministic_gt(size_t n) {
    /* N(GT_n) = ceil(log2(n)) + 1.
     * Prover sends the MSB position where x and y differ
     * (needs ceil(log2(n)) bits for n possible positions),
     * plus 1 bit for the value of x at that position. */
    if (n <= 1) return 1;
    size_t bits = 0;
    size_t val = n - 1;
    while (val > 0) { bits++; val >>= 1; }
    return bits + 1;
}

/* ================================================================== *
 *  N(f) vs coN(f) Gap Analysis (L4)
 *
 *  N(DISJ) = O(log n) vs coN(DISJ) = Omega(n) is the canonical
 *  exponential separation between nondeterminism and co-nondeterminism
 *  in communication complexity.
 * ================================================================== */

cc_np_conp_gap_t cc_compute_np_conp_gap(const cc_matrix_t *mat) {
    cc_np_conp_gap_t gap;
    memset(&gap, 0, sizeof(gap));

    if (!mat) {
        gap.description = "null matrix";
        return gap;
    }

    gap.N_f = cc_nondeterministic_complexity(mat);
    gap.coN_f = cc_conondeterministic_complexity(mat);

    if (gap.N_f > 0) {
        gap.gap_ratio = (double)gap.coN_f / (double)gap.N_f;
    } else if (gap.coN_f > 0) {
        gap.gap_ratio = INFINITY;
    } else {
        gap.gap_ratio = 0.0;
    }

    if (gap.gap_ratio >= 4.0) {
        gap.description = "Large N/coN gap (exponential separation)";
    } else if (gap.gap_ratio >= 2.0) {
        gap.description = "Moderate N/coN gap";
    } else if (gap.gap_ratio > 1.0) {
        gap.description = "Small N/coN gap";
    } else {
        gap.description = "N(f) ~ coN(f) (no significant gap)";
    }

    return gap;
}
