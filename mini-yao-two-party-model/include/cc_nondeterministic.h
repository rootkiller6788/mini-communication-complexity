/**
 * @file cc_nondeterministic.h
 * @brief Nondeterministic Communication Complexity (L2, L4)
 *
 * Reference: Kushilevitz & Nisan (1997), Chapter 2, Section 2.4.
 *            Rao & Yehudayoff (2020), Chapter 5.
 *
 * In the nondeterministic model, a prover sends a "witness" string
 * to both Alice and Bob simultaneously. They then verify the witness
 * using a deterministic protocol.
 *
 * N(f) = min max(|witness| + verification_depth)
 *
 * Key theorems:
 *   - N(f) = ceil(log2(C^D_1(f))) where C^D_1 is the 1-cover number.
 *   - D(f) >= N(f)  (deterministic >= nondeterministic)
 *   - N(DISJ) = O(log n) but coN(DISJ) = Omega(n)
 *
 * Knowledge Coverage:
 *   L2: Nondeterminism, witness/proof, verification protocol
 *   L4: N(f) = log C^D(f), D(f) >= N(f), N vs coN separation
 *   L6: N(EQ), N(DISJ), N(IP), N(GT)
 */

#ifndef CC_NONDETERMINISTIC_H
#define CC_NONDETERMINISTIC_H

#include "cc_protocol.h"
#include "cc_lower_bounds.h"
#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ *
 *  L2: Nondeterministic Protocol
 * ------------------------------------------------------------------ */

/** @brief A witness/certificate string from the prover. */
typedef struct {
    uint8_t *bits;
    size_t   length;
} cc_witness_t;

cc_witness_t *cc_witness_create(const uint8_t *bits, size_t length);
void cc_witness_destroy(cc_witness_t *w);

/**
 * @brief Nondeterministic protocol: prover witness + verification.
 *
 * For f(x,y)=1: exists w s.t. V(x,y,w)=1.
 * For f(x,y)=0: for all w, V(x,y,w)=0.
 * Communication cost = |w| + depth(V).
 */
typedef struct {
    cc_protocol_t *verification_protocol;
    size_t witness_length;
    cc_func_t verifier_func;
    void *verifier_ctx;
} cc_nondeterministic_protocol_t;

cc_nondeterministic_protocol_t *cc_nondeterministic_create(
    cc_protocol_t *verif_proto, size_t witness_len,
    cc_func_t verif, void *vctx);

void cc_nondeterministic_destroy(cc_nondeterministic_protocol_t *np);

/**
 * @brief Execute nondeterministic protocol: try all witnesses
 *        up to length witness_length to find an accepting one.
 *        If witness is non-NULL and accepted, it receives the witness.
 */
uint8_t cc_nondeterministic_execute(const cc_nondeterministic_protocol_t *np,
                                     size_t x, size_t y,
                                     cc_witness_t *witness_out);

/**
 * @brief Verify correctness: completeness and soundness.
 */
bool cc_nondeterministic_verify(const cc_nondeterministic_protocol_t *np,
                                 const cc_matrix_t *mat);

/* ------------------------------------------------------------------ *
 *  L4: N(f) = ceil(log2(C^D_1(f)))
 * ------------------------------------------------------------------ */

/**
 * @brief Compute 1-cover number: minimum number of 1-monochromatic
 *        rectangles needed to cover all 1-entries of M_f.
 *        Then N(f) = ceil(log2(cover_number)).
 */
size_t cc_one_cover_number(const cc_matrix_t *mat);

/**
 * @brief N(f) via 1-cover.
 */
size_t cc_nondeterministic_complexity(const cc_matrix_t *mat);

/**
 * @brief coN(f) via 0-cover (nondeterministic complexity of NOT f).
 */
size_t cc_conondeterministic_complexity(const cc_matrix_t *mat);

/* ------------------------------------------------------------------ *
 *  L6: Canonical values
 * ------------------------------------------------------------------ */

/** N(EQ_n) = n+1: prover sends x as witness. */
size_t cc_nondeterministic_eq(size_t n);

/** N(DISJ_n) = O(log n): prover sends index i where x_i=y_i=1. */
size_t cc_nondeterministic_disj(size_t n);

/** N(IP_n) = Omega(n): even nondeterministically hard. */
size_t cc_nondeterministic_ip2(size_t n);

/** N(GT_n) = O(log n) via first differing bit position. */
size_t cc_nondeterministic_gt(size_t n);

/* ------------------------------------------------------------------ *
 *  L4: N(f) vs coN(f) gap
 * ------------------------------------------------------------------ */

typedef struct {
    size_t N_f;
    size_t coN_f;
    double gap_ratio;
    const char *description;
} cc_np_conp_gap_t;

cc_np_conp_gap_t cc_compute_np_conp_gap(const cc_matrix_t *mat);

#ifdef __cplusplus
}
#endif

#endif /* CC_NONDETERMINISTIC_H */
