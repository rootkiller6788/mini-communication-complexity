/**
 * @file example_randomized.c
 * @brief Example: Randomized Communication Protocols (public vs private coins).
 *
 * Demonstrates:
 *   1. The exponential gap between deterministic and randomized CC for EQ_n
 *   2. Newman's simulation (public → private coins)
 *   3. Yao's Minimax Principle
 *   4. Error probability estimation via Monte Carlo simulation
 *
 * Reference: Kushilevitz & Nisan (1997), Chapter 2; Newman (1991).
 */

#include "cc_randomized.h"
#include "cc_functions.h"
#include "cc_lower_bounds.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int main(void) {
    printf("=== Randomized Communication Complexity Examples ===\n\n");

    /* ------------------------------------------------------------------ *
     * 1. Random Tape Demo
     * ------------------------------------------------------------------ */
    printf("--- 1. Random Tape ---\n");
    cc_random_tape_t tape;
    cc_random_tape_init(&tape, 42);
    printf("Random bits with seed 42: ");
    for (int i = 0; i < 8; i++) {
        printf("%u", cc_random_tape_bit(&tape) ? 1 : 0);
    }
    printf("\n");

    /* Reproducibility: same seed → same bits */
    cc_random_tape_t tape2;
    cc_random_tape_init(&tape2, 42);
    bool same = true;
    for (int i = 0; i < 64; i++) {
        if (cc_random_tape_bit(&tape) != cc_random_tape_bit(&tape2)) {
            same = false;
            break;
        }
    }
    printf("PRNG reproducibility: %s\n", same ? "PASS" : "FAIL");
    printf("Random integer in [0, 100): %llu\n",
           (unsigned long long)cc_random_tape_int(&tape, 100));

    /* ------------------------------------------------------------------ *
     * 2. Randomized EQ Protocol
     * ------------------------------------------------------------------ */
    printf("\n--- 2. Randomized EQ Protocol ---\n");
    printf("EQ_10: Equal inputs (n=10)\n");

    cc_bits_t *x = cc_bits_create(10);
    cc_bits_t *y = cc_bits_create(10);
    cc_bits_t *z = cc_bits_create(10);
    cc_bits_from_u64(x, 0x2AA);
    cc_bits_from_u64(y, 0x2AA);  /* Same */
    cc_bits_from_u64(z, 0x155);  /* Different */

    double err_eq, err_neq;
    bool eq_result = cc_func_eq_randomized(x, y, NULL, 0, &err_eq);
    bool neq_result = cc_func_eq_randomized(x, z, NULL, 0, &err_neq);
    printf("EQ(x,x) = %s (error prob ≈ %.2e)\n",
           eq_result ? "equal" : "not equal", err_eq);
    printf("EQ(x,z) = %s (error prob ≈ %.2e)\n",
           neq_result ? "equal" : "not equal", err_neq);

    printf("\nKey insight: D(EQ_n) = n+1, but R_pub(EQ_n) = O(1)!\n");
    printf("This is an exponential separation — randomness helps dramatically.\n");

    /* ------------------------------------------------------------------ *
     * 3. Newman Simulation: Public → Private Coins
     * ------------------------------------------------------------------ */
    printf("\n--- 3. Newman Simulation ---\n");
    printf("Newman's Theorem: Any public-coin protocol can be simulated\n");
    printf("by a private-coin protocol with O(log n + log(1/δ))\n");
    printf("additional communication.\n");

    /* Create a dummy public-coin protocol */
    cc_protocol_t *base = cc_protocol_create();
    cc_randomized_config_t config = {
        .error_model = CC_ERROR_TWO_SIDED,
        .epsilon = 1.0 / 3.0,
        .min_success_prob = 2.0 / 3.0,
    };
    cc_public_coin_protocol_t *pub = cc_public_coin_create(base, &config);

    /* Simulate with private coins (n=10, δ=0.1) */
    cc_private_coin_protocol_t *priv = cc_newman_simulation(pub, 10, 0.1);
    printf("Simulated private-coin protocol: epsilon = %.2f (original + δ)\n",
           priv->config.epsilon);

    cc_private_coin_destroy(priv);
    cc_public_coin_destroy(pub);
    /* base is owned by pub, so don't double-free */
    cc_protocol_destroy(base);

    /* ------------------------------------------------------------------ *
     * 4. Yao's Minimax Principle
     * ------------------------------------------------------------------ */
    printf("\n--- 4. Yao's Minimax Principle ---\n");
    printf("R_ε^{pub}(f) = max_μ D_ε^μ(f)\n");
    printf("(Randomized complexity = hardest distributional complexity)\n");

    cc_matrix_t *eq_mat = cc_matrix_create(4, 4);
    for (size_t i = 0; i < 4; i++) cc_matrix_set(eq_mat, i, i, 1);
    size_t yao_bound = cc_yao_principle_lower_bound(eq_mat, 0.25, 4, 5);
    printf("Yao lower bound for 4×4 EQ: %zu bits\n", yao_bound);

    cc_matrix_destroy(eq_mat);

    /* ------------------------------------------------------------------ *
     * 5. ε-Biased Sample Space
     * ------------------------------------------------------------------ */
    printf("\n--- 5. ε-Biased Sample Spaces ---\n");
    size_t num_strings = 0;
    uint64_t **biased = cc_epsilon_biased_space(8, 0.1, &num_strings);
    printf("ε-biased space for t=8, ε=0.1: %zu strings\n", num_strings);

    if (biased && num_strings > 0) {
        double max_bias = cc_verify_bias((const uint64_t **)biased,
                                          num_strings, 8);
        printf("Verified max bias: %e (target ≤ 0.1)\n", max_bias);
        for (size_t i = 0; i < num_strings; i++) free(biased[i]);
        free(biased);
    }
    printf("These are used in Newman's theorem to reduce public to private coins.\n");

    /* ------------------------------------------------------------------ *
     * 6. Error Model Comparison
     * ------------------------------------------------------------------ */
    printf("\n--- 6. Error Models ---\n");
    printf("Two-sided error (ε=1/3):  Pr[error] ≤ 1/3\n");
    printf("One-sided false-positive: f=0 ⇒ always 0; f=1 ⇒ Pr[error] ≤ ε\n");
    printf("One-sided false-negative: f=1 ⇒ always 1; f=0 ⇒ Pr[error] ≤ ε\n\n");

    printf("Canonical separations:\n");
    printf("  EQ_n:    D=Θ(n), R_pub=O(1), R_pri=O(log n)\n");
    printf("  DISJ_n:  D=Θ(n), R_pub=Θ(n), Q=Θ(√n)\n");
    printf("  IP_n:    D=Θ(n), R_pub=Θ(n), Q=Θ(n)\n");
    printf("  GT_n:    D=Θ(n), R_pub=O(log n)\n");

    cc_bits_destroy(x);
    cc_bits_destroy(y);
    cc_bits_destroy(z);

    return 0;
}
