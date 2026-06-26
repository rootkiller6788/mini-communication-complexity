/**
 * @file gadgets.c
 * @brief Implementation of Standard Gadget Functions for Lifting Theorems
 *
 * Reference: Raz & McKenzie (1999), Goos-Pitassi-Watson (2015)
 *
 * Knowledge Coverage: L1 (Definitions), L3 (Math Structures), L6 (Canonical Problems)
 */

#include "gadgets.h"
#include "lifting_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ================================================================== *
 *  L1: INDEX_n Gadget
 * ================================================================== */

uint8_t gadget_index(size_t x, size_t y, void *ctx) {
    size_t *n_ptr = (size_t *)ctx;
    size_t n = n_ptr ? *n_ptr : 64;
    if (x >= n) return UINT8_MAX;
    return (y >> x) & 1;
}

uint8_t gadget_index_int(size_t x, size_t y_int, size_t m) {
    if (x >= m) return UINT8_MAX;
    return (y_int >> x) & 1;
}

/* ================================================================== *
 *  L1: IP_k Gadget (Inner Product mod 2)
 * ================================================================== */

uint8_t gadget_ip(size_t x, size_t y, void *ctx) {
    (void)ctx;
    /* Compute dot product mod 2 */
    size_t dot = x & y;
    return __builtin_popcountll(dot) & 1;
}

/* ================================================================== *
 *  L1: NAND Gadget
 * ================================================================== */

uint8_t gadget_nand(size_t x, size_t y, void *ctx) {
    (void)ctx;
    return ((x & y) & 1) ? 0 : 1;
}

/* ================================================================== *
 *  L1: NOR Gadget
 * ================================================================== */

uint8_t gadget_nor(size_t x, size_t y, void *ctx) {
    (void)ctx;
    return ((x | y) & 1) ? 0 : 1;
}

/* ================================================================== *
 *  L1: XOR Gadget
 * ================================================================== */

uint8_t gadget_xor(size_t x, size_t y, void *ctx) {
    (void)ctx;
    return ((x ^ y) & 1);
}

/* ================================================================== *
 *  L1: EQ_k Gadget
 * ================================================================== */

uint8_t gadget_eq(size_t x, size_t y, void *ctx) {
    size_t *k_ptr = (size_t *)ctx;
    size_t k = k_ptr ? *k_ptr : 32;
    size_t mask = ((size_t)1 << k) - 1;
    return ((x & mask) == (y & mask)) ? 1 : 0;
}

/* ================================================================== *
 *  L1: GT_k Gadget (Greater-Than)
 * ================================================================== */

uint8_t gadget_gt(size_t x, size_t y, void *ctx) {
    size_t *k_ptr = (size_t *)ctx;
    size_t k = k_ptr ? *k_ptr : 32;
    size_t mask = ((size_t)1 << k) - 1;
    return ((x & mask) > (y & mask)) ? 1 : 0;
}

/* ================================================================== *
 *  L1: DISJ_k Gadget (Disjointness)
 * ================================================================== */

uint8_t gadget_disj(size_t x, size_t y, void *ctx) {
    size_t *k_ptr = (size_t *)ctx;
    size_t k = k_ptr ? *k_ptr : 32;
    size_t mask = ((size_t)1 << k) - 1;
    return (((x & mask) & (y & mask)) == 0) ? 1 : 0;
}

/* ================================================================== *
 *  L3: Communication Matrix Construction
 * ================================================================== */

uint8_t *gadget_build_matrix(const gadget_t *gadget, size_t *rows, size_t *cols) {
    if (!gadget || !rows || !cols) return NULL;
    *rows = gadget->alice_domain;
    *cols = gadget->bob_domain;

    /* Limit to reasonable size */
    if (*rows > 1024 || *cols > 1024 || (*rows) * (*cols) > 65536) return NULL;

    uint8_t *mat = calloc((*rows) * (*cols), sizeof(uint8_t));
    if (!mat) return NULL;

    for (size_t r = 0; r < *rows; r++) {
        for (size_t c = 0; c < *cols; c++) {
            mat[r * (*cols) + c] = gadget_eval(gadget, r, c);
        }
    }
    return mat;
}

/* ================================================================== *
 *  L3: GF(2) Rank of Gadget Matrix
 * ================================================================== */

size_t gadget_gf2_rank(const gadget_t *gadget) {
    if (!gadget) return 0;
    size_t rows, cols;
    uint8_t *mat = gadget_build_matrix(gadget, &rows, &cols);
    if (!mat) return 0;

    /* Gaussian elimination over GF(2) */
    size_t rank = 0;
    size_t row = 0;
    for (size_t col = 0; col < cols && row < rows; col++) {
        /* Find pivot */
        size_t pivot = row;
        while (pivot < rows && !(mat[pivot * cols + col] & 1)) pivot++;
        if (pivot == rows) continue;

        /* Swap rows */
        if (pivot != row) {
            for (size_t j = col; j < cols; j++) {
                uint8_t tmp = mat[row * cols + j];
                mat[row * cols + j] = mat[pivot * cols + j];
                mat[pivot * cols + j] = tmp;
            }
        }

        /* Eliminate other rows */
        for (size_t r = 0; r < rows; r++) {
            if (r != row && (mat[r * cols + col] & 1)) {
                for (size_t j = col; j < cols; j++) {
                    mat[r * cols + j] ^= mat[row * cols + j];
                }
            }
        }
        row++;
        rank++;
    }
    free(mat);
    return rank;
}

size_t gadget_real_rank(const gadget_t *gadget) {
    /* For Boolean matrices, real rank is at most GF(2) rank.
     * We approximate by the number of distinct rows/columns. */
    if (!gadget) return 0;
    size_t rows, cols;
    uint8_t *mat = gadget_build_matrix(gadget, &rows, &cols);
    if (!mat) return 0;

    /* Simple bound: count distinct row patterns */
    size_t distinct = 0;
    bool *counted = calloc(rows, sizeof(bool));
    for (size_t i = 0; i < rows; i++) {
        if (counted[i]) continue;
        distinct++;
        for (size_t j = i + 1; j < rows; j++) {
            bool same = true;
            for (size_t c = 0; c < cols; c++) {
                if (mat[i * cols + c] != mat[j * cols + c]) {
                    same = false; break;
                }
            }
            if (same) counted[j] = true;
        }
    }
    free(counted);
    free(mat);
    return distinct;
}

/* ================================================================== *
 *  L3: Chromatic Number (Log)
 * ================================================================== */

size_t gadget_log_chromatic_number(const gadget_t *gadget) {
    if (!gadget) return 0;

    /* Known values for standard gadgets:
     * INDEX_n: log chi = Theta(log n).
     * IP_k:     log chi = k (full rank).
     * NAND:     chi = 2, log chi = 1.
     * EQ_k:     chi = 2^k + 1, log chi = k + 1.
     * GT_k:     chi = O(k), log chi = O(log k).
     * DISJ_k:   chi is large (no small partition).
     * NOR/XOR:  chi = 2, log chi = 1. */

    const char *name = gadget->name;
    if (strcmp(name, "INDEX") == 0) {
        size_t n = gadget->alice_domain;
        size_t log_n = 0; while (n > 1) { log_n++; n >>= 1; }
        return log_n + 1;
    } else if (strcmp(name, "IP") == 0) {
        size_t *k = (size_t *)gadget->ctx;
        return k ? *k : 1;
    } else if (strcmp(name, "NAND") == 0 || strcmp(name, "NOR") == 0 ||
               strcmp(name, "XOR") == 0) {
        return 1;
    } else if (strcmp(name, "EQ") == 0) {
        size_t *k = (size_t *)gadget->ctx;
        return k ? *k + 1 : 2;
    } else if (strcmp(name, "GT") == 0) {
        size_t *k = (size_t *)gadget->ctx;
        size_t kval = k ? *k : 32;
        size_t log_k = 0; while (kval > 1) { log_k++; kval >>= 1; }
        return log_k + 1;
    } else if (strcmp(name, "DISJ") == 0) {
        size_t *k = (size_t *)gadget->ctx;
        return k ? *k : 32;
    }

    /* Unknown gadget: compute via GF(2) rank as lower bound */
    return gadget_gf2_rank(gadget);
}

/* ================================================================== *
 *  L6: Gadget Communication Complexity
 * ================================================================== */

size_t gadget_deterministic_cc(const gadget_t *gadget) {
    if (!gadget) return SIZE_MAX;

    /* Known deterministic CC values */
    const char *name = gadget->name;
    if (strcmp(name, "INDEX") == 0) {
        size_t n = gadget->alice_domain;
        size_t log_n = 0; while (n > 1) { log_n++; n >>= 1; }
        return log_n + 1;
    } else if (strcmp(name, "IP") == 0) {
        size_t *k = (size_t *)gadget->ctx;
        return (k ? *k : 32) + 1;
    } else if (strcmp(name, "EQ") == 0) {
        size_t *k = (size_t *)gadget->ctx;
        return (k ? *k : 32) + 1;
    } else if (strcmp(name, "GT") == 0) {
        size_t *k = (size_t *)gadget->ctx;
        return (k ? *k : 32) + 1;
    } else if (strcmp(name, "DISJ") == 0) {
        size_t *k = (size_t *)gadget->ctx;
        return (k ? *k : 32) + 1;
    } else if (strcmp(name, "NAND") == 0 || strcmp(name, "NOR") == 0 ||
               strcmp(name, "XOR") == 0) {
        return 2;
    }

    /* Unknown: use partition number lower bound */
    return gadget_log_chromatic_number(gadget);
}

size_t gadget_randomized_cc(const gadget_t *gadget, double error) {
    if (!gadget) return SIZE_MAX;
    (void)error;

    /* Known randomized CC values (public coins, error <= 1/3) */
    const char *name = gadget->name;
    if (strcmp(name, "INDEX") == 0) return 2;
    if (strcmp(name, "EQ") == 0) return 2;
    if (strcmp(name, "NAND") == 0 || strcmp(name, "NOR") == 0 ||
        strcmp(name, "XOR") == 0) return 1;
    if (strcmp(name, "GT") == 0) {
        size_t *k = (size_t *)gadget->ctx;
        return k ? *k : 32; /* Polylog possible but we use simple bound */
    }
    if (strcmp(name, "IP") == 0) {
        /* No asymptotic advantage for IP */
        return gadget_deterministic_cc(gadget);
    }
    if (strcmp(name, "DISJ") == 0) {
        /* Razborov 1990: R(DISJ) = Theta(k) */
        size_t *k = (size_t *)gadget->ctx;
        return k ? *k / 2 : 16;
    }

    return gadget_deterministic_cc(gadget);
}

size_t gadget_quantum_cc(const gadget_t *gadget) {
    if (!gadget) return SIZE_MAX;

    const char *name = gadget->name;
    if (strcmp(name, "INDEX") == 0) {
        /* Buhrman-de Wolf: Q(INDEX) = O(log n) */
        size_t n = gadget->alice_domain;
        size_t log_n = 0; while (n > 1) { log_n++; n >>= 1; }
        return log_n;
    }
    if (strcmp(name, "EQ") == 0) {
        /* With entanglement: O(1), without: O(k) */
        size_t *k = (size_t *)gadget->ctx;
        return k ? *k : 32;
    }
    if (strcmp(name, "IP") == 0) {
        /* Kremer 1995: Q(IP) = Theta(k), no quantum advantage */
        return gadget_deterministic_cc(gadget);
    }
    if (strcmp(name, "DISJ") == 0) {
        /* Razborov 2002: Q(DISJ) = Theta(sqrt(k)) */
        size_t *k = (size_t *)gadget->ctx;
        size_t kval = k ? *k : 32;
        return (size_t)sqrt((double)kval);
    }

    /* General: at most deterministic CC, at least sqrt(D) */
    size_t det_cc = gadget_deterministic_cc(gadget);
    return (size_t)sqrt((double)det_cc);
}

/* ================================================================== *
 *  L2: Gadget Properties
 * ================================================================== */

bool gadget_equal(const gadget_t *g1, const gadget_t *g2) {
    if (!g1 || !g2) return false;
    if (g1->alice_domain != g2->alice_domain) return false;
    if (g1->bob_domain != g2->bob_domain) return false;
    for (size_t x = 0; x < g1->alice_domain; x++) {
        for (size_t y = 0; y < g1->bob_domain; y++) {
            if (gadget_eval(g1, x, y) != gadget_eval(g2, x, y)) return false;
        }
    }
    return true;
}

bool gadget_is_symmetric(const gadget_t *gadget) {
    if (!gadget) return false;
    if (gadget->alice_domain != gadget->bob_domain) return false;
    for (size_t x = 0; x < gadget->alice_domain; x++) {
        for (size_t y = 0; y < gadget->bob_domain; y++) {
            if (gadget_eval(gadget, x, y) != gadget_eval(gadget, y, x))
                return false;
        }
    }
    return true;
}

bool gadget_is_monotone(const gadget_t *gadget) {
    if (!gadget) return false;
    for (size_t x = 0; x < gadget->alice_domain; x++) {
        for (size_t y = 0; y < gadget->bob_domain; y++) {
            uint8_t base = gadget_eval(gadget, x, y);
            /* For domains > 2, check all upward directions */
            for (size_t xx = x; xx < gadget->alice_domain; xx++) {
                for (size_t yy = y; yy < gadget->bob_domain; yy++) {
                    if (gadget_eval(gadget, xx, yy) < base) return false;
                }
            }
        }
    }
    return true;
}

void gadget_print_matrix(const gadget_t *gadget) {
    if (!gadget) return;
    /* Only print for small gadgets (max 16x16) */
    if (gadget->alice_domain > 16 || gadget->bob_domain > 16) {
        printf("Matrix too large to print (%zu x %zu)\n",
               gadget->alice_domain, gadget->bob_domain);
        return;
    }
    printf("Gadget: %s (%zu x %zu)\n", gadget->name,
           gadget->alice_domain, gadget->bob_domain);
    for (size_t r = 0; r < gadget->alice_domain; r++) {
        for (size_t c = 0; c < gadget->bob_domain; c++) {
            printf("%d ", gadget_eval(gadget, r, c));
        }
        printf("\n");
    }
}

/* ================================================================== *
 *  L7: Gadget Factory
 * ================================================================== */

gadget_t *gadget_from_name(const char *name, size_t param) {
    if (!name) return NULL;
    size_t *ctx = malloc(sizeof(size_t));
    if (!ctx) return NULL;
    *ctx = param;

    if (strcmp(name, "INDEX") == 0) {
        size_t domain = param;
        size_t bob_domain = (size_t)1 << (param < 32 ? param : 32);
        return gadget_create(gadget_index, domain, bob_domain, ctx, "INDEX");
    } else if (strcmp(name, "IP") == 0) {
        size_t domain = (size_t)1 << param;
        return gadget_create(gadget_ip, domain, domain, ctx, "IP");
    } else if (strcmp(name, "NAND") == 0) {
        return gadget_create(gadget_nand, 2, 2, ctx, "NAND");
    } else if (strcmp(name, "NOR") == 0) {
        return gadget_create(gadget_nor, 2, 2, ctx, "NOR");
    } else if (strcmp(name, "XOR") == 0) {
        return gadget_create(gadget_xor, 2, 2, ctx, "XOR");
    } else if (strcmp(name, "EQ") == 0) {
        size_t domain = (size_t)1 << param;
        return gadget_create(gadget_eq, domain, domain, ctx, "EQ");
    } else if (strcmp(name, "GT") == 0) {
        size_t domain = (size_t)1 << param;
        return gadget_create(gadget_gt, domain, domain, ctx, "GT");
    } else if (strcmp(name, "DISJ") == 0) {
        size_t domain = (size_t)1 << param;
        return gadget_create(gadget_disj, domain, domain, ctx, "DISJ");
    }

    free(ctx);
    return NULL;
}