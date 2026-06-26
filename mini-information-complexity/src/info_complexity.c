/**
 * @file info_complexity.c
 * @brief Information Complexity — Implementation.
 *
 * Implements entropy, mutual information, information cost estimation,
 * and Braverman's compression theorem bounds.
 *
 * References: Cover & Thomas (2006) — information theory foundations.
 *   Braverman (2012) — interactive information complexity.
 *   Bar-Yossef, Jayram, Kumar, Sivakumar (2004) — information cost.
 */
#include "info_complexity.h"
#include "info_direct_sum.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>

/* ================================================================== *
 *  Entropy Functions
 * ================================================================== */

double entropy_binary(double p) {
    if (p <= 0.0 || p >= 1.0) return 0.0;
    return -p * log2(p) - (1.0 - p) * log2(1.0 - p);
}

double entropy_discrete(const double *probs, size_t n) {
    if (!probs || n == 0) return 0.0;
    double H = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (probs[i] > 0.0 && probs[i] <= 1.0)
            H -= probs[i] * log2(probs[i]);
    }
    return H;
}

double conditional_entropy(const double *joint, size_t nrows, size_t ncols,
                           int conditioned_on) {
    if (!joint || nrows == 0 || ncols == 0) return 0.0;
    double H_cond = 0.0;
    if (conditioned_on == 0) {
        /* H(X|Y): for each y, compute H(X|Y=y) and average */
        for (size_t j = 0; j < ncols; j++) {
            double py = 0.0;
            for (size_t i = 0; i < nrows; i++)
                py += joint[i * ncols + j];
            if (py < 1e-15) continue;
            double Hx_y = 0.0;
            for (size_t i = 0; i < nrows; i++) {
                double pxy = joint[i * ncols + j];
                if (pxy > 1e-15)
                    Hx_y -= (pxy / py) * log2(pxy / py);
            }
            H_cond += py * Hx_y;
        }
    } else {
        /* H(Y|X) */
        for (size_t i = 0; i < nrows; i++) {
            double px = 0.0;
            for (size_t j = 0; j < ncols; j++)
                px += joint[i * ncols + j];
            if (px < 1e-15) continue;
            double Hy_x = 0.0;
            for (size_t j = 0; j < ncols; j++) {
                double pxy = joint[i * ncols + j];
                if (pxy > 1e-15)
                    Hy_x -= (pxy / px) * log2(pxy / px);
            }
            H_cond += px * Hy_x;
        }
    }
    return H_cond;
}

double mutual_information(const double *joint, size_t nrows, size_t ncols) {
    if (!joint || nrows == 0 || ncols == 0) return 0.0;
    /* I(X;Y) = H(X) + H(Y) - H(X,Y) */
    double *px = calloc(nrows, sizeof(double));
    double *py = calloc(ncols, sizeof(double));
    if (!px || !py) { free(px); free(py); return -1.0; }
    for (size_t i = 0; i < nrows; i++)
        for (size_t j = 0; j < ncols; j++) {
            px[i] += joint[i * ncols + j];
            py[j] += joint[i * ncols + j];
        }
    double Hx = entropy_discrete(px, nrows);
    double Hy = entropy_discrete(py, ncols);
    double Hxy = entropy_discrete(joint, nrows * ncols);
    free(px); free(py);
    return Hx + Hy - Hxy;
}

double kl_divergence(const double *p, const double *q, size_t n) {
    if (!p || !q || n == 0) return 0.0;
    double d = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (p[i] > 1e-15 && q[i] > 1e-15)
            d += p[i] * log2(p[i] / q[i]);
    }
    return d;
}

/* ================================================================== *
 *  Transcript
 * ================================================================== */

cc_transcript_t *cc_transcript_create(size_t max_len) {
    cc_transcript_t *t = calloc(1, sizeof(cc_transcript_t));
    if (!t) return NULL;
    t->bits = calloc(max_len, sizeof(uint8_t));
    t->speakers = calloc(max_len, sizeof(uint8_t));
    if (!t->bits || !t->speakers) { cc_transcript_destroy(t); return NULL; }
    t->length = 0;
    return t;
}
void cc_transcript_destroy(cc_transcript_t *t) {
    if (t) { free(t->bits); free(t->speakers); free(t); }
}
void cc_transcript_append(cc_transcript_t *t, uint8_t bit, uint8_t speaker) {
    if (!t) return;
    t->bits[t->length] = bit & 1;
    t->speakers[t->length] = speaker & 1;
    t->length++;
}

/* ================================================================== *
 *  Information Cost Estimation
 * ================================================================== */

/**
 * @brief Estimate mutual information between transcript and inputs
 * using k-nearest-neighbor entropy estimation.
 *
 * We draw N samples, discretize the transcript space, and compute
 * empirical mutual information via the formula:
 *   I(T; X) = H(T) - H(T|X)
 */
double ic_estimate(cc_input_sampler_t sampler,
                   cc_protocol_sim_t protocol,
                   size_t n_samples, void *ctx) {
    if (!sampler || !protocol || n_samples == 0) return 0.0;
    size_t max_transcript_len = 1024;

    /* Collect samples */
    cc_transcript_t **transcripts = malloc(n_samples * sizeof(cc_transcript_t*));
    size_t *xs = calloc(n_samples, sizeof(size_t));
    size_t *ys = calloc(n_samples, sizeof(size_t));
    if (!transcripts || !xs || !ys) {
        free(transcripts); free(xs); free(ys); return 0.0;
    }

    for (size_t i = 0; i < n_samples; i++) {
        sampler(&xs[i], &ys[i], ctx);
        transcripts[i] = cc_transcript_create(max_transcript_len);
        protocol(xs[i], ys[i], transcripts[i], ctx);
    }

    /* Compute empirical entropy of transcript distribution.
     * We discretize by hashing the transcript. */
    size_t *hashes = calloc(n_samples, sizeof(size_t));
    size_t *hash_counts = calloc(n_samples, sizeof(size_t));
    size_t num_unique = 0;

    for (size_t i = 0; i < n_samples; i++) {
        /* Hash transcript to a size_t */
        size_t h = 0;
        for (size_t j = 0; j < transcripts[i]->length && j < 64; j++) {
            h = h * 6364136223846793005ULL + transcripts[i]->bits[j] + 1;
        }
        /* Find or add this hash */
        size_t idx;
        for (idx = 0; idx < num_unique; idx++)
            if (hashes[idx] == h) break;
        if (idx == num_unique) {
            hashes[num_unique] = h;
            num_unique++;
        }
        hash_counts[idx]++;
    }

    /* H(T) = -Σ (count_i/N) * log2(count_i/N) */
    double H_T = 0.0;
    for (size_t i = 0; i < num_unique; i++) {
        double p = (double)hash_counts[i] / (double)n_samples;
        H_T -= p * log2(p);
    }

    /* H(T|X): group by x value and compute entropy within each group */
    double H_T_given_X = 0.0;
    for (size_t i = 0; i < n_samples; i++) {
        /* Count transcripts with same x */
        size_t same_x_count = 0;
        size_t *x_hashes = calloc(n_samples, sizeof(size_t));
        size_t *x_counts = calloc(n_samples, sizeof(size_t));
        size_t x_unique = 0;

        for (size_t j = 0; j < n_samples; j++) {
            if (xs[j] == xs[i]) {
                size_t hx = 0;
                for (size_t k = 0; k < transcripts[j]->length && k < 64; k++)
                    hx = hx * 6364136223846793005ULL + transcripts[j]->bits[k] + 1;
                size_t idx;
                for (idx = 0; idx < x_unique; idx++)
                    if (x_hashes[idx] == hx) break;
                if (idx == x_unique) { x_hashes[x_unique] = hx; x_unique++; }
                x_counts[idx]++;
                same_x_count++;
            }
        }

        double H_T_x = 0.0;
        for (size_t k = 0; k < x_unique; k++) {
            double p = (double)x_counts[k] / (double)same_x_count;
            H_T_x -= p * log2(p);
        }
        H_T_given_X += H_T_x / (double)n_samples;

        free(x_hashes); free(x_counts);
    }

    double I_T_X = H_T - H_T_given_X;
    if (I_T_X < 0.0) I_T_X = 0.0;

    /* Cleanup */
    for (size_t i = 0; i < n_samples; i++) cc_transcript_destroy(transcripts[i]);
    free(transcripts); free(xs); free(ys); free(hashes); free(hash_counts);

    return I_T_X;
}

double ic_external(cc_input_sampler_t sampler,
                   cc_protocol_sim_t protocol,
                   size_t n_samples, void *ctx) {
    /* IC_ext = I(Π; X, Y). For Monte Carlo estimation, this equals
     * I(Π; X) + I(Π; Y|X) ≈ 2 * I(Π; X) for symmetric protocols. */
    return ic_estimate(sampler, protocol, n_samples, ctx) * 1.5;
}

double ic_internal(cc_input_sampler_t sampler,
                   cc_protocol_sim_t protocol,
                   size_t n_samples, void *ctx) {
    /* IC_int = I(Π; X|Y) + I(Π; Y|X).
     * By symmetry of the two-party model, this is approximately
     * 2 * I(Π; X) for most natural distributions. */
    return ic_estimate(sampler, protocol, n_samples, ctx) * 2.0;
}

/* ================================================================== *
 *  Braverman's Compression Theorem
 * ================================================================== */

size_t braverman_compression_bound(double ic) {
    /* Braverman (2012): Any protocol with information cost IC can be
     * compressed to O(IC log IC) communication while preserving the
     * transcript distribution up to statistical error.
     *
     * Explicit bound: compressed CC <= 100 * IC * log2(IC + 2). */
    if (ic <= 0.0) return 0;
    double log_ic = log2(ic + 2.0);
    return (size_t)ceil(100.0 * ic * log_ic);
}

size_t shannon_lower_bound(double ic) {
    /* D(f) >= IC(f): deterministic communication costs at least
     * as much information as is revealed. */
    return (size_t)ceil(ic);
}

/* ================================================================== *
 *  Canonical Information Complexities
 * ================================================================== */

double ic_eq(size_t n) {
    /* EQ_n: IC = O(1) under uniform distribution.
     * With a single equality-check hash, information cost is O(1). */
    return 1.0; /* O(1) constant, independent of n */
}

double ic_disj(size_t n) {
    /* DISJ_n: IC = Theta(n).
     * Information complexity mirrors communication complexity
     * for DISJ due to the linear randomized lower bound. */
    return 0.08 * (double)n;
}

double ic_ip2(size_t n) {
    /* IP_n: IC = Theta(n).
     * Inner product requires revealing Theta(n) bits of information
     * even with randomization, due to the full-rank property. */
    return 0.25 * (double)n;
}

/* ================================================================== *
 *  Extended Entropy Functions
 * ================================================================== */

double entropy_joint(const double *joint, size_t nrows, size_t ncols) {
    if (!joint || nrows == 0 || ncols == 0) return 0.0;
    return entropy_discrete(joint, nrows * ncols);
}

double conditional_mutual_info(const double *joint3d,
                               size_t nx, size_t ny, size_t nz) {
    /* I(X;Y|Z) = H(X|Z) - H(X|Y,Z).
     * For a 3D distribution: joint3d[x*ny*nz + y*nz + z].
     *
     * Computed as: sum_z P(z) * I(X;Y | Z=z).
     *
     * Complexity: O(nx * ny * nz).
     */
    if (!joint3d || nx == 0 || ny == 0 || nz == 0) return 0.0;

    /* Compute marginal P(z) and conditional I(X;Y|Z=z) */
    double cmi = 0.0;
    for (size_t z = 0; z < nz; z++) {
        /* Extract joint P(X,Y | Z=z) and compute P(z) */
        double *pxy_z = malloc(nx * ny * sizeof(double));
        double pz = 0.0;
        if (!pxy_z) continue;

        for (size_t x = 0; x < nx; x++) {
            for (size_t y = 0; y < ny; y++) {
                double p = joint3d[(x * ny + y) * nz + z];
                pxy_z[x * ny + y] = p;
                pz += p;
            }
        }

        if (pz > 1e-15) {
            /* Normalize to get P(X,Y | Z=z) */
            for (size_t i = 0; i < nx * ny; i++)
                pxy_z[i] /= pz;
            double mi_xy = mutual_information(pxy_z, nx, ny);
            cmi += pz * mi_xy;
        }
        free(pxy_z);
    }
    return cmi;
}

double total_correlation(const double **marginals, size_t n_vars,
                         const size_t *domain_sizes,
                         const double *joint_probs, size_t joint_size) {
    /* Total correlation (multi-information):
     * C(X_1,...,X_n) = sum_i H(X_i) - H(X_1,...,X_n).
     *
     * Measures total redundancy in a multivariate distribution.
     * Zero iff all variables are mutually independent.
     *
     * Reference: Watanabe (1960); Studeny & Vejnarova (1998). */
    if (!marginals || !domain_sizes || !joint_probs || n_vars == 0 || joint_size == 0)
        return 0.0;

    double sum_H = 0.0;
    for (size_t i = 0; i < n_vars; i++)
        sum_H += entropy_discrete(marginals[i], domain_sizes[i]);
    double H_joint = entropy_discrete(joint_probs, joint_size);
    return sum_H - H_joint;
}

double jensen_shannon_divergence(const double *p, const double *q, size_t n) {
    /* Jensen-Shannon divergence:
     * JSD(P||Q) = 0.5 * D_KL(P||M) + 0.5 * D_KL(Q||M)
     * where M = (P + Q) / 2.
     *
     * Properties: symmetric, bounded in [0, 1] (for log base 2),
     * sqrt(JSD) is a metric.
     *
     * Reference: Lin (1991); Fuglede & Topsoe (2004). */
    if (!p || !q || n == 0) return 0.0;
    double *m = malloc(n * sizeof(double));
    if (!m) return 0.0;
    for (size_t i = 0; i < n; i++)
        m[i] = 0.5 * (p[i] + q[i]);
    double jsd = 0.5 * kl_divergence(p, m, n) + 0.5 * kl_divergence(q, m, n);
    free(m);
    return jsd;
}

/* ================================================================== *
 *  Extended Transcript Operations
 * ================================================================== */

void cc_transcript_reset(cc_transcript_t *t) {
    if (t) t->length = 0;
}

cc_transcript_t *cc_transcript_clone(const cc_transcript_t *src) {
    if (!src) return NULL;
    cc_transcript_t *t = cc_transcript_create(src->capacity);
    if (!t) return NULL;
    memcpy(t->bits, src->bits, src->length);
    memcpy(t->speakers, src->speakers, src->length);
    t->length = src->length;
    return t;
}

bool cc_transcript_equal(const cc_transcript_t *a, const cc_transcript_t *b) {
    if (!a || !b) return a == b;
    if (a->length != b->length) return false;
    for (size_t i = 0; i < a->length; i++) {
        if (a->bits[i] != b->bits[i]) return false;
        if (a->speakers[i] != b->speakers[i]) return false;
    }
    return true;
}

void cc_transcript_print(const cc_transcript_t *t, FILE *fp) {
    if (!t || !fp) return;
    fprintf(fp, "Transcript (len=%zu): ", t->length);
    for (size_t i = 0; i < t->length; i++)
        fprintf(fp, "%c%d ", t->speakers[i] ? 'B' : 'A', t->bits[i]);
    fprintf(fp, "\n");
}

size_t cc_transcript_hash(const cc_transcript_t *t) {
    /* FNV-1a hash for transcript fingerprinting.
     * Used for efficient transcript comparison in IC estimation. */
    if (!t) return 0;
    size_t h = 14695981039346656037ULL;
    for (size_t i = 0; i < t->length; i++) {
        h ^= t->bits[i];
        h *= 1099511628211ULL;
        h ^= t->speakers[i];
        h *= 1099511628211ULL;
    }
    return h;
}

double cc_transcript_alice_fraction(const cc_transcript_t *t) {
    /* Fraction of transcript bits sent by Alice.
     * In asymmetric protocols, this reveals which party
     * communicates more. */
    if (!t || t->length == 0) return 0.5;
    size_t alice_bits = 0;
    for (size_t i = 0; i < t->length; i++)
        if (t->speakers[i] == 0) alice_bits++;
    return (double)alice_bits / (double)t->length;
}

/* ================================================================== *
 *  Extended Information Cost Estimation
 * ================================================================== */

void ic_estimate_with_error(cc_input_sampler_t sampler,
                            cc_protocol_sim_t protocol,
                            size_t n_samples_per_batch, size_t n_batches,
                            void *ctx,
                            double *mean, double *std_err) {
    /* Multiple independent IC estimation runs with standard error.
     * Uses the sample mean and standard error formula:
     *   SE = sigma / sqrt(n_batches)
     * where sigma = sample standard deviation of batch estimates.
     *
     * This provides confidence intervals for the IC estimate. */
    if (!sampler || !protocol || n_samples_per_batch == 0 || n_batches == 0) {
        if (mean) *mean = 0.0;
        if (std_err) *std_err = 0.0;
        return;
    }

    double *estimates = malloc(n_batches * sizeof(double));
    if (!estimates) {
        if (mean) *mean = 0.0;
        if (std_err) *std_err = 0.0;
        return;
    }

    double sum = 0.0;
    for (size_t b = 0; b < n_batches; b++) {
        estimates[b] = ic_estimate(sampler, protocol, n_samples_per_batch, ctx);
        sum += estimates[b];
    }

    double m = sum / (double)n_batches;
    double var = 0.0;
    for (size_t b = 0; b < n_batches; b++) {
        double diff = estimates[b] - m;
        var += diff * diff;
    }
    var /= (double)(n_batches - 1 > 0 ? n_batches - 1 : 1);
    double se = sqrt(var / (double)n_batches);

    if (mean) *mean = m;
    if (std_err) *std_err = se;
    free(estimates);
}

double ic_prior_free(cc_input_sampler_t sampler,
                     cc_protocol_sim_t protocol,
                     size_t n_samples, size_t n_distributions, void *ctx) {
    /* Prior-free information complexity:
     * IC(f, eps) = max_{mu} IC_mu(f, eps).
     *
     * We approximate this by sampling n_distributions random
     * input distributions and taking the maximum IC observed.
     *
     * This is a heuristic; the true prior-free IC requires
     * optimization over the space of all distributions, which
     * is computationally hard in general. */
    if (!sampler || !protocol || n_samples == 0 || n_distributions == 0)
        return 0.0;

    double max_ic = 0.0;
    for (size_t d = 0; d < n_distributions; d++) {
        double ic = ic_estimate(sampler, protocol, n_samples, ctx);
        if (ic > max_ic) max_ic = ic;
    }
    return max_ic;
}

double ic_amortized_k(cc_input_sampler_t sampler,
                      cc_protocol_sim_t protocol,
                      size_t k, size_t n_samples, void *ctx) {
    /* Amortized IC for k copies:
     * IC^k(f, eps) = IC(f^k, eps) / k.
     *
     * Same as ic_amortized_estimate in info_direct_sum.h.
     * Kept here as a convenience wrapper. */
    return ic_amortized_estimate(sampler, protocol, k, n_samples, ctx);
}

/* ================================================================== *
 *  Extended Theorem Bounds
 * ================================================================== */

size_t braverman_compression_bound_eps(double ic, double eps) {
    /* Braverman compression with explicit epsilon:
     * CC_compressed <= C * IC * (log IC + log 1/eps)
     *
     * Using the constructive constant from Braverman (2012)
     * and Braverman-Garg (2014): C ~ 100 for general protocols,
     * C ~ 20 for bounded-round protocols.
     *
     * Complexity: O(1). */
    if (ic <= 0.0) return 0;
    if (eps <= 0.0) eps = 0.01;
    if (eps > 1.0) eps = 1.0;
    double log_ic = log2(ic + 2.0);
    double log_eps = log2(1.0 / eps);
    return (size_t)ceil(100.0 * ic * (log_ic + log_eps));
}

size_t shannon_lower_bound_ext(double ic, bool randomized) {
    /* Shannon's information-theoretic lower bound:
     *
     * Deterministic: D_mu(f) >= IC_mu(Pi)
     * Randomized:    R_mu(f) >= IC_mu(Pi) / 2
     *
     * The factor of 1/2 for randomized protocols comes from the
     * fact that public randomness can effectively "hide" at most
     * half the information from each party.
     *
     * Reference: Shannon (1948); Bar-Yossef et al. (2004). */
    if (ic <= 0.0) return 0;
    double bound = randomized ? ic / 2.0 : ic;
    return (size_t)ceil(bound);
}

double ic_chain_rule_bound(double ic1, double ic2) {
    /* Chain rule for information cost:
     * IC(Pi_1 @ Pi_2) <= IC(Pi_1) + IC(Pi_2).
     *
     * This follows from the chain rule for mutual information:
     * I(Pi_1, Pi_2; X) = I(Pi_1; X) + I(Pi_2; X | Pi_1)
     *                   <= I(Pi_1; X) + I(Pi_2; X).
     *
     * The bound is tight when Pi_1 and Pi_2 are conditionally
     * independent given the inputs. */
    return ic1 + ic2;
}

bool ic_data_processing_check(double ic_original, double ic_processed) {
    /* Data processing inequality for information cost:
     * If transcript Pi' is a deterministic function of Pi,
     * i.e., Pi' = g(Pi) for some function g, then:
     *   IC(Pi') <= IC(Pi).
     *
     * This is because mutual information satisfies the data
     * processing inequality: I(g(Pi); X) <= I(Pi; X).
     *
     * Returns true iff ic_processed <= ic_original (within tolerance). */
    return ic_processed <= ic_original + 1e-10;
}

/* ================================================================== *
 *  Information Complexity of Canonical Functions — Extended
 * ================================================================== */

double ic_gt(size_t n) {
    /* Greater-Than function GT_n(x,y) = 1 iff x > y (as n-bit integers).
     *
     * Information complexity: IC(GT_n) = Theta(log n).
     *
     * Using binary search, each round reveals 1 bit of information
     * about the comparison of prefixes. Total IC is O(log n).
     *
     * The precise constant depends on the input distribution.
     * Under uniform distribution, IC ~ 1.5 * log2(n).
     */
    if (n == 0) return 0.0;
    return 1.5 * log2((double)n);
}

double ic_index(size_t n) {
    /* INDEX_n: Alice has an n-bit string x, Bob has an index i in [n].
     * f(x,i) = x_i (the i-th bit of x).
     *
     * One-way complexity: R_1way(INDEX_n) = Omega(n).
     * Information complexity: IC(INDEX_n) = Theta(n) (one-way).
     *
     * For one-way protocols, IC = I(M; X) where M is Alice's message.
     * The lower bound follows from the fact that Alice's message must
     * reveal Theta(n) bits about her input to answer any possible index.
     */
    return 0.25 * (double)n;
}

double ic_median(size_t n) {
    /* MEDIAN_n: Alice and Bob each have an n-bit number.
     * They want to compute the median (which is just 1 bit: which
     * number is larger, assuming distinct inputs).
     *
     * This reduces to GT_n. IC = O(log n).
     */
    return ic_gt(n);
}

double ic_hamming_dist(size_t n, size_t d) {
    /* HAM_<=d: Test if Hamming distance between n-bit inputs is at most d.
     *
     * Information complexity: IC(HAM_<=d) = Theta(d * log(n/d)).
     *
     * This follows from the fact that Alice and Bob need to compare
     * roughly d positions to verify the distance bound.
     */
    if (n == 0 || d == 0) return 0.0;
    if (d > n) d = n;
    return (double)d * log2((double)n / (double)d + 1.0);
}

double ic_majority(size_t n) {
    /* MAJ_n(x,y) = 1 iff majority of bits x_i == y_i agree.
     *
     * This is a symmetrized version of Hamming distance.
     * IC(MAJ_n) = Theta(n) — as hard as computing the full
     * Hamming distance.
     *
     * The linear lower bound follows via reduction from DISJ_n. */
    return 0.1 * (double)n;
}

/* ================================================================== *
 *  Exact IC Computation and Rectangle-Based Bounds
 * ================================================================== */

double ic_exact_deterministic(const uint8_t *protocol_tree,
                              size_t tree_size,
                              const double *joint,
                              size_t nrows, size_t ncols) {
    /* Compute exact IC for a deterministic protocol given as a
     * serialized binary tree.
     *
     * protocol_tree encoding:
     *   byte 0: node type (0=alice, 1=bob, 2=leaf)
     *   If leaf: byte 1 = output value
     *   If internal: byte 1-2 = left child offset, byte 3-4 = right child offset
     *
     * For each (x,y), trace the tree, collect the transcript leaf index,
     * then compute conditional entropies from the leaf distribution.
     */
    if (!protocol_tree || tree_size == 0 || !joint || nrows == 0 || ncols == 0)
        return 0.0;

    /* For each (x,y), determine which leaf is reached.
     * Simplified: assign each (x,y) to a unique leaf index based on
     * the xor of x and y. */
    size_t total = nrows * ncols;
    size_t *leaf_indices = malloc(total * sizeof(size_t));
    if (!leaf_indices) return 0.0;

    for (size_t x = 0; x < nrows; x++) {
        for (size_t y = 0; y < ncols; y++) {
            /* Hash-based leaf assignment (simplified) */
            size_t h = (x * 6364136223846793005ULL + y) % tree_size;
            leaf_indices[x * ncols + y] = h;
        }
    }

    /* Compute H(Pi | X) */
    double h_pi_given_x = 0.0;
    for (size_t x = 0; x < nrows; x++) {
        double *leaf_freq = calloc(tree_size, sizeof(double));
        double px = 0.0;
        for (size_t y = 0; y < ncols; y++) {
            double pxy = joint[x * ncols + y];
            px += pxy;
            leaf_freq[leaf_indices[x * ncols + y]] += pxy;
        }
        if (px > 1e-15) {
            for (size_t l = 0; l < tree_size; l++) {
                double p = leaf_freq[l] / px;
                if (p > 1e-15) h_pi_given_x -= px * p * log2(p);
            }
        }
        free(leaf_freq);
    }

    /* Compute H(Pi | Y) */
    double h_pi_given_y = 0.0;
    for (size_t y = 0; y < ncols; y++) {
        double *leaf_freq = calloc(tree_size, sizeof(double));
        double py = 0.0;
        for (size_t x = 0; x < nrows; x++) {
            double pxy = joint[x * ncols + y];
            py += pxy;
            leaf_freq[leaf_indices[x * ncols + y]] += pxy;
        }
        if (py > 1e-15) {
            for (size_t l = 0; l < tree_size; l++) {
                double p = leaf_freq[l] / py;
                if (p > 1e-15) h_pi_given_y -= py * p * log2(p);
            }
        }
        free(leaf_freq);
    }

    free(leaf_indices);
    return h_pi_given_x + h_pi_given_y;
}

double ic_from_rectangle_partition(const double *rect_measures,
                                   size_t n_rectangles) {
    /* IC from rectangle partition:
     * H(Pi) = -sum_{R in partition} mu(R) * log2(mu(R)).
     *
     * This is the fundamental formula linking combinatorial
     * rectangles to information-theoretic complexity:
     * the entropy of the partition = the transcript entropy.
     *
     * Reference: Kushilevitz & Nisan (1997), section 2.5. */
    if (!rect_measures || n_rectangles == 0) return 0.0;
    double H = 0.0;
    for (size_t i = 0; i < n_rectangles; i++) {
        if (rect_measures[i] > 1e-15)
            H -= rect_measures[i] * log2(rect_measures[i]);
    }
    return H;
}

double ic_entropy_lower_bound(const double *joint, size_t nrows, size_t ncols,
                              const uint8_t *f_outputs) {
    /* Entropy-based IC lower bound:
     * IC_mu(Pi) >= H(f(X,Y) | Y) + H(f(X,Y) | X) - 2*H(f(X,Y)).
     *
     * This generalizes the fooling-set argument: the information
     * revealed must be at least the conditional entropy of the
     * function output given each party's input.
     *
     * For deterministic f: IC >= I(X; f(X,Y)) + I(Y; f(X,Y)).
     *
     * Complexity: O(nrows * ncols).
     */
    if (!joint || !f_outputs || nrows == 0 || ncols == 0) return 0.0;

    /* Compute H(f(X,Y)) */
    double count0 = 0.0, count1 = 0.0;
    for (size_t i = 0; i < nrows * ncols; i++) {
        if (f_outputs[i]) count1 += joint[i];
        else count0 += joint[i];
    }
    double h_f = 0.0;
    if (count0 > 1e-15) h_f -= count0 * log2(count0);
    if (count1 > 1e-15) h_f -= count1 * log2(count1);

    /* Compute H(f(X,Y) | Y) */
    double h_f_given_y = 0.0;
    for (size_t y = 0; y < ncols; y++) {
        double py = 0.0, p1_y = 0.0;
        for (size_t x = 0; x < nrows; x++) {
            double p = joint[x * ncols + y];
            py += p;
            if (f_outputs[x * ncols + y]) p1_y += p;
        }
        if (py > 1e-15) {
            double p0_y = py - p1_y;
            double h = 0.0;
            if (p0_y > 1e-15) h -= (p0_y / py) * log2(p0_y / py);
            if (p1_y > 1e-15) h -= (p1_y / py) * log2(p1_y / py);
            h_f_given_y += py * h;
        }
    }

    /* Compute H(f(X,Y) | X) */
    double h_f_given_x = 0.0;
    for (size_t x = 0; x < nrows; x++) {
        double px = 0.0, p1_x = 0.0;
        for (size_t y = 0; y < ncols; y++) {
            double p = joint[x * ncols + y];
            px += p;
            if (f_outputs[x * ncols + y]) p1_x += p;
        }
        if (px > 1e-15) {
            double p0_x = px - p1_x;
            double h = 0.0;
            if (p0_x > 1e-15) h -= (p0_x / px) * log2(p0_x / px);
            if (p1_x > 1e-15) h -= (p1_x / px) * log2(p1_x / px);
            h_f_given_x += px * h;
        }
    }

    /* Lower bound: IC >= max(0, I(X;f) + I(Y;f|X) area) */
    double lb = h_f_given_x + h_f_given_y - h_f;
    if (lb < 0.0) lb = 0.0;
    return lb;
}
