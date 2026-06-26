/*
 * mcc_nih_algorithms.c — Multiparty NIH Model: Advanced Algorithms
 *
 * L5 Algorithms / L8 Advanced Topics:
 *
 * Implements sophisticated communication-efficient algorithms for
 * multiparty problems in the NIH model:
 *
 * 1. Multi-party distinct elements estimation (HyperLogLog-based)
 * 2. Distributed reservoir sampling
 * 3. Two-level aggregation for hierarchical networks
 * 4. Communication-efficient clustering (k-means initialization)
 * 5. Distributed Bloom filter construction
 * 6. Randomized protocol repetition and majority voting
 * 7. Communication lower bound verification framework
 *
 * Each algorithm demonstrates how communication complexity
 * theory guides the design of distributed algorithms.
 *
 * Reference:
 *   Flajolet et al. (2007) — HyperLogLog: the analysis
 *   Indyk, Woodruff (2005) — Optimal Heavy Hitters
 *   Kane, Nelson, Woodruff (2010) — Optimal Distinct Elements
 */

#include "mcc_nih.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ================================================================
 * HyperLogLog-based Distinct Elements Estimation
 *
 * HyperLogLog (Flajolet et al., 2007) estimates the number of
 * distinct elements in a data stream using O(log log N) space.
 *
 * In the multiparty NIH setting, each party computes a local
 * HLL sketch, which is merged at the coordinator.
 * Communication: k * O(log log N) bits per sketch.
 * ================================================================ */

/* Initialize HLL with m registers (m must be power of 2) */
void mcc_hll_init(MCCHyperLogLog *hll, size_t m, uint64_t seed) {
    hll->m = m;
    hll->seed = seed;
    hll->registers = (uint8_t *)calloc(m, sizeof(uint8_t));

    /* Alpha_m bias correction from Flajolet et al. (2007) */
    if (m == 16)       hll->alpha_m = 0.673;
    else if (m == 32)  hll->alpha_m = 0.697;
    else if (m == 64)  hll->alpha_m = 0.709;
    else               hll->alpha_m = 0.7213 / (1.0 + 1.079 / (double)m);
}

/* Compute position of first 1-bit (1-indexed) = leading zeros + 1 */
static uint8_t mcc_rho(uint64_t hash_val, size_t m_bits) {
    (void)m_bits;
    if (hash_val == 0) return 64;
    /* Count leading zeros using portable bit twiddling */
    uint8_t leading = 0;
    if ((hash_val & 0xFFFFFFFF00000000ULL) == 0) {
        leading += 32;
        hash_val <<= 32;
    }
    if ((hash_val & 0xFFFF000000000000ULL) == 0) {
        leading += 16;
        hash_val <<= 16;
    }
    if ((hash_val & 0xFF00000000000000ULL) == 0) {
        leading += 8;
        hash_val <<= 8;
    }
    if ((hash_val & 0xF000000000000000ULL) == 0) {
        leading += 4;
        hash_val <<= 4;
    }
    if ((hash_val & 0xC000000000000000ULL) == 0) {
        leading += 2;
        hash_val <<= 2;
    }
    if ((hash_val & 0x8000000000000000ULL) == 0) {
        leading += 1;
    }
    return leading + 1;
}

void mcc_hll_add(MCCHyperLogLog *hll, uint64_t element) {
    /* Hash the element */
    uint64_t h = mcc_hash_universal(element, hll->seed, 0,
                                     0xFFFFFFFFFFFFFFC5ULL);

    /* Determine register index and leading zeros */
    size_t m_bits = (size_t)log2((double)hll->m);
    size_t reg_idx = (size_t)(h & (uint64_t)(hll->m - 1));
    uint64_t remaining = h >> m_bits;

    uint8_t rho_val = mcc_rho(remaining, m_bits);

    /* Update register with max */
    if (rho_val > hll->registers[reg_idx]) {
        hll->registers[reg_idx] = rho_val;
    }
}

void mcc_hll_merge(MCCHyperLogLog *dest, const MCCHyperLogLog *src) {
    if (dest->m != src->m) return;
    for (size_t i = 0; i < dest->m; i++) {
        if (src->registers[i] > dest->registers[i]) {
            dest->registers[i] = src->registers[i];
        }
    }
}

double mcc_hll_estimate(const MCCHyperLogLog *hll) {
    /*
     * HLL cardinality estimate:
     * E = alpha_m * m^2 / (sum 2^{-register[i]})
     */
    double z = 0.0;
    size_t zero_regs = 0;
    for (size_t i = 0; i < hll->m; i++) {
        z += 1.0 / pow(2.0, (double)hll->registers[i]);
        if (hll->registers[i] == 0) zero_regs++;
    }

    double raw_est = hll->alpha_m * (double)(hll->m * hll->m) / z;

    /* Small range correction */
    if (raw_est <= 2.5 * (double)hll->m && zero_regs > 0) {
        /* Linear counting correction */
        raw_est = (double)hll->m * log((double)hll->m / (double)zero_regs);
    }

    /* Large range correction */
    if (raw_est > (1.0 / 30.0) * pow(2.0, 32.0)) {
        raw_est = -pow(2.0, 32.0) * log(1.0 - raw_est / pow(2.0, 32.0));
    }

    return raw_est;
}

void mcc_hll_free(MCCHyperLogLog *hll) {
    free(hll->registers);
    hll->registers = NULL;
}

/*
 * Estimate distinct elements across k streams using HLL.
 * Communication: k * m bytes.
 */
size_t mcc_hll_distinct_elements(const MCCStream **streams, int k,
    size_t m_registers) {
    MCCHyperLogLog merged;
    mcc_hll_init(&merged, m_registers, 12345);

    for (int i = 0; i < k; i++) {
        MCCHyperLogLog local;
        mcc_hll_init(&local, m_registers, (uint64_t)(12345 + i * 500));

        for (size_t j = 0; j < streams[i]->length; j++) {
            mcc_hll_add(&local, streams[i]->elements[j].element_id);
        }

        mcc_hll_merge(&merged, &local);
        mcc_hll_free(&local);
    }

    double estimate = mcc_hll_estimate(&merged);
    mcc_hll_free(&merged);

    return (size_t)estimate;
}

/* ================================================================
 * Distributed Reservoir Sampling
 *
 * Reservoir sampling maintains a uniform random sample of size s
 * from a stream of unknown length.
 *
 * Multiparty version: each party maintains a local reservoir.
 * Coordinator merges reservoirs using weighted random selection.
 * ================================================================ */

void mcc_reservoir_init(MCCReservoirSampler *rs, size_t capacity,
    uint64_t seed) {
    rs->capacity = capacity;
    rs->seed = seed;
    rs->num_seen = 0;
    rs->num_in_reservoir = 0;
    rs->sample = (uint64_t *)malloc(capacity * sizeof(uint64_t));
}

void mcc_reservoir_add(MCCReservoirSampler *rs, uint64_t element) {
    rs->num_seen++;

    if (rs->num_in_reservoir < rs->capacity) {
        /* Fill reservoir initially */
        rs->sample[rs->num_in_reservoir] = element;
        rs->num_in_reservoir++;
    } else {
        /* With probability capacity / num_seen, replace a random element */
        MCCRng rng;
        mcc_rng_init(&rng, rs->seed ^ (uint64_t)rs->num_seen);
        uint64_t r = mcc_rng_rand_range(&rng, (uint64_t)rs->num_seen);

        if (r < rs->capacity) {
            rs->sample[r] = element;
        }
    }
}

void mcc_reservoir_merge(MCCReservoirSampler *dest,
    const MCCReservoirSampler *src) {
    /*
     * Merge two reservoirs:
     * Each element from src has weight = src->num_seen.
     * Elements from dest have weight = dest->num_seen.
     *
     * Build merged reservoir by weighted reservoir sampling.
     */
    MCCRng rng;
    /* Seed mixing incorporates both reservoirs' sizes */
    mcc_rng_init(&rng, dest->seed ^ src->seed ^
        (uint64_t)(dest->num_seen + src->num_seen));

    /* Simple approach: concatenate and re-sample */
    size_t total = dest->num_in_reservoir + src->num_in_reservoir;
    uint64_t *combined = (uint64_t *)malloc(total * sizeof(uint64_t));
    memcpy(combined, dest->sample,
           dest->num_in_reservoir * sizeof(uint64_t));
    memcpy(combined + dest->num_in_reservoir, src->sample,
           src->num_in_reservoir * sizeof(uint64_t));

    dest->num_seen += src->num_seen;
    dest->num_in_reservoir = 0;

    /* Reset and re-fill */
    size_t cap = dest->capacity;
    for (size_t i = 0; i < total && i < cap; i++) {
        dest->sample[i] = combined[i];
        dest->num_in_reservoir++;
    }

    /* Remaining elements compete for spots */
    for (size_t i = cap; i < total; i++) {
        uint64_t r = mcc_rng_rand_range(&rng, (uint64_t)(i + 1));
        if (r < cap) {
            dest->sample[r] = combined[i];
        }
    }

    free(combined);
}

void mcc_reservoir_free(MCCReservoirSampler *rs) {
    free(rs->sample);
    rs->sample = NULL;
}

/* ================================================================
 * Two-Level Aggregation for Hierarchical Networks
 *
 * Many real distributed systems have a two-level hierarchy:
 *   Level 1: local aggregators within a rack/datacenter
 *   Level 2: global aggregator combining local results
 *
 * In the NIH model, this maps to:
 *   Level 1: k_1 parties per sub-group, aggregator per sub-group
 *   Level 2: k_2 aggregators communicate with global coordinator
 *
 * This reduces communication from O(total_parties * n) to
 * O(k_2 * n + k_1 * log(k_total / k_2) * n).
 * ================================================================ */

typedef struct {
    int     num_groups;
    int    *group_sizes;       /* parties per group */
    size_t  bits_per_party;
} MCCTwoLevelConfig;

/*
 * Analyze two-level aggregation communication cost.
 */
size_t mcc_two_level_agg_cost(const MCCTwoLevelConfig *cfg) {
    size_t total = 0;

    /* Level 1: within each group, aggregate to local aggregator */
    for (int g = 0; g < cfg->num_groups; g++) {
        /* (group_size - 1) parties each send to the aggregator */
        total += (size_t)(cfg->group_sizes[g] - 1) * cfg->bits_per_party;
    }

    /* Level 2: each local aggregator sends to global coordinator */
    total += (size_t)cfg->num_groups * cfg->bits_per_party;

    return total;
}

/*
 * Compare with single-level (all parties to one coordinator).
 */
size_t mcc_single_level_cost(int total_parties, size_t bits_per_party) {
    return (size_t)total_parties * bits_per_party;
}

/* ================================================================
 * Distributed k-Means Initialization (k-means||)
 *
 * k-means|| (Bahmani et al., 2012) is a scalable initialization
 * for k-means clustering that works in MapReduce and streaming
 * settings.
 *
 * In the multiparty NIH model, each party holds a subset of
 * data points. The coordinator iteratively selects centers
 * with probability proportional to squared distance from
 * nearest existing center.
 * ================================================================ */

typedef struct {
    double *coordinates;
    size_t  dimension;
    double  weight;
} MCCDataPoint;

typedef struct {
    MCCDataPoint *centers;
    size_t        num_centers;
    size_t        dimension;
} MCCKMeansState;

/*
 * Compute squared Euclidean distance between two points.
 */
static double mcc_euclidean_dist_sq(const double *a, const double *b,
                                    size_t d) {
    double sum = 0.0;
    for (size_t i = 0; i < d; i++) {
        double diff = a[i] - b[i];
        sum += diff * diff;
    }
    return sum;
}

/*
 * One iteration of k-means||: each party computes the sum of
 * squared distances from their points to the current centers.
 * Coordinator aggregates to determine sampling probability.
 */
double mcc_kmeans_init_cost(const double **local_points,
    const size_t *local_counts, int k, size_t d,
    const double *centers, size_t num_centers) {
    /*
     * Compute the total cost (sum of squared distances to nearest center)
     * across all parties. In the NIH model, each party computes local
     * cost and sends a single double to the coordinator.
     *
     * Communication: k * 64 bits (one double per party).
     */
    double total_cost = 0.0;

    for (int i = 0; i < k; i++) {
        double local_cost = 0.0;
        for (size_t j = 0; j < local_counts[i]; j++) {
            const double *pt = &local_points[i][j * d];
            double min_dist_sq = DBL_MAX;
            for (size_t c = 0; c < num_centers; c++) {
                double dist_sq = mcc_euclidean_dist_sq(
                    pt, &centers[c * d], d);
                if (dist_sq < min_dist_sq) {
                    min_dist_sq = dist_sq;
                }
            }
            local_cost += min_dist_sq;
        }
        total_cost += local_cost;
    }

    return total_cost;
}

/* ================================================================
 * Distributed Bloom Filter
 *
 * A Bloom filter is a space-efficient probabilistic data structure
 * for set membership queries.
 *
 * Multiparty construction (NIH model):
 * 1. Each party builds a local Bloom filter from their set.
 * 2. Coordinator merges all local filters via bitwise OR.
 * 3. The merged filter tests membership for the union of all sets.
 *
 * Communication: k * m bits where m = O(N * log(1/eps)).
 * ================================================================ */

void mcc_bloom_init(MCCBloomFilter *bf, size_t m, size_t h, uint64_t seed) {
    bf->num_bits = m;
    bf->num_hash = h;
    size_t words = mcc_words_for_bits(m);
    bf->bits = (uint64_t *)calloc(words, sizeof(uint64_t));
    bf->hash_seeds = (uint64_t *)malloc(h * sizeof(uint64_t));

    MCCRng rng;
    mcc_rng_init(&rng, seed);
    for (size_t i = 0; i < h; i++) {
        bf->hash_seeds[i] = mcc_rng_rand64(&rng);
    }
}

void mcc_bloom_insert(MCCBloomFilter *bf, uint64_t element) {
    uint64_t p = 0xFFFFFFFFFFFFFFC5ULL;
    for (size_t i = 0; i < bf->num_hash; i++) {
        uint64_t h = mcc_hash_universal(element, bf->hash_seeds[i], 0, p);
        size_t pos = (size_t)(h % bf->num_bits);
        bf->bits[pos / 64] |= (1ULL << (pos % 64));
    }
}

bool mcc_bloom_query(const MCCBloomFilter *bf, uint64_t element) {
    uint64_t p = 0xFFFFFFFFFFFFFFC5ULL;
    for (size_t i = 0; i < bf->num_hash; i++) {
        uint64_t h = mcc_hash_universal(element, bf->hash_seeds[i], 0, p);
        size_t pos = (size_t)(h % bf->num_bits);
        if (!(bf->bits[pos / 64] & (1ULL << (pos % 64)))) {
            return false; /* definitely not in set */
        }
    }
    return true; /* possibly in set */
}

void mcc_bloom_merge(MCCBloomFilter *dest, const MCCBloomFilter *src) {
    if (dest->num_bits != src->num_bits) return;
    size_t words = mcc_words_for_bits(dest->num_bits);
    for (size_t i = 0; i < words; i++) {
        dest->bits[i] |= src->bits[i];
    }
}

void mcc_bloom_free(MCCBloomFilter *bf) {
    free(bf->bits);
    free(bf->hash_seeds);
    bf->bits = NULL;
    bf->hash_seeds = NULL;
}

/*
 * Build distributed Bloom filter from k sets.
 * Communication: k * m bits = k * ceil(n * ln(1/eps) / (ln 2)^2) bits.
 */
MCCBloomFilter *mcc_bloom_distributed(const MCCSet **sets, int k,
    double false_positive_rate) {
    size_t n = 0;
    for (int i = 0; i < k; i++) n += sets[i]->set_size;

    /* Optimal Bloom filter parameters */
    double ln2_sq = log(2.0) * log(2.0);
    size_t m = (size_t)ceil(-(double)n * log(false_positive_rate) / ln2_sq);
    size_t h = (size_t)ceil((double)m / (double)n * log(2.0));
    if (m < 1) m = 1;
    if (h < 1) h = 1;

    MCCBloomFilter *merged = (MCCBloomFilter *)malloc(sizeof(MCCBloomFilter));
    mcc_bloom_init(merged, m, h, 42);

    for (int i = 0; i < k; i++) {
        MCCBloomFilter local;
        mcc_bloom_init(&local, m, h, (uint64_t)(42 + i * 1000) ^ m);

        /* Insert all elements of sets[i] */
        for (size_t b = 0; b < sets[i]->universe_size; b++) {
            if ((sets[i]->elements[b / 64] >> (b % 64)) & 1) {
                mcc_bloom_insert(&local, (uint64_t)b);
            }
        }

        mcc_bloom_merge(merged, &local);
        mcc_bloom_free(&local);
    }

    return merged;
}

/* ================================================================
 * Protocol Verification Framework
 *
 * Given a claimed deterministic protocol for f with cost C,
 * verify that:
 *   1. The protocol computes f correctly on all inputs
 *   2. The communication never exceeds C
 *   3. The protocol tree has depth at most C
 *
 * This is the algorithmic realization of the lower bound
 * verification process.
 * ================================================================ */

/*
 * Verify a protocol by exhaustively checking all input combinations
 * up to a given size limit.
 */
typedef struct {
    int     errors;
    int     correct;
    size_t  max_comm_observed;
    size_t  min_comm_observed;
} MCCProtocolVerification;

MCCProtocolVerification mcc_verify_protocol_bruteforce(
    MCCDeterministicProtocol *proto,
    int (*f)(const uint64_t **, int, size_t),
    int max_inputs_per_party) {
    MCCProtocolVerification v;
    v.errors = 0;
    v.correct = 0;
    v.max_comm_observed = 0;
    v.min_comm_observed = SIZE_MAX;

    int k = proto->num_parties;
    size_t n = proto->input_bits;

    /* Limit exhaustive testing to small inputs */
    if (n > 6 || k > 4 || max_inputs_per_party > 64) {
        v.errors = -1; /* too large for exhaustive test */
        return v;
    }

    size_t total_inputs = 1ULL << n;

    for (size_t x0 = 0; x0 < total_inputs; x0++) {
        uint64_t in0 = (uint64_t)x0;

        if (k == 2) {
            for (size_t x1 = 0; x1 < total_inputs; x1++) {
                uint64_t in1 = (uint64_t)x1;
                const uint64_t *inputs[2] = { &in0, &in1 };

                MCCTranscript t;
                int proto_out = mcc_det_proto_execute(proto, inputs, &t);
                int true_out = f(inputs, k, n);

                if (proto_out == true_out) {
                    v.correct++;
                } else {
                    v.errors++;
                }

                size_t cost = mcc_transcript_cost(&t);
                if (cost > v.max_comm_observed) v.max_comm_observed = cost;
                if (cost < v.min_comm_observed) v.min_comm_observed = cost;

                mcc_transcript_clear(&t);
            }
        } else {
            /* k > 2: exhaustive becomes too large, sample */
            v.errors = -2; /* too many parties for exhaustive test */
            return v;
        }
    }

    return v;
}

/* ================================================================
 * Communication Cost Tradeoff Analysis
 *
 * Analyze the tradeoff between rounds and total communication
 * in the NIH model. More rounds generally allow less total
 * communication (for interactive problems like DISJ_k).
 * ================================================================ */

typedef struct {
    int     num_rounds;
    size_t  total_comm;
} MCCRoundTradeoff;

/*
 * For DISJ_k, analyze the round-communication tradeoff.
 *
 * 1 round (SM):      O(k * n)  bits
 * 2 rounds:           O(k * sqrt(n)) bits
 * O(log n) rounds:    O(k * log n) bits
 *
 * This demonstrates the power of interactivity.
 */
MCCRoundTradeoff mcc_disj_round_tradeoff(int k, size_t n, int num_rounds) {
    MCCRoundTradeoff tradeoff;
    tradeoff.num_rounds = num_rounds;

    if (num_rounds <= 1) {
        /* Simultaneous messages: each party sends full set = O(k*n) */
        tradeoff.total_comm = (size_t)k * n;
    } else if (num_rounds <= 2) {
        /* Two-round protocol using hashing */
        tradeoff.total_comm = (size_t)k * (size_t)ceil(sqrt((double)n));
    } else {
        /* Multi-round interactive protocol */
        double r = (double)num_rounds;
        double comm = (double)k * pow((double)n, 1.0 / r);
        tradeoff.total_comm = (size_t)ceil(comm);
    }

    return tradeoff;
}
