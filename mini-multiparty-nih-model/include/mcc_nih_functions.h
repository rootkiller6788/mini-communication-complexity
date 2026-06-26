/*
 * mcc_nih_functions.h — Multiparty NIH Model: Canonical Functions
 *
 * L5 Algorithms / L6 Canonical Problems
 *
 * This header defines the canonical multiparty functions studied
 * in communication complexity, along with their efficient NIH
 * protocol implementations.
 *
 * Functions covered:
 *   - k-party Set Disjointness (DISJ_k)
 *   - k-party Equality (EQ_k)
 *   - k-party Inner Product (IP_k)
 *   - Generalized Inner Product (GIP_k)
 *   - Frequency Moments (F_0, F_1, F_2, F_inf)
 *   - Heavy Hitters (HH)
 *   - Number of Distinct Elements (NDE)
 *   - Median / Quantile computation
 *   - Set Intersection Size
 *   - Histogram / Frequency Vector
 *
 * Reference:
 *   Kushilevitz & Nisan (1997) — Communication Complexity
 *   Braverman et al. (2013) — Frequency Moments
 *   Alon, Matias, Szegedy (1999) — AMS Sketch
 *   Indyk, Woodruff (2005) — Optimal Heavy Hitters
 */

#ifndef MCC_NIH_FUNCTIONS_H
#define MCC_NIH_FUNCTIONS_H

#include "mcc_nih_types.h"

/* ================================================================
 * k-Party Set Disjointness (DISJ_k)
 * ================================================================ */

/*
 * DISJ_k(x_1, ..., x_k) = 1 iff ∩_{i=1}^k set(x_i) = ∅
 *
 * This is the "big brother" of the 2-party DISJ problem and
 * arguably the most studied multiparty communication problem.
 *
 * NIH complexity: O(k n) protocol exists trivially.
 * Lower bound: Omega(n/k) deterministic, Omega(sqrt(n)) randomized.
 * (Braverman et al., STOC 2013)
 */

/* Compute DISJ_k directly (no communication model — just the function) */
int mcc_disj_k(const uint64_t **set_masks, int k, size_t n_bits);

/* Have all k parties compute DISJ with NIH protocol.
   Returns the result and the transcript. */
int mcc_disj_k_nih_protocol(const MCCSet **sets, int k, MCCTranscript *transcript);

/* k-party Disjointness with simultaneous messages (SM model).
   Each player sends a Bloom-filter-like sketch. */
int mcc_disj_k_sm_protocol(const MCCSet **sets, int k, size_t sketch_bits,
    MCCTranscript *transcript);

/* Compute DISJ_k cost lower bound via fooling set method */
size_t mcc_disj_k_fooling_lower_bound(int k, size_t n);

/* ================================================================
 * k-Party Equality (EQ_k)
 * ================================================================ */

/*
 * EQ_k(x_1, ..., x_k) = 1 iff x_1 = x_2 = ... = x_k
 *
 * Randomized complexity: O(log n) in NIH model via fingerprinting.
 * Deterministic complexity: Theta(n) if k > 2.
 */

/* Compute EQ_k directly */
int mcc_eq_k(const uint64_t **inputs, int k, size_t n_bits);

/* Randomized NIH protocol for EQ_k using Rabin-Karp fingerprinting */
int mcc_eq_k_rand_protocol(const uint64_t **inputs, int k, size_t n_bits,
    uint64_t prime, MCCTranscript *transcript);

/* Deterministic NIH protocol for EQ_k */
int mcc_eq_k_det_protocol(const uint64_t **inputs, int k, size_t n_bits,
    MCCTranscript *transcript);

/* ================================================================
 * k-Party Inner Product (IP_k)
 * ================================================================ */

/*
 * IP_k(x_1, ..., x_k) = sum_{j=1}^n Π_{i=1}^k x_{i,j}  (mod 2)
 *
 * When k=2: IP_2(x,y) = Σ x_j y_j (mod 2)
 * When k=3: IP_3(x,y,z) = Σ x_j y_j z_j (mod 2)
 *
 * IP_k requires Omega(n) communication in both deterministic
 * and randomized settings (even for k=2).
 */

/* Compute IP_k directly */
int mcc_ip_k(const uint64_t **inputs, int k, size_t n_bits);

/* Deterministic NIH protocol for IP_k */
int mcc_ip_k_det_protocol(const uint64_t **inputs, int k, size_t n_bits,
    MCCTranscript *transcript);

/* ================================================================
 * Generalized Inner Product (GIP_k)
 * ================================================================ */

/*
 * GIP_k(x_1, ..., x_k) = sum_{j=1}^n Π_{i=1}^k x_{i,j}  (mod p)
 *
 * Arithmetic over GF(p). The standard IP is GIP with p=2.
 * GIP is a fundamental complete problem for multiparty communication.
 */

/* Compute GIP_k over GF(p) */
int mcc_gip_k(const uint64_t **inputs, int k, size_t n_bits, int p);

/* NIH protocol for GIP_k */
int mcc_gip_k_protocol(const uint64_t **inputs, int k, size_t n_bits,
    int p, MCCTranscript *transcript);

/* ================================================================
 * Frequency Moments (F_0, F_1, F_2, F_∞)
 * ================================================================ */

/*
 * In the multiparty streaming model, each of k parties holds
 * a stream of elements. The combined stream length is m.
 *
 * F_0 = number of distinct elements
 * F_1 = total frequency (sum of counts)
 * F_2 = second moment (sum of squared counts)
 * F_∞ = maximum frequency (heavy hitter count)
 */

/* Data point in a stream */
typedef struct {
    uint64_t  element_id;
    int64_t   value;
} MCCStreamElement;

/* A stream (one party's data) */
typedef struct {
    MCCStreamElement *elements;
    size_t            length;
    size_t            capacity;
    uint64_t           party_id;
} MCCStream;

/* Stream operations */
void mcc_stream_init(MCCStream *stream, int party_id);
void mcc_stream_add(MCCStream *stream, uint64_t element, int64_t value);
size_t mcc_stream_length(const MCCStream *stream);

/* Compute F_0 (distinct elements) across k streams */
size_t mcc_f0_compute(const MCCStream **streams, int k);

/* Compute F_1 (total count) across k streams */
int64_t mcc_f1_compute(const MCCStream **streams, int k);

/* Compute F_2 (second frequency moment) across k streams */
double mcc_f2_compute(const MCCStream **streams, int k);

/* Compute F_inf (maximum frequency) across k streams */
int64_t mcc_finf_compute(const MCCStream **streams, int k);

/* ================================================================
 * AMS Sketch (Alon-Matias-Szegedy) for F_2 estimation
 * ================================================================ */

/*
 * The AMS sketch uses 4-wise independent hash functions
 * to estimate F_2 with O(1/eps^2) space and communication.
 * Each party computes a local sketch, then sketches are combined.
 */

/* AMS Sketch data structure */
typedef struct {
    int64_t  *counters;       /* array of counters */
    size_t    num_counters;   /* t = O(1/eps^2) */
    uint64_t *hash_seeds;     /* seeds for 4-wise independent hash */
    size_t    num_hash;
} MCCAMSSketch;

/* Initialize AMS sketch */
void mcc_ams_sketch_init(MCCAMSSketch *sketch, size_t num_counters, uint64_t seed);

/* Process a stream element into the sketch */
void mcc_ams_sketch_update(MCCAMSSketch *sketch, uint64_t element, int64_t count);

/* Merge another sketch into this one (additive merging) */
void mcc_ams_sketch_merge(MCCAMSSketch *dest, const MCCAMSSketch *src);

/* Estimate F_2 from the merged sketch */
double mcc_ams_sketch_estimate(const MCCAMSSketch *sketch);

/* Free AMS sketch */
void mcc_ams_sketch_free(MCCAMSSketch *sketch);

/* ================================================================
 * Count-Min Sketch for Heavy Hitters and Frequency Estimation
 * ================================================================ */

/*
 * Count-Min sketch: O(1/eps * log(1/delta)) space.
 * Each party computes local sketch, then sketches are merged
 * via entrywise addition (linear sketch property).
 */

/* Count-Min Sketch parameters */
typedef struct {
    size_t    depth;           /* d = log(1/delta) */
    size_t    width;           /* w = e/eps */
    int64_t **table;           /* d × w table */
    uint64_t *hash_a;          /* hash parameters: a_i */
    uint64_t *hash_b;          /* hash parameters: b_i */
    uint64_t  prime;           /* large prime for hashing */
} MCCCountMinSketch;

/* Initialize Count-Min sketch */
void mcc_countmin_init(MCCCountMinSketch *cm, double eps, double delta,
    uint64_t prime, uint64_t seed);

/* Update with element */
void mcc_countmin_update(MCCCountMinSketch *cm, uint64_t element, int64_t count);

/* Query estimated frequency of an element */
int64_t mcc_countmin_query(const MCCCountMinSketch *cm, uint64_t element);

/* Merge two Count-Min sketches */
void mcc_countmin_merge(MCCCountMinSketch *dest, const MCCCountMinSketch *src);

/* Find heavy hitters (elements with freq > phi * F_1) */
typedef struct {
    uint64_t element;
    int64_t  freq_estimate;
} MCCHeavyHitter;

MCCHeavyHitter *mcc_heavy_hitters_find(const MCCCountMinSketch *cm,
    const MCCStream **streams, int k, double phi, size_t *num_hitters);

/* Free Count-Min sketch */
void mcc_countmin_free(MCCCountMinSketch *cm);

/* ================================================================
 * Set Intersection Size (Multi-party)
 * ================================================================ */

/*
 * k-party Set Intersection Size:
 *   SIS_k(x_1,...,x_k) = |∩_{i=1}^k set(x_i)|
 *
 * NIH protocol using hashing to estimate intersection size.
 */

int64_t mcc_set_intersection_size(const MCCSet **sets, int k);

/* Approximate intersection size estimation */
double mcc_set_intersection_estimate(const MCCSet **sets, int k,
    size_t num_hash_funcs, double eps);

/* ================================================================
 * Median and Quantile Computation
 * ================================================================ */

/*
 * k-party median: each party holds a sorted list of numbers.
 * Goal: find the median of the union of all lists.
 *
 * NIH protocol: binary search with rank queries.
 * Uses coordinator model for efficiency.
 */

/* Find median across k sorted arrays */
int64_t mcc_kparty_median(const int64_t **sorted_arrays,
    const size_t *lengths, int k);

/* Find arbitrary quantile (0<phi<1) */
int64_t mcc_kparty_quantile(const int64_t **sorted_arrays,
    const size_t *lengths, int k, double phi);

/* ================================================================
 * Histogram / Frequency Vector
 * ================================================================ */

/*
 * Each party holds a frequency vector over [N].
 * Goal: compute the sum of all frequency vectors.
 */

/* Frequency vector */
typedef struct {
    int64_t *freqs;
    size_t   domain_size;
} MCCFreqVector;

/* Allocate frequency vector */
MCCFreqVector *mcc_freq_vector_alloc(size_t domain_size);

/* Set frequency of an element */
void mcc_freq_vector_set(MCCFreqVector *fv, size_t idx, int64_t val);

/* Get frequency */
int64_t mcc_freq_vector_get(const MCCFreqVector *fv, size_t idx);

/* Add two frequency vectors (componentwise) */
void mcc_freq_vector_add(MCCFreqVector *dest, const MCCFreqVector *src);

/* Compute aggregate frequency vector across k parties */
MCCFreqVector *mcc_aggregate_freq_vectors(const MCCFreqVector **vectors, int k);

/* Free frequency vector */
void mcc_freq_vector_free(MCCFreqVector *fv);

/* ================================================================
 * HyperLogLog Sketch for Distinct Elements
 * ================================================================ */

typedef struct {
    uint8_t *registers;
    size_t   m;
    double   alpha_m;
    uint64_t seed;
} MCCHyperLogLog;

void mcc_hll_init(MCCHyperLogLog *hll, size_t m, uint64_t seed);
void mcc_hll_add(MCCHyperLogLog *hll, uint64_t element);
void mcc_hll_merge(MCCHyperLogLog *dest, const MCCHyperLogLog *src);
double mcc_hll_estimate(const MCCHyperLogLog *hll);
void mcc_hll_free(MCCHyperLogLog *hll);
size_t mcc_hll_distinct_elements(const MCCStream **streams, int k,
    size_t m_registers);

/* ================================================================
 * Distributed Reservoir Sampling
 * ================================================================ */

typedef struct {
    uint64_t *sample;
    size_t    capacity;
    size_t    num_seen;
    size_t    num_in_reservoir;
    uint64_t  seed;
} MCCReservoirSampler;

void mcc_reservoir_init(MCCReservoirSampler *rs, size_t capacity,
    uint64_t seed);
void mcc_reservoir_add(MCCReservoirSampler *rs, uint64_t element);
void mcc_reservoir_merge(MCCReservoirSampler *dest,
    const MCCReservoirSampler *src);
void mcc_reservoir_free(MCCReservoirSampler *rs);

/* ================================================================
 * Distributed Bloom Filter
 * ================================================================ */

typedef struct {
    uint64_t *bits;
    size_t    num_bits;
    size_t    num_hash;
    uint64_t *hash_seeds;
} MCCBloomFilter;

void mcc_bloom_init(MCCBloomFilter *bf, size_t m, size_t h, uint64_t seed);
void mcc_bloom_insert(MCCBloomFilter *bf, uint64_t element);
bool mcc_bloom_query(const MCCBloomFilter *bf, uint64_t element);
void mcc_bloom_merge(MCCBloomFilter *dest, const MCCBloomFilter *src);
void mcc_bloom_free(MCCBloomFilter *bf);
MCCBloomFilter *mcc_bloom_distributed(const MCCSet **sets, int k,
    double false_positive_rate);

/* ================================================================
 * k-Means || Clustering (Distributed)
 * ================================================================ */

double mcc_kmeans_init_cost(const double **local_points,
    const size_t *local_counts, int k, size_t d,
    const double *centers, size_t num_centers);

#endif /* MCC_NIH_FUNCTIONS_H */
