/*
 * mcc_nih_applications.c — Multiparty NIH Model: Real-World Applications
 *
 * L7 Applications:
 *   1. Distributed Database Join Optimization
 *   2. Multi-site Network Traffic Monitoring
 *   3. Federated Learning Communication Minimization
 *   4. Sensor Network Aggregation (Smart Grid)
 *
 * Each application demonstrates how the NIH communication model
 * maps to real distributed computing scenarios and how communication
 * complexity analysis guides system design.
 *
 * Reference:
 *   Kairouz et al. (2021) — Advances and Open Problems in Federated Learning
 *   Cormode et al. (2012) — Synopses for Massive Data
 *   Alon, Gibbons, Matias, Szegedy (2002) — Tracking Join and Self-join Sizes
 */

#include "mcc_nih.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ================================================================
 * 1. Distributed Database Join
 * ================================================================ */

void mcc_relation_init(MCCRelationFragment *rel, int server_id) {
    rel->server_id = server_id;
    rel->tuples = NULL;
    rel->num_tuples = 0;
    rel->capacity = 0;
}

void mcc_relation_add(MCCRelationFragment *rel, const MCCDatabaseTuple *tuple) {
    if (rel->num_tuples >= rel->capacity) {
        size_t new_cap = rel->capacity == 0 ? 32 : rel->capacity * 2;
        rel->tuples = (MCCDatabaseTuple *)realloc(rel->tuples,
            new_cap * sizeof(MCCDatabaseTuple));
        rel->capacity = new_cap;
    }
    memcpy(&rel->tuples[rel->num_tuples], tuple, sizeof(MCCDatabaseTuple));
    rel->num_tuples++;
}

size_t mcc_relation_size(const MCCRelationFragment *rel) {
    return rel->num_tuples;
}

int64_t mcc_distributed_join_exact(const MCCRelationFragment **fragments, int k) {
    /*
     * Exact distributed join: collect all tuples at a coordinator
     * and compute the equi-join count.
     *
     * Communication: sum_i |R_i| * tuple_size bits.
     * This is the full-communication baseline.
     */
    if (k < 1 || !fragments) return 0;

    /* Collect all tuples */
    size_t total = 0;
    for (int i = 0; i < k; i++) total += fragments[i]->num_tuples;

    MCCDatabaseTuple *all = (MCCDatabaseTuple *)malloc(
        total * sizeof(MCCDatabaseTuple));
    size_t idx = 0;
    for (int i = 0; i < k; i++) {
        memcpy(&all[idx], fragments[i]->tuples,
               fragments[i]->num_tuples * sizeof(MCCDatabaseTuple));
        idx += fragments[i]->num_tuples;
    }

    /* Compute self-join: count pairs with matching keys */
    int64_t join_count = 0;
    for (size_t i = 0; i < total; i++) {
        for (size_t j = i + 1; j < total; j++) {
            if (all[i].key == all[j].key) {
                join_count++;
            }
        }
    }

    free(all);
    return join_count;
}

int64_t mcc_distributed_join_count(const MCCRelationFragment **fragments,
    int k, double eps, double delta) {
    /*
     * Approximate join count using Count-Min sketch.
     *
     * Each server builds a local CM sketch of its tuples' keys.
     * Sketches are sent to coordinator and merged.
     * Join count = sum over frequent keys of (freq choose 2).
     *
     * Communication: k * O(1/eps * log(1/delta)) counters.
     * This is independent of data size!
     */
    if (k < 1 || !fragments) return 0;

    uint64_t prime = 0xFFFFFFFFFFFFFFC5ULL;

    /* Create merged sketch */
    MCCCountMinSketch merged;
    mcc_countmin_init(&merged, eps, delta, prime, 42);

    /* Build and merge local sketches */
    for (int i = 0; i < k; i++) {
        MCCCountMinSketch local;
        mcc_countmin_init(&local, eps, delta, prime,
                          (uint64_t)(42 + i * 100));

        for (size_t j = 0; j < fragments[i]->num_tuples; j++) {
            mcc_countmin_update(&local,
                (uint64_t)fragments[i]->tuples[j].key, 1);
        }

        mcc_countmin_merge(&merged, &local);
        mcc_countmin_free(&local);
    }

    /*
     * Estimate join count from frequency estimates.
     * For each key with estimated frequency f_hat,
     * contribution = f_hat * (f_hat - 1) / 2.
     *
     * Since we don't know which keys are present,
     * we estimate using the total sum of frequencies:
     * sum(f^2) = F_2; join count ≈ (F_2 - F_1) / 2
     */
    int64_t total_freq = 0;
    for (int i = 0; i < k; i++) {
        total_freq += (int64_t)fragments[i]->num_tuples;
    }

    /* Estimate F_2 using merged CM sketch */
    double f2_est = 0.0;
    for (size_t d = 0; d < merged.depth; d++) {
        double row_sum_sq = 0.0;
        for (size_t w = 0; w < merged.width; w++) {
            double c = (double)merged.table[d][w];
            row_sum_sq += c * c;
        }
        f2_est += row_sum_sq / (double)merged.width;
    }
    f2_est /= (double)merged.depth;

    mcc_countmin_free(&merged);

    /* join count estimate */
    double join_est = (f2_est - (double)total_freq) / 2.0;
    if (join_est < 0) join_est = 0;

    return (int64_t)join_est;
}

double mcc_distributed_join_ams(const MCCRelationFragment **fragments,
    int k, size_t sketch_size) {
    /*
     * Estimate join count using AMS sketch (self-join size = F_2).
     */
    if (k < 1 || !fragments) return 0.0;

    MCCAMSSketch merged;
    mcc_ams_sketch_init(&merged, sketch_size, 42);

    for (int i = 0; i < k; i++) {
        MCCAMSSketch local;
        mcc_ams_sketch_init(&local, sketch_size, (uint64_t)(42 + i * 100));

        for (size_t j = 0; j < fragments[i]->num_tuples; j++) {
            mcc_ams_sketch_update(&local,
                (uint64_t)fragments[i]->tuples[j].key, 1);
        }

        mcc_ams_sketch_merge(&merged, &local);
        mcc_ams_sketch_free(&local);
    }

    double f2 = mcc_ams_sketch_estimate(&merged);
    mcc_ams_sketch_free(&merged);

    /* Self-join = sum (f_i choose 2) ≈ (F_2 - F_1) / 2 */
    int64_t f1 = 0;
    for (int i = 0; i < k; i++) {
        f1 += (int64_t)fragments[i]->num_tuples;
    }

    double join_est = (f2 - (double)f1) / 2.0;
    return join_est > 0.0 ? join_est : 0.0;
}

/* ================================================================
 * 2. Network Traffic Monitoring (Multi-Site)
 * ================================================================ */

void mcc_traffic_monitor_init(MCCTrafficMonitor *mon, int site_id,
    const char *name, size_t capacity, double sampling_rate) {
    mon->site_id = site_id;
    strncpy(mon->site_name, name, sizeof(mon->site_name) - 1);
    mon->site_name[sizeof(mon->site_name) - 1] = '\0';
    mon->max_records = capacity;
    mon->num_records = 0;
    mon->sampling_rate = sampling_rate;
    mon->records = (MCCFlowRecord *)malloc(capacity * sizeof(MCCFlowRecord));
}

void mcc_traffic_monitor_add_record(MCCTrafficMonitor *mon,
    const MCCFlowRecord *record) {
    if (mon->num_records >= mon->max_records) return;
    memcpy(&mon->records[mon->num_records], record, sizeof(MCCFlowRecord));
    mon->num_records++;
}

MCCGlobalHeavyHitter *mcc_traffic_detect_heavy_hitters(
    const MCCTrafficMonitor **monitors, int k, double phi,
    size_t *num_hitters) {
    /*
     * Detect heavy hitter flows across all monitoring sites.
     *
     * Uses Count-Min sketch: each site computes a local sketch,
     * coordinator merges all sketches, then identifies flows
     * exceeding phi fraction of total traffic.
     *
     * Communication: k * O(1/eps * log(1/delta)) * 64 bits.
     */
    double eps = phi / 2.0;  /* for Count-Min guarantee */
    double delta = 0.01;
    uint64_t prime = 0xFFFFFFFFFFFFFFC5ULL;

    MCCCountMinSketch merged;
    mcc_countmin_init(&merged, eps, delta, prime, 12345);

    uint64_t total_bytes = 0;

    for (int i = 0; i < k; i++) {
        MCCCountMinSketch local;
        mcc_countmin_init(&local, eps, delta, prime,
                          (uint64_t)(12345 + i * 200));

        for (size_t j = 0; j < monitors[i]->num_records; j++) {
            MCCFlowRecord *rec = &monitors[i]->records[j];
            mcc_countmin_update(&local, rec->flow_id,
                                (int64_t)rec->byte_count);
            total_bytes += rec->byte_count;
        }

        mcc_countmin_merge(&merged, &local);
        mcc_countmin_free(&local);
    }

    uint64_t threshold = (uint64_t)((double)total_bytes * phi);

    /*
     * Find heavy hitters: scan all unique flow_ids observed
     * and check estimated frequency against threshold.
     */
    size_t total_flows = 0;
    for (int i = 0; i < k; i++) {
        total_flows += monitors[i]->num_records;
    }

    /* Collect unique flow IDs */
    typedef struct { uint64_t id; } FlowEntry;
    FlowEntry *flows = (FlowEntry *)malloc(total_flows * sizeof(FlowEntry));
    size_t flow_idx = 0;
    for (int i = 0; i < k; i++) {
        for (size_t j = 0; j < monitors[i]->num_records; j++) {
            flows[flow_idx].id = monitors[i]->records[j].flow_id;
            flow_idx++;
        }
    }

    /* Sort and deduplicate */
    int cmp_flow(const void *a, const void *b) {
        const FlowEntry *fa = (const FlowEntry *)a;
        const FlowEntry *fb = (const FlowEntry *)b;
        if (fa->id < fb->id) return -1;
        if (fa->id > fb->id) return 1;
        return 0;
    }
    qsort(flows, total_flows, sizeof(FlowEntry), cmp_flow);

    size_t unique = 0;
    for (size_t i = 0; i < total_flows; i++) {
        if (i == 0 || flows[i].id != flows[i - 1].id) {
            flows[unique].id = flows[i].id;
            unique++;
        }
    }

    /* Check each unique flow */
    MCCGlobalHeavyHitter *hitters = (MCCGlobalHeavyHitter *)malloc(
        unique * sizeof(MCCGlobalHeavyHitter));
    *num_hitters = 0;
    for (size_t i = 0; i < unique; i++) {
        int64_t est = mcc_countmin_query(&merged, flows[i].id);
        uint64_t est_bytes = (uint64_t)est;
        if (est_bytes >= threshold) {
            hitters[*num_hitters].flow_id = flows[i].id;
            hitters[*num_hitters].total_bytes = est_bytes;
            hitters[*num_hitters].fraction = (double)est_bytes / (double)total_bytes;
            hitters[*num_hitters].num_sites_present = 0;
            /* Count sites where this flow appears */
            for (int s = 0; s < k; s++) {
                for (size_t j = 0; j < monitors[s]->num_records; j++) {
                    if (monitors[s]->records[j].flow_id == flows[i].id) {
                        hitters[*num_hitters].num_sites_present++;
                        break;
                    }
                }
            }
            (*num_hitters)++;
        }
    }

    free(flows);
    mcc_countmin_free(&merged);

    return hitters;
}

uint64_t mcc_traffic_total_volume(const MCCTrafficMonitor **monitors, int k) {
    uint64_t total = 0;
    for (int i = 0; i < k; i++) {
        for (size_t j = 0; j < monitors[i]->num_records; j++) {
            total += monitors[i]->records[j].byte_count;
        }
    }
    return total;
}

double mcc_traffic_entropy(const MCCTrafficMonitor **monitors, int k) {
    /*
     * Compute entropy of traffic distribution:
     * H = -sum p_i * log_2(p_i)
     * where p_i = bytes_of_flow_i / total_bytes.
     *
     * High entropy = diverse traffic (normal).
     * Low entropy = concentrated traffic (potential DDoS).
     */
    uint64_t total = mcc_traffic_total_volume(monitors, k);
    if (total == 0) return 0.0;

    /* Collect flow-ID → total bytes mapping */
    size_t cap = 64;
    size_t n_flows = 0;
    uint64_t *flow_ids = (uint64_t *)malloc(cap * sizeof(uint64_t));
    uint64_t *flow_bytes = (uint64_t *)calloc(cap, sizeof(uint64_t));

    for (int i = 0; i < k; i++) {
        for (size_t j = 0; j < monitors[i]->num_records; j++) {
            uint64_t fid = monitors[i]->records[j].flow_id;
            uint64_t b = monitors[i]->records[j].byte_count;

            /* Find or add flow */
            bool found = false;
            for (size_t f = 0; f < n_flows; f++) {
                if (flow_ids[f] == fid) {
                    flow_bytes[f] += b;
                    found = true;
                    break;
                }
            }
            if (!found) {
                if (n_flows >= cap) {
                    cap *= 2;
                    flow_ids = (uint64_t *)realloc(flow_ids,
                        cap * sizeof(uint64_t));
                    flow_bytes = (uint64_t *)realloc(flow_bytes,
                        cap * sizeof(uint64_t));
                    /* Zero the new portion */
                    memset(flow_ids + n_flows, 0,
                           (cap - n_flows) * sizeof(uint64_t));
                    memset(flow_bytes + n_flows, 0,
                           (cap - n_flows) * sizeof(uint64_t));
                }
                flow_ids[n_flows] = fid;
                flow_bytes[n_flows] = b;
                n_flows++;
            }
        }
    }

    double entropy = 0.0;
    for (size_t f = 0; f < n_flows; f++) {
        double p = (double)flow_bytes[f] / (double)total;
        if (p > 0.0) {
            entropy -= p * log2(p);
        }
    }

    free(flow_ids);
    free(flow_bytes);
    return entropy;
}

/* ================================================================
 * 3. Federated Learning Communication
 * ================================================================ */

void mcc_gradient_init(MCCGradientVector *gv, size_t dimension, int client_id) {
    gv->dimension = dimension;
    gv->client_id = client_id;
    gv->num_samples = 0;
    gv->values = (double *)calloc(dimension, sizeof(double));
}

void mcc_gradient_set(MCCGradientVector *gv, size_t idx, double value) {
    if (idx < gv->dimension) gv->values[idx] = value;
}

double mcc_gradient_get(const MCCGradientVector *gv, size_t idx) {
    if (idx < gv->dimension) return gv->values[idx];
    return 0.0;
}

MCCGradientVector *mcc_fedavg_compute(const MCCGradientVector **gradients, int k) {
    if (k < 1 || !gradients || !gradients[0]) return NULL;

    size_t d = gradients[0]->dimension;
    MCCGradientVector *avg = (MCCGradientVector *)malloc(
        sizeof(MCCGradientVector));
    avg->dimension = d;
    avg->client_id = -1;
    avg->num_samples = 0;
    avg->values = (double *)calloc(d, sizeof(double));

    size_t total_samples = 0;
    for (int i = 0; i < k; i++) {
        total_samples += gradients[i]->num_samples;
    }

    for (int i = 0; i < k; i++) {
        double weight = (total_samples > 0)
            ? (double)gradients[i]->num_samples / (double)total_samples
            : 1.0 / (double)k;
        for (size_t j = 0; j < d; j++) {
            avg->values[j] += weight * gradients[i]->values[j];
        }
    }

    avg->num_samples = total_samples;
    return avg;
}

void mcc_gradient_compress_topk(MCCGradientVector *gv, size_t k_keep) {
    if (k_keep >= gv->dimension) return;

    /*
     * Sparsification: keep only the k_keep largest entries by magnitude.
     * Zero out all others.
     */
    typedef struct { size_t idx; double val; } IndexedVal;
    IndexedVal *entries = (IndexedVal *)malloc(
        gv->dimension * sizeof(IndexedVal));
    for (size_t i = 0; i < gv->dimension; i++) {
        entries[i].idx = i;
        entries[i].val = fabs(gv->values[i]);
    }

    /* Sort by absolute value descending */
    int cmp_desc(const void *a, const void *b) {
        const IndexedVal *va = (const IndexedVal *)a;
        const IndexedVal *vb = (const IndexedVal *)b;
        if (va->val < vb->val) return 1;
        if (va->val > vb->val) return -1;
        return 0;
    }
    qsort(entries, gv->dimension, sizeof(IndexedVal), cmp_desc);

    /* Keep top k_keep, zero rest */
    double *new_vals = (double *)calloc(gv->dimension, sizeof(double));
    for (size_t i = 0; i < k_keep && i < gv->dimension; i++) {
        new_vals[entries[i].idx] = gv->values[entries[i].idx];
    }
    free(gv->values);
    gv->values = new_vals;
    free(entries);
}

void mcc_gradient_compress_random(MCCGradientVector *gv, double keep_prob,
    uint64_t seed) {
    /*
     * Random sparsification: each coordinate is kept
     * independently with probability keep_prob.
     * Expected sparsity = keep_prob * dimension.
     */
    MCCRng rng;
    mcc_rng_init(&rng, seed);

    for (size_t i = 0; i < gv->dimension; i++) {
        double r = (double)mcc_rng_rand64(&rng) / (double)UINT64_MAX;
        if (r > keep_prob) {
            gv->values[i] = 0.0;
        }
    }
}

void mcc_gradient_quantize(MCCGradientVector *gv, int bits) {
    /*
     * Gradient quantization: reduce each coordinate to b bits.
     * Uses stochastic rounding for unbiased estimates.
     */
    if (bits >= 64) return;
    if (bits < 1) bits = 1;

    double max_val = 0.0;
    for (size_t i = 0; i < gv->dimension; i++) {
        double a = fabs(gv->values[i]);
        if (a > max_val) max_val = a;
    }
    if (max_val == 0.0) return;

    double scale = (double)((1ULL << (bits - 1)) - 1) / max_val;

    MCCRng rng;
    mcc_rng_init(&rng, (uint64_t)(gv->client_id * 0x9e3779b9ULL));

    for (size_t i = 0; i < gv->dimension; i++) {
        double q = gv->values[i] * scale;
        /* Stochastic rounding */
        double floor_val = floor(q);
        double prob_up = q - floor_val;
        double r = (double)mcc_rng_rand64(&rng) / (double)UINT64_MAX;
        double quantized = (r < prob_up) ? ceil(q) : floor_val;
        gv->values[i] = quantized / scale;
    }
}

size_t mcc_fedavg_communication_cost(size_t dimension, int num_clients,
    int bits_per_entry) {
    /*
     * Communication cost for one round of FedAvg:
     * - Each client uploads: dimension * bits_per_entry bits
     * - Server downloads: dimension * bits_per_entry bits (broadcast)
     * Total upload: num_clients * d * b bits
     *
     * With compression (top-k sparsification):
     * Upload reduces to num_clients * k_keep * (bits + log(d)) bits.
     */
    return dimension * (size_t)num_clients * (size_t)bits_per_entry;
}

double mcc_gradient_norm(const MCCGradientVector *gv) {
    double sum_sq = 0.0;
    for (size_t i = 0; i < gv->dimension; i++) {
        sum_sq += gv->values[i] * gv->values[i];
    }
    return sqrt(sum_sq);
}

/* ================================================================
 * 4. Sensor Network Aggregation
 * ================================================================ */

void mcc_sensor_init(MCCSensorNode *node, int id, const char *location,
    size_t capacity) {
    node->sensor_id = id;
    strncpy(node->location, location, sizeof(node->location) - 1);
    node->location[sizeof(node->location) - 1] = '\0';
    node->max_readings = capacity;
    node->num_readings = 0;
    node->readings = (MCCSensorReading *)malloc(
        capacity * sizeof(MCCSensorReading));
}

void mcc_sensor_add_reading(MCCSensorNode *node,
    const MCCSensorReading *reading) {
    if (node->num_readings >= node->max_readings) return;
    memcpy(&node->readings[node->num_readings], reading,
           sizeof(MCCSensorReading));
    node->num_readings++;
}

MCCAggregateResult mcc_sensor_aggregate(const MCCSensorNode **sensors, int k) {
    MCCAggregateResult result;
    memset(&result, 0, sizeof(result));
    result.num_sensors = k;

    double sum_temp = 0.0, sum_hum = 0.0, sum_volt = 0.0;
    double max_temp = -DBL_MAX, min_temp = DBL_MAX;
    double sum_sq_temp = 0.0;
    int total_readings = 0;
    int total_anomalies = 0;

    for (int i = 0; i < k; i++) {
        for (size_t j = 0; j < sensors[i]->num_readings; j++) {
            const MCCSensorReading *r = &sensors[i]->readings[j];

            double t = r->temperature;
            sum_temp += t;
            sum_sq_temp += t * t;
            if (t > max_temp) max_temp = t;
            if (t < min_temp) min_temp = t;

            sum_hum += r->humidity;
            sum_volt += r->voltage;

            if (r->anomaly_flag) total_anomalies++;
            total_readings++;
        }
    }

    result.num_readings = total_readings;
    result.total_anomalies = total_anomalies;

    if (total_readings > 0) {
        result.avg_temperature = sum_temp / (double)total_readings;
        result.avg_humidity = sum_hum / (double)total_readings;
        result.avg_voltage = sum_volt / (double)total_readings;
        result.max_temperature = max_temp;
        result.min_temperature = min_temp;

        double variance = (sum_sq_temp / (double)total_readings)
                          - (result.avg_temperature * result.avg_temperature);
        result.std_temperature = (variance > 0) ? sqrt(variance) : 0.0;
    }

    return result;
}

MCCAnomalyReport *mcc_sensor_detect_anomalies(const MCCSensorNode **sensors,
    int k, double sigma_threshold, size_t *num_anomalies) {
    /*
     * Detect global anomalies:
     * 1. Compute aggregate statistics (mean, std) across all sensors.
     * 2. Flag any reading where |value - mean| > sigma_threshold * std.
     */
    MCCAggregateResult agg = mcc_sensor_aggregate(sensors, k);

    size_t max_anomalies = 0;
    for (int i = 0; i < k; i++) {
        max_anomalies += sensors[i]->num_readings;
    }

    MCCAnomalyReport *reports = (MCCAnomalyReport *)malloc(
        max_anomalies * sizeof(MCCAnomalyReport));
    *num_anomalies = 0;

    for (int i = 0; i < k; i++) {
        for (size_t j = 0; j < sensors[i]->num_readings; j++) {
            const MCCSensorReading *r = &sensors[i]->readings[j];

            double dev_temp = fabs(r->temperature - agg.avg_temperature)
                              / (agg.std_temperature + 1e-10);

            if (dev_temp > sigma_threshold) {
                reports[*num_anomalies].sensor_id = r->sensor_id;
                reports[*num_anomalies].timestamp = r->timestamp;
                reports[*num_anomalies].value = r->temperature;
                reports[*num_anomalies].deviation = dev_temp;
                strncpy(reports[*num_anomalies].field, "temperature",
                        sizeof(reports[*num_anomalies].field) - 1);
                (*num_anomalies)++;
            }
        }
    }

    return reports;
}

void mcc_sensor_free(MCCSensorNode *node) {
    free(node->readings);
    node->readings = NULL;
    node->num_readings = 0;
}
