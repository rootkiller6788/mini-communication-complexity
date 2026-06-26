/*
 * mcc_nih_applications.h — Multiparty NIH Model: Applications
 *
 * L7 Applications / L8 Advanced Topics
 *
 * Real-world applications of the NIH communication model:
 *
 * 1. DISTRIBUTED DATABASE QUERY OPTIMIZATION
 *    Computing joins across partitioned databases with minimal
 *    data transfer. The NIH model captures the scenario where
 *    each server holds a local table fragment.
 *
 * 2. NETWORK TRAFFIC MONITORING
 *    Multi-site network monitoring with heavy hitter detection.
 *    Each monitoring node holds local traffic data; the coordinator
 *    must identify global heavy hitters.
 *
 * 3. DISTRIBUTED MACHINE LEARNING
 *    Federated learning where each client holds local data and
 *    communication to the central server must be minimized.
 *
 * 4. SENSOR NETWORK AGGREGATION
 *    Smart grid / environmental monitoring where each sensor
 *    holds local measurements and the aggregator needs summary
 *    statistics.
 *
 * Reference:
 *   Cormode, Garofalakis, Haas, Jermaine (2012) — Synopses for Massive Data
 *   Kairouz et al. (2021) — Advances in Federated Learning
 *   Alon, Gibbons, Matias, Szegedy (2002) — Tracking Join and Self-join Sizes
 */

#ifndef MCC_NIH_APPLICATIONS_H
#define MCC_NIH_APPLICATIONS_H

#include "mcc_nih_types.h"
#include "mcc_nih_functions.h"

/* ================================================================
 * 1. Distributed Database Join
 * ================================================================ */

/*
 * Each of k database servers holds a subset of rows from a
 * relation R(A, B). We want to compute the natural join
 * R ⋈ S where S is distributed similarly.
 *
 * NIH model: each server holds a private "number" (its relation
 * fragment); communication needed to compute the join.
 */

/* A database tuple (row) */
typedef struct {
    int64_t  key;
    int64_t  value;
    double   score;
    char     label[32];
} MCCDatabaseTuple;

/* A relation fragment at one server */
typedef struct {
    int               server_id;
    MCCDatabaseTuple *tuples;
    size_t            num_tuples;
    size_t            capacity;
} MCCRelationFragment;

/* Initialize a relation fragment */
void mcc_relation_init(MCCRelationFragment *rel, int server_id);

/* Add a tuple to the fragment */
void mcc_relation_add(MCCRelationFragment *rel, const MCCDatabaseTuple *tuple);

/* Get number of tuples */
size_t mcc_relation_size(const MCCRelationFragment *rel);

/* Compute equi-join size (number of matching tuples) across k servers
   using Count-Min sketch to estimate join size with sublinear comm. */
int64_t mcc_distributed_join_count(const MCCRelationFragment **fragments,
    int k, double eps, double delta);

/* Compute join cardinality using AMS sketch method */
double mcc_distributed_join_ams(const MCCRelationFragment **fragments,
    int k, size_t sketch_size);

/* Compute exact join cardinality (deterministic, full communication) */
int64_t mcc_distributed_join_exact(const MCCRelationFragment **fragments, int k);

/* ================================================================
 * 2. Network Traffic Monitoring (Multi-Site)
 * ================================================================ */

/*
 * k network monitoring nodes (at different routers) observe
 * local traffic flows. A central coordinator needs to detect
 * heavy hitters (flows exceeding phi fraction of total traffic)
 * and DDoS patterns.
 */

/* A network flow record */
typedef struct {
    uint64_t  flow_id;          /* 5-tuple hash */
    uint64_t  src_ip;
    uint64_t  dst_ip;
    uint16_t  src_port;
    uint16_t  dst_port;
    uint8_t   protocol;
    uint64_t  packet_count;
    uint64_t  byte_count;
    uint64_t  timestamp;
} MCCFlowRecord;

/* Traffic monitor at one site */
typedef struct {
    int              site_id;
    char             site_name[32];
    MCCFlowRecord   *records;
    size_t           num_records;
    size_t           max_records;
    double           sampling_rate;  /* e.g., 0.01 for 1% sampling */
} MCCTrafficMonitor;

/* Initialize a traffic monitor */
void mcc_traffic_monitor_init(MCCTrafficMonitor *mon, int site_id,
    const char *name, size_t capacity, double sampling_rate);

/* Add a flow record to the monitor */
void mcc_traffic_monitor_add_record(MCCTrafficMonitor *mon,
    const MCCFlowRecord *record);

/* Detect heavy hitter flows across all monitoring sites */
typedef struct {
    uint64_t  flow_id;
    uint64_t  total_bytes;
    double    fraction;          /* fraction of total traffic */
    int       num_sites_present; /* in how many sites this flow appears */
} MCCGlobalHeavyHitter;

MCCGlobalHeavyHitter *mcc_traffic_detect_heavy_hitters(
    const MCCTrafficMonitor **monitors, int k, double phi,
    size_t *num_hitters);

/* Estimate total traffic volume across all sites */
uint64_t mcc_traffic_total_volume(const MCCTrafficMonitor **monitors, int k);

/* Compute entropy of traffic distribution (measure of diversity) */
double mcc_traffic_entropy(const MCCTrafficMonitor **monitors, int k);

/* ================================================================
 * 3. Federated Learning — Communication Complexity
 * ================================================================ */

/*
 * In federated learning, k clients each hold local training data D_i
 * sampled from distribution mu_i. A central server wants to aggregate
 * model updates (gradient vectors) while minimizing communication.
 *
 * NIH model captures the communication cost of model aggregation.
 */

/* A gradient vector (model update from one client) */
typedef struct {
    double  *values;
    size_t   dimension;      /* d: number of model parameters */
    int      client_id;
    size_t   num_samples;    /* local dataset size */
} MCCGradientVector;

/* Initialize gradient vector */
void mcc_gradient_init(MCCGradientVector *gv, size_t dimension, int client_id);

/* Set gradient value at index */
void mcc_gradient_set(MCCGradientVector *gv, size_t idx, double value);

/* Get gradient value at index */
double mcc_gradient_get(const MCCGradientVector *gv, size_t idx);

/* Federal averaging (FedAvg): compute weighted average gradient */
MCCGradientVector *mcc_fedavg_compute(const MCCGradientVector **gradients,
    int k);

/* Gradient compression: sparsification (keep top-k entries) */
void mcc_gradient_compress_topk(MCCGradientVector *gv, size_t k_keep);

/* Gradient compression: random sparsification */
void mcc_gradient_compress_random(MCCGradientVector *gv, double keep_prob,
    uint64_t seed);

/* Gradient quantization: reduce precision to b bits per entry */
void mcc_gradient_quantize(MCCGradientVector *gv, int bits);

/* Compute communication cost for federated round (in bits) */
size_t mcc_fedavg_communication_cost(size_t dimension, int num_clients,
    int bits_per_entry);

/* L2 norm of gradient */
double mcc_gradient_norm(const MCCGradientVector *gv);

/* ================================================================
 * 4. Sensor Network Aggregation
 * ================================================================ */

/*
 * k sensors in a smart grid / environmental monitoring network
 * each hold local measurements. An aggregator needs to compute
 * summary statistics with minimal communication.
 *
 * NIH/SM model: each sensor sends a message to the aggregator.
 */

/* A sensor measurement */
typedef struct {
    uint64_t  timestamp;
    double    temperature;     /* Celsius */
    double    humidity;        /* percent */
    double    pressure;        /* hPa */
    double    voltage;         /* Volts */
    double    current;         /* Amps */
    int       sensor_id;
    char      location[64];
    bool      anomaly_flag;    /* local anomaly detection */
} MCCSensorReading;

/* A sensor node */
typedef struct {
    int                sensor_id;
    char               location[64];
    MCCSensorReading  *readings;
    size_t             num_readings;
    size_t             max_readings;
} MCCSensorNode;

/* Initialize sensor node */
void mcc_sensor_init(MCCSensorNode *node, int id, const char *location,
    size_t capacity);

/* Add a reading */
void mcc_sensor_add_reading(MCCSensorNode *node, const MCCSensorReading *reading);

/* Aggregation results */
typedef struct {
    double  avg_temperature;
    double  max_temperature;
    double  min_temperature;
    double  std_temperature;
    double  avg_humidity;
    double  avg_voltage;
    int     total_anomalies;
    int     num_sensors;
    int     num_readings;
} MCCAggregateResult;

/* Compute aggregate statistics across all sensors */
MCCAggregateResult mcc_sensor_aggregate(const MCCSensorNode **sensors, int k);

/* Detect global anomalies (readings > 3 sigma from mean) */
typedef struct {
    int      sensor_id;
    uint64_t timestamp;
    double   value;
    double   deviation;  /* sigma */
    char     field[32];   /* temperature/humidity/... */
} MCCAnomalyReport;

MCCAnomalyReport *mcc_sensor_detect_anomalies(const MCCSensorNode **sensors,
    int k, double sigma_threshold, size_t *num_anomalies);

/* Free resources */
void mcc_sensor_free(MCCSensorNode *node);

#endif /* MCC_NIH_APPLICATIONS_H */
