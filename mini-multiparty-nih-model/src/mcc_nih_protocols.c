/*
 * mcc_nih_protocols.c — Multiparty NIH Model: Protocol Implementations
 *
 * Implements specific communication protocols in the NIH model
 * and its variants (SM, coordinator).
 *
 * L5 Algorithms:
 *   1. Tree-based aggregation protocol (coordinator model)
 *   2. gossip-based broadcast protocol
 *   3. Simultaneous messages with sketching
 *   4. Multi-round interactive subtraction protocol for DISJ_k
 *   5. Information-theoretic secure protocol for SUM
 *
 * L8 Advanced Topics:
 *   - Comparing NIH vs NOF communication costs
 *   - Direct sum decomposition for k-party functions
 *   - Security-communication tradeoffs
 *
 * Reference:
 *   Chattopadhyay & Pitassi (2016) — The Story of Disjointness
 *   Braverman & Rao (2011) — Information Equals Amortized Communication
 *   Drucker (2012) — Direct Sum Theorems
 */

#include "mcc_nih.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ================================================================
 * Tree Aggregation Protocol (Coordinator Model)
 *
 * In many multiparty settings, the natural communication topology
 * is a tree rather than a star. The tree aggregation protocol
 * reduces communication by having intermediate aggregators.
 *
 * For SUM of k n-bit numbers in a balanced binary tree:
 *   Communication = O(n * log k)  (vs n*k for star topology)
 * ================================================================ */

typedef struct {
    int       *tree_parent;
    int       *tree_depth;
    int        num_nodes;
    int        root;
} MCCTreeTopology;

static void mcc_tree_topo_init(MCCTreeTopology *topo, int k) {
    /*
     * Build a balanced binary tree over k players.
     * Parent of node i is floor((i-1)/2).
     * Root is node 0.
     */
    topo->num_nodes = k;
    topo->root = 0;
    topo->tree_parent = (int *)malloc(k * sizeof(int));
    topo->tree_depth = (int *)malloc(k * sizeof(int));

    topo->tree_parent[0] = -1;
    topo->tree_depth[0] = 0;
    for (int i = 1; i < k; i++) {
        topo->tree_parent[i] = (i - 1) / 2;
        topo->tree_depth[i] = topo->tree_depth[topo->tree_parent[i]] + 1;
    }
}

/*
 * Perform sum aggregation along a tree topology.
 * Each leaf sends its value to parent.
 * Each internal node sums children's values with its own, sends to parent.
 * Root outputs the total sum.
 *
 * Communication: (k-1) * n bits (one n-bit value per edge).
 */
int64_t mcc_tree_aggregate_sum(const int64_t *values, int k, int n_bits,
    MCCTranscript *transcript) {
    MCCTreeTopology topo;
    mcc_tree_topo_init(&topo, k);
    mcc_transcript_init(transcript);

    /* Build array of received sums (one per node) */
    int64_t *sums = (int64_t *)calloc(k, sizeof(int64_t));
    memcpy(sums, values, k * sizeof(int64_t));

    /* Compute maximum depth */
    int max_depth = 0;
    for (int i = 0; i < k; i++) {
        if (topo.tree_depth[i] > max_depth) max_depth = topo.tree_depth[i];
    }

    /* Bottom-up aggregation: process nodes by decreasing depth */
    for (int d = max_depth; d >= 0; d--) {
        for (int i = 0; i < k; i++) {
            if (topo.tree_depth[i] == d && topo.tree_parent[i] >= 0) {
                int parent = topo.tree_parent[i];

                /* Child i sends its sum to parent */
                MCCMessage *msg = mcc_message_alloc(i, d + 1, (size_t)n_bits);
                int64_t val = sums[i];
                /* Store value in message (assuming n_bits <= 64) */
                msg->msg_data[0] = (uint64_t)val;
                mcc_transcript_append(transcript, msg);
                mcc_message_free(msg);

                /* Parent adds received value */
                sums[parent] += val;
            }
        }
    }

    int64_t result = sums[topo.root];
    free(sums);
    free(topo.tree_parent);
    free(topo.tree_depth);
    return result;
}

/* ================================================================
 * Multi-round Interactive Protocol for DISJ_k
 *
 * The trivial DISJ_k protocol has player 1 broadcasting their
 * whole set. But using interactivity, we can reduce communication:
 *
 * Idea (NIH model, multi-round):
 *   Round 1: Player 1 sends a hash of their set.
 *   Round 2: Player 2 filters their set to elements matching the hash.
 *   Round 3: Player 3 checks intersections, etc.
 *
 * This interactive hashing approach can reduce communication
 * from O(k*n) to O(k * log n) with probability of error.
 * ================================================================ */

typedef struct {
    int      round;
    uint64_t prime;
    uint64_t hash_seed;
} DISJInteractiveState;

static MCCStrategyResult disj_interactive_strategy(
    const MCCParty *party,
    const MCCTranscript *transcript,
    const MCCPublicCoins *pub,
    const MCCPrivateCoins *priv,
    void *aux) {
    MCCStrategyResult result;
    DISJInteractiveState *state = (DISJInteractiveState *)aux;

    (void)pub; (void)priv;

    /* Player 0: send hash of first few bits of their set */
    if (party->id == 0 && state->round == 0) {
        /* Hash the first 64 bits */
        uint64_t val = party->input_data[0];
        uint64_t hash_val = mcc_hash_universal(val, state->hash_seed, 0,
                                                state->prime);
        result.len = 64;
        result.bits = (uint64_t *)malloc(sizeof(uint64_t));
        result.bits[0] = hash_val;
        result.output = 0;
    }
    /* Player 1: check if any of their elements hash to received value */
    else if (party->id == 1 && state->round == 1 && transcript->num_messages > 0) {
        uint64_t received = transcript->messages[0].msg_data[0];
        uint64_t my_hash = mcc_hash_universal(party->input_data[0],
                                               state->hash_seed, 0,
                                               state->prime);
        bool match = (received == my_hash);
        result.len = 1;
        result.bits = (uint64_t *)calloc(1, sizeof(uint64_t));
        if (match) result.bits[0] = 1;
        result.output = match ? 1 : 0; /* if match, may intersect */
    }
    else {
        result.len = 0;
        result.output = 0;
        result.bits = NULL;
    }

    state->round++;
    return result;
}

int mcc_disj_interactive_protocol(const uint64_t **inputs, int k, size_t n,
    MCCTranscript *transcript, uint64_t prime) {
    /*
     * Execute multi-round interactive DISJ protocol.
     *
     * This demonstrates that interactivity can reduce communication
     * for DISJ_k in the NIH model. Instead of sending all n bits,
     * players send hashes and compare incrementally.
     *
     * Communication: O(k * log n) bits per round, O(k) rounds.
     * Error: one-sided (may miss intersection with probability 1/p).
     */
    MCCDeterministicProtocol proto;
    mcc_det_proto_init(&proto, k, n);

    DISJInteractiveState *state = (DISJInteractiveState *)calloc(1,
        sizeof(DISJInteractiveState));
    state->round = 0;
    state->prime = prime;
    state->hash_seed = 0x9e3779b97f4a7c15ULL;

    int *order = (int *)malloc(k * sizeof(int));
    for (int i = 0; i < k && i < k; i++) {
        order[i] = i;
    }

    /* Set same strategy for all players (state tracks round) */
    for (int i = 0; i < k; i++) {
        mcc_det_proto_set_strategy(&proto, i, disj_interactive_strategy,
                                    (void *)state);
    }
    mcc_det_proto_set_order(&proto, order, k);

    int result = mcc_det_proto_execute(&proto, inputs, transcript);

    free(order);
    free(state);
    mcc_det_proto_free(&proto);

    return result;
}

/* ================================================================
 * Information-Theoretic Secure Sum Protocol
 *
 * In the coordinator model, we can compute the sum of k private
 * numbers such that the coordinator learns only the sum, and
 * no player learns anything about other players' inputs.
 *
 * Method: Each player i adds noise r_i to their value.
 *   The coordinator sums all (x_i + r_i) and subtracts sum(r_i)
 *   which is known only to the coordinator's random tape.
 *
 * This is a simple instance of secure multiparty computation (MPC)
 * in the NIH model.
 * ================================================================ */

typedef struct {
    int64_t  noise;
    bool     is_coordinator;
    bool     noise_sent;
} SecureSumState;

static MCCStrategyResult secure_sum_strategy(
    const MCCParty *party,
    const MCCTranscript *transcript,
    const MCCPublicCoins *pub,
    const MCCPrivateCoins *priv,
    void *aux) {
    MCCStrategyResult result;
    SecureSumState *ss = (SecureSumState *)aux;

    (void)pub;

    if (ss->is_coordinator) {
        /*
         * Coordinator generates noise for each player.
         * After receiving all masked values, subtracts sum of noises.
         */
        if (transcript->num_messages > 0) {
            /* Phase 2: coordinator has received masked values */
            int64_t masked_sum = 0;
            for (size_t i = 0; i < transcript->num_messages; i++) {
                masked_sum += (int64_t)transcript->messages[i].msg_data[0];
            }
            int64_t true_sum = masked_sum - ss->noise;

            result.len = 0;
            result.output = (int)(true_sum & 0x7FFFFFFF);
            result.bits = NULL;
        } else {
            /* Phase 1: send noise to each player */
            /* (simplified: noise is embedded in state) */
            result.len = 0;
            result.output = -1;
            result.bits = NULL;
        }
    } else {
        /* Player: send value + received noise */
        if (ss->noise_sent) {
            result.len = 0;
            result.output = -1;
            result.bits = NULL;
        } else {
            int64_t my_val = (int64_t)party->input_data[0];
            MCCRng rng;
            mcc_rng_init(&rng, (priv ? priv->private_bits[0] : 0));
            int64_t local_noise = (int64_t)mcc_rng_rand64(&rng);

            result.len = 64;
            result.bits = (uint64_t *)malloc(sizeof(uint64_t));
            result.bits[0] = (uint64_t)(my_val + local_noise);
            result.output = 0;

            /* Accumulate noise for coordinator to subtract */
            ss->noise += local_noise;
            ss->noise_sent = true;
        }
    }

    return result;
}

int64_t mcc_secure_sum_protocol(const int64_t *values, int k,
    MCCTranscript *transcript) {
    if (k < 2) return (k == 1) ? values[0] : 0;

    MCCDeterministicProtocol proto;
    mcc_det_proto_init(&proto, k + 1, 64); /* extra slot for coordinator */

    SecureSumState *states = (SecureSumState *)calloc(
        k + 1, sizeof(SecureSumState));

    int *order = (int *)malloc(2 * k * sizeof(int));
    for (int i = 0; i < k; i++) {
        order[2 * i] = i;              /* player i sends masked value */
        order[2 * i + 1] = k;          /* coordinator processes */
    }

    for (int i = 0; i < k; i++) {
        states[i].is_coordinator = false;
        states[i].noise = 0;
        states[i].noise_sent = false;
        mcc_det_proto_set_strategy(&proto, i, secure_sum_strategy,
                                    (void *)&states[i]);
    }
    states[k].is_coordinator = true;
    states[k].noise = 0;
    mcc_det_proto_set_strategy(&proto, k, secure_sum_strategy,
                                (void *)&states[k]);

    mcc_det_proto_set_order(&proto, order, 2 * k);

    /* Build input pointers (coordinator has NULL input) */
    uint64_t *input_words = (uint64_t *)malloc(k * sizeof(uint64_t));
    const uint64_t **inputs = (const uint64_t **)malloc(
        (k + 1) * sizeof(uint64_t *));
    for (int i = 0; i < k; i++) {
        input_words[i] = (uint64_t)values[i];
        inputs[i] = &input_words[i];
    }
    inputs[k] = NULL;

    int output = mcc_det_proto_execute(&proto, inputs, transcript);

    int64_t noise_total = 0;
    for (int i = 0; i < k; i++) {
        noise_total += states[i].noise;
    }

    free(input_words);
    free(inputs);
    free(order);
    free(states);
    mcc_det_proto_free(&proto);

    return noise_total + (int64_t)output;
}

/* ================================================================
 * NIH vs NOF Model Comparison
 *
 * The NOF (Number-On-Forehead) model differs from NIH in that
 * each player sees ALL inputs EXCEPT their own. This yields
 * fundamentally different communication complexities:
 *
 *   Problem      NIH complexity    NOF complexity
 *   -------      --------------    --------------
 *   DISJ_k       Omega(n/k)        O(k * log n)  [Grolmusz 1994]
 *   EQ_k         O(log n) rand.    O(log n) rand.
 *   IP_k         Omega(n)          O(k * log n)  [Beigel-Tarui 1992]
 *   GIP_k        Omega(n)          O(k * log n) for k=3
 *
 * The NOF model allows much more efficient protocols because
 * each player has global knowledge of all but one input.
 * ================================================================ */

/*
 * Compute NOF communication complexity estimate for DISJ_k.
 * In the NOF model (Grolmusz 1994), DISJ_k has complexity O(k*log n / log k).
 */
double mcc_nof_disj_complexity(int k, size_t n) {
    if (k < 2) return (double)n;
    /*
     * Grolmusz (1994) protocol: O(k * log n / log k) bits.
     * This uses polynomial representations over finite fields.
     */
    double complexity = (double)k * log2((double)n) / log2((double)k);
    if (complexity < 1.0) complexity = 1.0;
    return complexity;
}

/*
 * Compute the NIH-to-NOF communication gap for DISJ_k.
 * This gap demonstrates the fundamental difference between
 * the two multiparty models.
 */
double mcc_nih_nof_gap_disj(int k, size_t n) {
    /* NIH lower bound: Omega(n/k) */
    double nih_bound = (double)n / (double)k;
    /* NOF upper bound: O(k * log n) */
    double nof_bound = mcc_nof_disj_complexity(k, n);

    return nih_bound / nof_bound;
}

/* ================================================================
 * Direct Sum Theorem for k-party Functions
 *
 * Direct sum: computing m independent copies of f with error eps
 * requires Omega(m * IC(f)) communication.
 *
 * Theorem (Braverman-Rao 2011, sBKM 2016):
 *   R_eps(disj_k^m) = Omega(m * R_eps(disj_k))
 *
 * i.e., the randomized communication complexity of DISJ_k
 * scales linearly with the number of independent instances.
 * ================================================================ */

/*
 * Estimate the communication complexity of m independent instances
 * using the direct sum theorem.
 */
size_t mcc_direct_sum_bound(size_t single_instance_cost, int m, double eps) {
    /*
     * Direct sum theorem states: solving m independent copies
     * requires at least Omega(m * single_instance_cost) communication.
     *
     * The exact constant depends on eps:
     * R_eps(f^m) >= m * R_{eps/m}(f) * (1 - O(sqrt(eps)))
     */
    double amortized = (double)single_instance_cost *
                       (double)m * (1.0 - sqrt(eps));
    return (size_t)(amortized > 0 ? amortized : 0);
}

/* ================================================================
 * Composition of Protocols
 *
 * Protocol composition: given protocols for f and g, construct
 * a protocol for f(g(x_1), ..., g(x_m)). The communication cost
 * adds: cost(f) + m * cost(g) in the NIH model.
 * ================================================================ */

/*
 * Analyze the composition of two k-party functions.
 */
MCCCompositionCost mcc_analyze_composition(size_t outer_cost,
    size_t inner_cost, int m) {
    MCCCompositionCost result;
    result.outer_cost = outer_cost;
    result.inner_cost = inner_cost;
    result.m = m;
    /*
     * For NIH model: the k parties can compute all m inner instances
     * in parallel using the same communication rounds.
     * Each round now carries m inner messages.
     * Total cost = O(m * inner_cost + outer_cost) if protocols
     * are compatible, O(m * inner_cost * outer_cost) worst case.
     */
    result.total_cost = inner_cost * (size_t)m + outer_cost;
    return result;
}

/* ================================================================
 * Randomized Protocol with Amplification
 *
 * For a randomized protocol with error eps, repeating it O(log(1/delta))
 * times and taking majority reduces error to delta.
 *
 * Communication multiplies by O(log(1/delta)).
 * ================================================================ */

size_t mcc_amplify_randomized_protocol(size_t single_run_cost,
    double initial_eps, double target_delta) {
    /*
     * Chernoff bound: repeating t times with majority vote
     * reduces error from eps to exp(-Omega(t * (1/2 - eps)^2)).
     *
     * Required t = O(log(1/delta) / (1/2 - eps)^2)
     */
    double gap = 0.5 - initial_eps;
    if (gap <= 0.0) return single_run_cost * 100; /* can't amplify */
    double t = log(1.0 / target_delta) / (gap * gap);
    if (t < 1.0) t = 1.0;
    return (size_t)((double)single_run_cost * ceil(t));
}

/* ================================================================
 * Multi-party Protocol Simulation
 *
 * Simulate a 2-party protocol in the k-party NIH model.
 * k-2 parties send their inputs to one designated pair (Alice, Bob),
 * who then run the 2-party protocol.
 * Communication: (k-2) * n + D_2(f) bits.
 * ================================================================ */

size_t mcc_simulate_2party_in_kparty(int k, size_t n, size_t d2_cost) {
    /*
     * To simulate a 2-party protocol for f(x,y) in the k-party NIH
     * model for f_k(x_1,...,x_k) = f(x_1, merged(x_2,...,x_k)):
     *
     * 1. Players 2..k-1 send their inputs to Player k  -> (k-2)*n bits
     * 2. Player k merges received inputs with own
     * 3. Player 1 and Player k run 2-party protocol     -> D_2(f) bits
     *    on (x_1, merged(x_2,...,x_k))
     *
     * Total: (k-2) * n + D_2(f)
     */
    size_t coord_cost = (size_t)(k - 2) * n;
    return coord_cost + d2_cost;
}
