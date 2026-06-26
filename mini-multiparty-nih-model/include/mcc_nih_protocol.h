/*
 * mcc_nih_protocol.h — Multiparty NIH Model: Protocol Operations
 *
 * L2 Core Concepts / L5 Algorithms
 *
 * This header defines the protocol execution framework for the
 * k-party NIH communication model. It covers:
 *   - Deterministic protocol construction and simulation
 *   - Randomized protocol support (public and private coins)
 *   - Simultaneous Messages (SM) protocol construction
 *   - Coordinator model protocol construction
 *   - Protocol composition and cost analysis
 *
 * A deterministic protocol is a function mapping the current
 * transcript and private input to the next message (or output).
 * Formally: π_i : {0,1}^* × {0,1}^n → {0,1}^* ∪ {HALT, output}
 *
 * Reference:
 *   Kushilevitz & Nisan (1997) — Communication Complexity
 *   Yao (1979) — Some Complexity Questions
 *   Chattopadhyay, Pitassi (2016) — Story of Disjointness
 */

#ifndef MCC_NIH_PROTOCOL_H
#define MCC_NIH_PROTOCOL_H

#include "mcc_nih_types.h"

/* ================================================================
 * Party Operations
 * ================================================================ */

/* Initialize a party with given input bits */
void mcc_party_init(MCCParty *party, int id, const uint64_t *input, size_t input_bits);

/* Reset communication counters for a party */
void mcc_party_reset_counters(MCCParty *party);

/* Get bit at position pos from party's input */
int mcc_party_get_bit(const MCCParty *party, size_t pos);

/* Get a word-aligned slice of party's input (for efficient access) */
uint64_t mcc_party_get_word(const MCCParty *party, size_t word_idx);

/* ================================================================
 * Message Operations
 * ================================================================ */

/* Allocate a new message buffer */
MCCMessage *mcc_message_alloc(int sender, int round, size_t len_bits);

/* Free a message */
void mcc_message_free(MCCMessage *msg);

/* Set a bit in the message data */
void mcc_message_set_bit(MCCMessage *msg, size_t pos, int value);

/* Get a bit from the message data */
int mcc_message_get_bit(const MCCMessage *msg, size_t pos);

/* Copy message content (deep copy) */
MCCMessage *mcc_message_copy(const MCCMessage *msg);

/* Print message content as hex string */
void mcc_message_print(const MCCMessage *msg);

/* ================================================================
 * Transcript Operations
 * ================================================================ */

/* Initialize an empty transcript */
void mcc_transcript_init(MCCTranscript *t);

/* Append a message to the transcript */
void mcc_transcript_append(MCCTranscript *t, const MCCMessage *msg);

/* Clear transcript and free all messages */
void mcc_transcript_clear(MCCTranscript *t);

/* Get the transcript size in bits */
size_t mcc_transcript_cost(const MCCTranscript *t);

/* Print the full transcript (for debugging) */
void mcc_transcript_print(const MCCTranscript *t);

/* ================================================================
 * Protocol Execution Environment
 * ================================================================ */

/*
 * Function pointer type for player strategies.
 * Given a party's private input and the current transcript,
 * returns the next message bits (allocated by the strategy).
 * Set *msg_len = 0 to HALT; set output_value to the result.
 */
typedef struct {
    uint64_t *bits;      /* next message (or NULL if halting) */
    size_t    len;       /* length in bits (0 = halt) */
    int       output;    /* output value when halting */
} MCCStrategyResult;

/* A player's strategy function */
typedef MCCStrategyResult (*MCCPlayerStrategy)(
    const MCCParty      *party,
    const MCCTranscript *transcript,
    const MCCPublicCoins *public_coins,
    const MCCPrivateCoins *private_coins,
    void                *aux_data
);

/* ================================================================
 * Deterministic Protocol
 * ================================================================ */

/* Core deterministic protocol descriptor */
typedef struct {
    int                  num_parties;       /* k */
    int                 *speaker_order;     /* cyclic order of speakers */
    int                  num_rounds;        /* max rounds */
    MCCPlayerStrategy   *strategies;        /* one strategy per player */
    void               **aux_data;          /* auxiliary data per player */
    size_t               input_bits;        /* n: input length per player */
    bool                 verbose;           /* print transcript? */
} MCCDeterministicProtocol;

/* Initialize a deterministic protocol */
void mcc_det_proto_init(MCCDeterministicProtocol *proto, int k, size_t n);

/* Set player strategy */
void mcc_det_proto_set_strategy(MCCDeterministicProtocol *proto,
    int player_id, MCCPlayerStrategy strategy, void *aux);

/* Set the speaker order (who speaks in which round) */
void mcc_det_proto_set_order(MCCDeterministicProtocol *proto,
    const int *order, int num_rounds);

/* Execute the deterministic protocol on given inputs, returns output */
int mcc_det_proto_execute(MCCDeterministicProtocol *proto,
    const uint64_t **inputs, MCCTranscript *transcript);

/* Compute worst-case communication cost */
MCCDeterministicCost mcc_det_proto_analyze(const MCCDeterministicProtocol *proto,
    const MCCInputDistribution *dist);

/* Free protocol resources */
void mcc_det_proto_free(MCCDeterministicProtocol *proto);

/* ================================================================
 * Randomized Protocol
 * ================================================================ */

/* Core randomized protocol descriptor */
typedef struct {
    int                  num_parties;
    int                 *speaker_order;
    int                  num_rounds;
    MCCPlayerStrategy   *strategies;
    void               **aux_data;
    size_t               input_bits;
    double               epsilon;           /* error probability bound */
    MCCRng               shared_rng;        /* for public coin generation */
    bool                 use_public_coins;
} MCCRandomizedProtocol;

/* Initialize a randomized protocol */
void mcc_rand_proto_init(MCCRandomizedProtocol *proto, int k, size_t n,
    double epsilon, bool use_public_coins);

/* Set player strategy for randomized protocol */
void mcc_rand_proto_set_strategy(MCCRandomizedProtocol *proto,
    int player_id, MCCPlayerStrategy strategy, void *aux);

/* Execute randomized protocol with fresh randomness */
int mcc_rand_proto_execute(MCCRandomizedProtocol *proto,
    const uint64_t **inputs, MCCTranscript *transcript,
    int *err_flag); /* set to 1 if error detected */

/* Analyze expected communication cost over distribution */
MCCRandomizedCost mcc_rand_proto_analyze(const MCCRandomizedProtocol *proto,
    const MCCInputDistribution *dist);

/* Free randomized protocol resources */
void mcc_rand_proto_free(MCCRandomizedProtocol *proto);

/* ================================================================
 * Nondeterministic Protocol
 * ================================================================ */

/* Nondeterministic protocol: a guess string + verification */
typedef struct {
    int      num_parties;
    size_t   input_bits;
    size_t   guess_bits;       /* length of nondeterministic guess */
    /* Verification function: returns true if guess proves f(x)=1 */
    bool    (*verifier)(const uint64_t **inputs, const uint64_t *guess,
                        size_t guess_len, int k, size_t n);
} MCCNondeterministicProtocol;

/* Initialize nondeterministic protocol */
void mcc_nondet_proto_init(MCCNondeterministicProtocol *proto,
    int k, size_t n, size_t g_bits,
    bool (*verifier)(const uint64_t **, const uint64_t *, size_t, int, size_t));

/* Check if there exists a guess proving f(x)=1 for given inputs */
bool mcc_nondet_proto_verify(const MCCNondeterministicProtocol *proto,
    const uint64_t **inputs);

/* Compute nondeterministic communication cost */
MCCNondeterministicCost mcc_nondet_proto_cost(
    const MCCNondeterministicProtocol *proto);

/* ================================================================
 * Simultaneous Messages (SM) Protocol
 * ================================================================ */

/*
 * SM Protocol: Each player sends one message to referee.
 * Referee computes output from messages.
 * No interaction between players.
 */
typedef struct {
    int      num_parties;
    size_t   input_bits;
    size_t   msg_bits_per_player;
    /* Referee function: messages[] -> output */
    int    (*referee)(const uint64_t **messages, int k, size_t msg_len);
} MCCSMProtocol;

/* Initialize SM protocol */
void mcc_sm_proto_init(MCCSMProtocol *proto, int k, size_t n, size_t m);

/* Set the referee function */
void mcc_sm_proto_set_referee(MCCSMProtocol *proto,
    int (*ref)(const uint64_t **, int, size_t));

/* Execute SM protocol: each player computes message, referee decides */
int mcc_sm_proto_execute(const MCCSMProtocol *proto,
    const uint64_t **inputs, MCCTranscript *transcript);

/* ================================================================
 * Coordinator Model Protocol
 * ================================================================ */

/*
 * Coordinator Model: A central coordinator relays messages.
 * Players communicate only with coordinator (star topology).
 */
typedef struct {
    int                  num_parties;
    size_t               input_bits;
    int                  coordinator_id;      /* k (index beyond players) */
    int                 *round_schedule;      /* which player communicates next */
    int                  max_rounds;
    MCCPlayerStrategy   *strategies;          /* strategies per player + coordinator */
    void               **aux_data;
} MCCCoordinatorProtocol;

/* Initialize coordinator protocol */
void mcc_coord_proto_init(MCCCoordinatorProtocol *proto, int k, size_t n);

/* Set coordinator strategy */
void mcc_coord_proto_set_coordinator(MCCCoordinatorProtocol *proto,
    MCCPlayerStrategy strat, void *aux);

/* Execute coordinator protocol */
int mcc_coord_proto_execute(MCCCoordinatorProtocol *proto,
    const uint64_t **inputs, MCCTranscript *transcript);

/* Free coordinator protocol */
void mcc_coord_proto_free(MCCCoordinatorProtocol *proto);

/* ================================================================
 * Protocol Composition and Analysis (L8 Advanced)
 * ================================================================ */

/* Tree aggregation on coordinator model */
int64_t mcc_tree_aggregate_sum(const int64_t *values, int k, int n_bits,
    MCCTranscript *transcript);

/* Interactive multi-round DISJ protocol */
int mcc_disj_interactive_protocol(const uint64_t **inputs, int k, size_t n,
    MCCTranscript *transcript, uint64_t prime);

/* Secure sum via noise masking */
int64_t mcc_secure_sum_protocol(const int64_t *values, int k,
    MCCTranscript *transcript);

/* NIH vs NOF model comparison */
double mcc_nof_disj_complexity(int k, size_t n);
double mcc_nih_nof_gap_disj(int k, size_t n);

/* Direct sum theorem */
size_t mcc_direct_sum_bound(size_t single_instance_cost, int m, double eps);

/* Protocol composition cost analysis */
typedef struct {
    size_t  outer_cost;
    size_t  inner_cost;
    int     m;
    size_t  total_cost;
} MCCCompositionCost;

MCCCompositionCost mcc_analyze_composition(size_t outer_cost,
    size_t inner_cost, int m);

/* Randomized protocol error amplification */
size_t mcc_amplify_randomized_protocol(size_t single_run_cost,
    double initial_eps, double target_delta);

/* Simulate 2-party protocol in k-party NIH model */
size_t mcc_simulate_2party_in_kparty(int k, size_t n, size_t d2_cost);

#endif /* MCC_NIH_PROTOCOL_H */
