/*
 * mcc_nih_types.h — Multiparty Number-In-Hand (NIH) Model: Core Types
 *
 * L1 Definitions / L3 Mathematical Structures
 *
 * In the k-party NIH model, each of k players P_i receives a private input
 * x_i (a "number in hand"). Players communicate by writing messages on a
 * shared blackboard. The goal is to compute f(x_1, ..., x_k) while
 * minimizing total communication.
 *
 * Contrast with NOF (Number-On-Forehead): In NOF, each player sees all
 * inputs except their own. The NIH model is the natural multiparty
 * generalization of the standard 2-party model.
 *
 * Mathematical Structure:
 *   A k-party deterministic protocol is a rooted binary tree where each
 *   internal node is labeled by a player and a function from that player's
 *   input+transcript to {0,1}. Leaves are labeled with output values.
 *
 *   For randomized protocols, each player additionally has access to
 *   private random bits. Public coin protocols share randomness.
 *
 * Reference:
 *   Kushilevitz & Nisan (1997) — Communication Complexity, Ch. 6
 *   Chattopadhyay, Pitassi (2016) — Story of Disjointness
 *   Babai, Nisan, Szegedy (1992) — Multiparty protocols
 *
 * Courses: MIT 6.841, Stanford CS254, Berkeley CS278, CMU 15-855,
 *          Princeton COS 522, Caltech CS 151, Cambridge Part III,
 *          Oxford Adv Complexity, ETH 263-4650
 */

#ifndef MCC_NIH_TYPES_H
#define MCC_NIH_TYPES_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

/* ================================================================
 * Core Types: Party, Input, Message
 * ================================================================ */

/* A single party (player) in the NIH model */
typedef struct {
    int     id;                /* player index: 0..k-1 */
    size_t  input_size;        /* size of private input in bits */
    uint64_t *input_data;      /* private input bits (packed) */
    size_t  bits_sent;         /* total bits sent by this player */
    size_t  bits_received;     /* total bits received by this player */
    int     round_count;       /* number of rounds this player spoke */
} MCCParty;

/* A single message written to the blackboard */
typedef struct {
    int     sender_id;         /* which player sent this message */
    int     round_num;         /* which round (1-indexed) */
    size_t  msg_length;        /* length of message in bits */
    uint64_t *msg_data;        /* message content (packed) */
} MCCMessage;

/* Transcript of all messages in a protocol execution */
typedef struct {
    MCCMessage *messages;      /* array of messages */
    size_t      num_messages;  /* number of messages so far */
    size_t      capacity;      /* allocated capacity */
    size_t      total_bits;    /* total communication so far */
} MCCTranscript;

/* ================================================================
 * Input Distribution Types
 * ================================================================ */

/*
 * Input configuration for k-party computation.
 * Each party holds n bits of private input.
 */
typedef struct {
    int     num_parties;       /* k */
    size_t  bits_per_party;    /* n: input size per party */
    size_t  total_bits;        /* k*n */
    MCCParty *parties;         /* array of k parties */
} MCCInputConfig;

/* String-valued input (viewed as array of characters) */
typedef struct {
    char   *data;
    size_t  length;
} MCCString;

/* Set-valued input for combinatorial problems (e.g., disjointness) */
typedef struct {
    uint64_t *elements;        /* packed bitset representation */
    size_t    universe_size;   /* size of universe [N] */
    size_t    set_size;        /* actual number of elements */
} MCCSet;

/* ================================================================
 * Protocol Tree Structure (L3 Mathematical Structure)
 * ================================================================ */

/* A protocol tree node type */
typedef enum {
    MCT_NODE_LEAF,             /* leaf: output value */
    MCT_NODE_INTERNAL          /* internal: player speaks */
} MCCNodeType;

/* Protocol tree node */
typedef struct MCCProtoNode {
    MCCNodeType  type;
    union {
        /* Internal node: player i sends bit b */
        struct {
            int      speaker_id;   /* which player speaks */
            struct MCCProtoNode *child0;  /* subtree after bit 0 sent */
            struct MCCProtoNode *child1;  /* subtree after bit 1 sent */
        } internal;
        /* Leaf node: output value */
        struct {
            int      output_value;  /* f(x_1,...,x_k) */
        } leaf;
    } data;
} MCCProtoNode;

/* ================================================================
 * Communication Cost Types
 * ================================================================ */

/* Deterministic protocol cost structure */
typedef struct {
    size_t  worst_case_cost;   /* D(f): max communication over all inputs */
    size_t  average_case_cost; /* average communication under distribution */
    int     num_rounds;        /* number of rounds */
    int     num_parties;       /* k */
} MCCDeterministicCost;

/* Randomized protocol cost structure */
typedef struct {
    double  public_coin_cost;  /* with shared randomness */
    double  private_coin_cost; /* with private randomness */
    int     num_rounds;
    int     num_parties;
    double  error_probability; /* epsilon */
} MCCRandomizedCost;

/* Nondeterministic protocol cost */
typedef struct {
    size_t  max_proof_length;  /* length of nondeterministic guess */
    size_t  verification_cost; /* cost to verify */
    int     num_parties;
} MCCNondeterministicCost;

/* ================================================================
 * Distribution and Randomness Types
 * ================================================================ */

/* A distribution over k-party inputs */
typedef struct {
    int      num_parties;
    size_t   bits_per_party;
    double  *probabilities;    /* probability for each input combination */
    size_t   num_inputs;       /* total number of input tuples */
} MCCInputDistribution;

/* Random coin source */
typedef struct {
    uint64_t  seed;
    uint64_t  state;           /* xorshift state */
} MCCRng;

/* Public coins (shared randomness) */
typedef struct {
    MCCRng    rng;
    uint64_t *shared_bits;     /* pre-generated shared random bits */
    size_t    num_bits;
    size_t    consumed;
} MCCPublicCoins;

/* Private coins per player */
typedef struct {
    int       player_id;
    MCCRng    rng;
    uint64_t *private_bits;
    size_t    num_bits;
    size_t    consumed;
} MCCPrivateCoins;

/* ================================================================
 * Simultaneous Messages (SM) Model Types
 * ================================================================ */

/*
 * In the SM model, each player simultaneously sends one message
 * to a referee, who then outputs the answer. There is no
 * interaction between players.
 */
typedef struct {
    int      num_parties;
    size_t   msg_length;       /* max bits per player's message */
    size_t   total_comm;       /* k * msg_length */
} MCCSMModelConfig;

/* ================================================================
 * Coordinator Model Types
 * ================================================================ */

/*
 * In the coordinator model, there is a designated coordinator C.
 * Each player P_i can only communicate with C (not with other players).
 * C can broadcast to all players.
 */
typedef struct {
    int      num_parties;      /* excluding coordinator */
    int      coordinator_id;   /* index of coordinator */
    size_t   upstream_comm;    /* total bits from players to coordinator */
    size_t   downstream_comm;  /* total bits from coordinator to players */
} MCCCoordinatorModelConfig;

#endif /* MCC_NIH_TYPES_H */
