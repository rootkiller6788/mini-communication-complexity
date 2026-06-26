/*
 * mcc_nih_core.c — Multiparty NIH Model: Core Implementations
 *
 * Implements the fundamental data structures and operations of the
 * multiparty Number-In-Hand communication complexity model.
 *
 * Contents:
 *   - Party initialization and input access
 *   - Message allocation and bit manipulation
 *   - Transcript management
 *   - RNG and hash function utilities
 *   - Protocol execution engine (deterministic, randomized)
 *   - Simultaneous Messages and Coordinator model execution
 *
 * Theorem implementations:
 *   [L4] Protocol cost = total bits written to transcript.
 *   [L4] For deterministic protocols, depth of protocol tree
 *        bounds communication per input.
 */

#include "mcc_nih.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ================================================================
 * RNG: xorshift128+ (Marsaglia, 2003)
 * ================================================================ */

void mcc_rng_init(MCCRng *rng, uint64_t seed) {
    rng->seed = seed;
    /* SplitMix64 seeding */
    uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    rng->state = z ^ (z >> 31);
}

uint64_t mcc_xorshift_next(MCCRng *rng) {
    uint64_t s1 = rng->state;
    uint64_t s0 = rng->seed;
    rng->state = s0;
    s1 ^= s1 << 23;
    s1 ^= s1 >> 17;
    s1 ^= s0;
    s1 ^= s0 >> 26;
    rng->seed = s1;
    return rng->state + s0;
}

uint64_t mcc_rng_rand64(MCCRng *rng) {
    return mcc_xorshift_next(rng);
}

uint64_t mcc_rng_rand_range(MCCRng *rng, uint64_t max) {
    if (max == 0) return 0;
    /* Rejection sampling to avoid bias */
    uint64_t limit = UINT64_MAX - (UINT64_MAX % max);
    uint64_t r;
    do {
        r = mcc_rng_rand64(rng);
    } while (r >= limit);
    return r % max;
}

/* ================================================================
 * Hash Functions
 * ================================================================ */

uint64_t mcc_hash_universal(uint64_t x, uint64_t a, uint64_t b, uint64_t p) {
    /* (a * x + b) mod p — universal hash family */
    /* Use 128-bit intermediate to avoid overflow for 64-bit p */
    __uint128_t ax = (__uint128_t)a * (__uint128_t)x;
    __uint128_t val = (ax + (__uint128_t)b) % (__uint128_t)p;
    return (uint64_t)val;
}

int mcc_hash_4wise(uint64_t x, uint64_t seed, int num_buckets) {
    /*
     * 4-wise independent hash using cubic polynomial:
     * h(x) = (a_3 * x^3 + a_2 * x^2 + a_1 * x + a_0) mod p mod B
     * where coefficients are derived from seed.
     */
    uint64_t p = 0xFFFFFFFFFFFFFFC5ULL; /* a large 64-bit prime near 2^64 */
    MCCRng rng;
    mcc_rng_init(&rng, seed);

    uint64_t a0 = mcc_rng_rand_range(&rng, p);
    uint64_t a1 = mcc_rng_rand_range(&rng, p);
    uint64_t a2 = mcc_rng_rand_range(&rng, p);
    uint64_t a3 = mcc_rng_rand_range(&rng, p);

    __uint128_t x2 = ((__uint128_t)x * x) % (__uint128_t)p;
    __uint128_t x3 = (x2 * x) % (__uint128_t)p;
    __uint128_t term3 = ((__uint128_t)a3 * x3) % (__uint128_t)p;
    __uint128_t term2 = ((__uint128_t)a2 * x2) % (__uint128_t)p;
    __uint128_t term1 = ((__uint128_t)a1 * x) % (__uint128_t)p;
    __uint128_t sum = (term3 + term2 + term1 + a0) % (__uint128_t)p;

    return (int)((uint64_t)sum % (uint64_t)num_buckets);
}

/* ================================================================
 * Bit Packing/Unpacking
 * ================================================================ */

void mcc_pack_bits(const int *bits, size_t n, uint64_t *out) {
    size_t num_words = mcc_words_for_bits(n);
    memset(out, 0, num_words * sizeof(uint64_t));
    for (size_t i = 0; i < n; i++) {
        if (bits[i]) {
            out[i / 64] |= (1ULL << (i % 64));
        }
    }
}

void mcc_unpack_bits(const uint64_t *packed, size_t n, int *out) {
    for (size_t i = 0; i < n; i++) {
        out[i] = (packed[i / 64] >> (i % 64)) & 1;
    }
}

void mcc_print_binary(uint64_t x, int n_bits) {
    for (int i = n_bits - 1; i >= 0; i--) {
        printf("%c", (x & (1ULL << i)) ? '1' : '0');
    }
}

void mcc_print_bitset(const uint64_t *data, size_t n_bits) {
    size_t num_words = mcc_words_for_bits(n_bits);
    for (size_t w = 0; w < num_words; w++) {
        size_t bits_in_word = (w == num_words - 1 && n_bits % 64)
            ? (n_bits % 64) : 64;
        mcc_print_binary(data[num_words - 1 - w], (int)bits_in_word);
        if (w < num_words - 1) printf(" ");
    }
}

int mcc_popcount(uint64_t x) {
    /* Kernighan's method */
    int count = 0;
    while (x) {
        x &= x - 1;
        count++;
    }
    return count;
}

size_t mcc_popcount_bitset(const uint64_t *data, size_t n_bits) {
    size_t count = 0;
    size_t num_words = mcc_words_for_bits(n_bits);
    for (size_t i = 0; i < num_words; i++) {
        count += mcc_popcount(data[i]);
    }
    return count;
}

/* ================================================================
 * Party Operations
 * ================================================================ */

void mcc_party_init(MCCParty *party, int id, const uint64_t *input,
                    size_t input_bits) {
    party->id = id;
    party->input_size = input_bits;
    party->bits_sent = 0;
    party->bits_received = 0;
    party->round_count = 0;

    size_t num_words = mcc_words_for_bits(input_bits);
    party->input_data = (uint64_t *)calloc(num_words, sizeof(uint64_t));
    if (input && party->input_data) {
        memcpy(party->input_data, input, num_words * sizeof(uint64_t));
    }
}

void mcc_party_reset_counters(MCCParty *party) {
    party->bits_sent = 0;
    party->bits_received = 0;
    party->round_count = 0;
}

int mcc_party_get_bit(const MCCParty *party, size_t pos) {
    if (pos >= party->input_size) return -1;
    return (party->input_data[pos / 64] >> (pos % 64)) & 1;
}

uint64_t mcc_party_get_word(const MCCParty *party, size_t word_idx) {
    size_t num_words = mcc_words_for_bits(party->input_size);
    if (word_idx >= num_words) return 0;
    return party->input_data[word_idx];
}

/* ================================================================
 * Message Operations
 * ================================================================ */

MCCMessage *mcc_message_alloc(int sender, int round, size_t len_bits) {
    MCCMessage *msg = (MCCMessage *)malloc(sizeof(MCCMessage));
    if (!msg) return NULL;
    msg->sender_id = sender;
    msg->round_num = round;
    msg->msg_length = len_bits;
    if (len_bits > 0) {
        size_t words = mcc_words_for_bits(len_bits);
        msg->msg_data = (uint64_t *)calloc(words, sizeof(uint64_t));
    } else {
        msg->msg_data = NULL;
    }
    return msg;
}

void mcc_message_free(MCCMessage *msg) {
    if (msg) {
        free(msg->msg_data);
        free(msg);
    }
}

void mcc_message_set_bit(MCCMessage *msg, size_t pos, int value) {
    if (pos >= msg->msg_length) return;
    if (value) {
        msg->msg_data[pos / 64] |= (1ULL << (pos % 64));
    } else {
        msg->msg_data[pos / 64] &= ~(1ULL << (pos % 64));
    }
}

int mcc_message_get_bit(const MCCMessage *msg, size_t pos) {
    if (pos >= msg->msg_length) return -1;
    return (msg->msg_data[pos / 64] >> (pos % 64)) & 1;
}

MCCMessage *mcc_message_copy(const MCCMessage *msg) {
    MCCMessage *copy = mcc_message_alloc(msg->sender_id, msg->round_num,
                                          msg->msg_length);
    if (copy && msg->msg_data && msg->msg_length > 0) {
        size_t words = mcc_words_for_bits(msg->msg_length);
        memcpy(copy->msg_data, msg->msg_data, words * sizeof(uint64_t));
    }
    return copy;
}

void mcc_message_print(const MCCMessage *msg) {
    printf("  [Msg] sender=P%d round=%d len=%zu content=",
           msg->sender_id, msg->round_num, msg->msg_length);
    if (msg->msg_length > 0) {
        mcc_print_bitset(msg->msg_data, msg->msg_length);
    }
    printf("\n");
}

/* ================================================================
 * Transcript Operations
 * ================================================================ */

void mcc_transcript_init(MCCTranscript *t) {
    t->messages = NULL;
    t->num_messages = 0;
    t->capacity = 0;
    t->total_bits = 0;
}

void mcc_transcript_append(MCCTranscript *t, const MCCMessage *msg) {
    if (t->num_messages >= t->capacity) {
        size_t new_cap = t->capacity == 0 ? 4 : t->capacity * 2;
        t->messages = (MCCMessage *)realloc(t->messages,
            new_cap * sizeof(MCCMessage));
        t->capacity = new_cap;
    }
    /* Shallow copy the message structure but deep copy data */
    t->messages[t->num_messages].sender_id = msg->sender_id;
    t->messages[t->num_messages].round_num = msg->round_num;
    t->messages[t->num_messages].msg_length = msg->msg_length;
    size_t words = mcc_words_for_bits(msg->msg_length);
    if (msg->msg_length > 0) {
        t->messages[t->num_messages].msg_data = (uint64_t *)malloc(
            words * sizeof(uint64_t));
        memcpy(t->messages[t->num_messages].msg_data, msg->msg_data,
               words * sizeof(uint64_t));
    } else {
        t->messages[t->num_messages].msg_data = NULL;
    }
    t->total_bits += msg->msg_length;
    t->num_messages++;
}

void mcc_transcript_clear(MCCTranscript *t) {
    for (size_t i = 0; i < t->num_messages; i++) {
        free(t->messages[i].msg_data);
    }
    free(t->messages);
    t->messages = NULL;
    t->num_messages = 0;
    t->capacity = 0;
    t->total_bits = 0;
}

size_t mcc_transcript_cost(const MCCTranscript *t) {
    return t->total_bits;
}

void mcc_transcript_print(const MCCTranscript *t) {
    printf("Transcript: %zu messages, %zu total bits\n",
           t->num_messages, t->total_bits);
    for (size_t i = 0; i < t->num_messages; i++) {
        mcc_message_print(&t->messages[i]);
    }
}

/* ================================================================
 * Deterministic Protocol Implementation
 * ================================================================ */

void mcc_det_proto_init(MCCDeterministicProtocol *proto, int k, size_t n) {
    proto->num_parties = k;
    proto->speaker_order = NULL;
    proto->num_rounds = 0;
    proto->strategies = (MCCPlayerStrategy *)calloc(k, sizeof(MCCPlayerStrategy));
    proto->aux_data = (void **)calloc(k, sizeof(void *));
    proto->input_bits = n;
    proto->verbose = false;
}

void mcc_det_proto_set_strategy(MCCDeterministicProtocol *proto,
    int player_id, MCCPlayerStrategy strategy, void *aux) {
    if (player_id < 0 || player_id >= proto->num_parties) return;
    proto->strategies[player_id] = strategy;
    proto->aux_data[player_id] = aux;
}

void mcc_det_proto_set_order(MCCDeterministicProtocol *proto,
    const int *order, int num_rounds) {
    free(proto->speaker_order);
    proto->num_rounds = num_rounds;
    proto->speaker_order = (int *)malloc(num_rounds * sizeof(int));
    if (proto->speaker_order && order) {
        memcpy(proto->speaker_order, order, num_rounds * sizeof(int));
    }
}

int mcc_det_proto_execute(MCCDeterministicProtocol *proto,
    const uint64_t **inputs, MCCTranscript *transcript) {
    /* Build party objects from inputs */
    MCCParty *parties = (MCCParty *)malloc(
        proto->num_parties * sizeof(MCCParty));
    for (int i = 0; i < proto->num_parties; i++) {
        mcc_party_init(&parties[i], i, inputs[i], proto->input_bits);
    }

    mcc_transcript_init(transcript);

    /* Execute rounds */
    for (int r = 0; r < proto->num_rounds; r++) {
        int speaker = proto->speaker_order[r];
        if (speaker < 0 || speaker >= proto->num_parties) continue;

        MCCPlayerStrategy strat = proto->strategies[speaker];
        if (!strat) continue;

        MCCStrategyResult res = strat(&parties[speaker], transcript,
                                       NULL, NULL, proto->aux_data[speaker]);

        if (res.len == 0) {
            /* Player halts with output */
            parties[speaker].round_count++;
            int output = res.output;
            /* Cleanup */
            for (int i = 0; i < proto->num_parties; i++) {
                free(parties[i].input_data);
            }
            free(parties);
            return output;
        }

        /* Create and append message */
        MCCMessage *msg = mcc_message_alloc(speaker, r + 1, res.len);
        if (msg && res.bits) {
            size_t words = mcc_words_for_bits(res.len);
            memcpy(msg->msg_data, res.bits, words * sizeof(uint64_t));
        }
        mcc_transcript_append(transcript, msg);

        parties[speaker].bits_sent += res.len;
        parties[speaker].round_count++;
        for (int j = 0; j < proto->num_parties; j++) {
            if (j != speaker) {
                parties[j].bits_received += res.len;
            }
        }

        free(res.bits);
        mcc_message_free(msg);

        if (proto->verbose) {
            printf("Round %d: P%d sent %zu bits\n", r + 1, speaker, res.len);
        }
    }

    /* If protocol didn't halt, return -1 (error) */
    for (int i = 0; i < proto->num_parties; i++) {
        free(parties[i].input_data);
    }
    free(parties);
    return -1;
}

void mcc_det_proto_free(MCCDeterministicProtocol *proto) {
    free(proto->speaker_order);
    free(proto->strategies);
    free(proto->aux_data);
    proto->speaker_order = NULL;
    proto->strategies = NULL;
    proto->aux_data = NULL;
}

MCCDeterministicCost mcc_det_proto_analyze(
    const MCCDeterministicProtocol *proto,
    const MCCInputDistribution *dist) {
    (void)dist;
    MCCDeterministicCost cost;
    cost.num_parties = proto->num_parties;
    cost.num_rounds = proto->num_rounds;

    /*
     * Worst-case communication per party per round:
     * Each message can be at most input_size bits (describing full input).
     * Total worst case = num_parties * num_rounds * input_bits.
     * In practice, efficient protocols achieve much less.
     */
    cost.worst_case_cost = (size_t)proto->num_parties *
                           (size_t)proto->num_rounds *
                           proto->input_bits;

    /* Average case: if distribution is uniform, estimate O(log n) per
       round for efficient protocols */
    cost.average_case_cost = (size_t)proto->num_rounds *
        (size_t)(log2((double)proto->input_bits) + 1);

    return cost;
}

/* ================================================================
 * Randomized Protocol Implementation
 * ================================================================ */

void mcc_rand_proto_init(MCCRandomizedProtocol *proto, int k, size_t n,
    double epsilon, bool use_public_coins) {
    proto->num_parties = k;
    proto->speaker_order = NULL;
    proto->num_rounds = 0;
    proto->strategies = (MCCPlayerStrategy *)calloc(k, sizeof(MCCPlayerStrategy));
    proto->aux_data = (void **)calloc(k, sizeof(void *));
    proto->input_bits = n;
    proto->epsilon = epsilon;
    proto->use_public_coins = use_public_coins;
    mcc_rng_init(&proto->shared_rng, 42);
}

void mcc_rand_proto_set_strategy(MCCRandomizedProtocol *proto,
    int player_id, MCCPlayerStrategy strategy, void *aux) {
    if (player_id < 0 || player_id >= proto->num_parties) return;
    proto->strategies[player_id] = strategy;
    proto->aux_data[player_id] = aux;
}

int mcc_rand_proto_execute(MCCRandomizedProtocol *proto,
    const uint64_t **inputs, MCCTranscript *transcript, int *err_flag) {
    *err_flag = 0;

    MCCParty *parties = (MCCParty *)malloc(
        proto->num_parties * sizeof(MCCParty));
    for (int i = 0; i < proto->num_parties; i++) {
        mcc_party_init(&parties[i], i, inputs[i], proto->input_bits);
    }

    mcc_transcript_init(transcript);

    /* Generate public coins if needed */
    MCCPublicCoins pub_coins;
    memset(&pub_coins, 0, sizeof(pub_coins));
    if (proto->use_public_coins) {
        mcc_rng_init(&pub_coins.rng, mcc_rng_rand64(&proto->shared_rng));
        pub_coins.num_bits = 256; /* sufficient for most protocols */
        pub_coins.shared_bits = (uint64_t *)calloc(
            mcc_words_for_bits(pub_coins.num_bits), sizeof(uint64_t));
        for (size_t i = 0; i < pub_coins.num_bits; i += 64) {
            size_t idx = i / 64;
            pub_coins.shared_bits[idx] = mcc_rng_rand64(&pub_coins.rng);
        }
    }

    /* Generate private coins per player */
    MCCPrivateCoins *priv_coins = (MCCPrivateCoins *)calloc(
        proto->num_parties, sizeof(MCCPrivateCoins));
    for (int i = 0; i < proto->num_parties; i++) {
        priv_coins[i].player_id = i;
        mcc_rng_init(&priv_coins[i].rng,
            mcc_rng_rand64(&proto->shared_rng) ^ (uint64_t)(i * 0x9e3779b9));
        priv_coins[i].num_bits = 256;
        priv_coins[i].private_bits = (uint64_t *)calloc(
            mcc_words_for_bits(priv_coins[i].num_bits), sizeof(uint64_t));
        for (size_t j = 0; j < priv_coins[i].num_bits; j += 64) {
            size_t idx = j / 64;
            priv_coins[i].private_bits[idx] = mcc_rng_rand64(&priv_coins[i].rng);
        }
    }

    /* Execute rounds */
    for (int r = 0; r < proto->num_rounds; r++) {
        int speaker = proto->speaker_order[r];
        if (speaker < 0 || speaker >= proto->num_parties) continue;

        MCCPlayerStrategy strat = proto->strategies[speaker];
        if (!strat) continue;

        MCCStrategyResult res = strat(&parties[speaker], transcript,
            proto->use_public_coins ? &pub_coins : NULL,
            &priv_coins[speaker],
            proto->aux_data[speaker]);

        if (res.len == 0) {
            parties[speaker].round_count++;
            int output = res.output;
            /* Cleanup */
            for (int i = 0; i < proto->num_parties; i++) {
                free(parties[i].input_data);
                free(priv_coins[i].private_bits);
            }
            free(parties);
            free(priv_coins);
            free(pub_coins.shared_bits);
            return output;
        }

        MCCMessage *msg = mcc_message_alloc(speaker, r + 1, res.len);
        if (msg && res.bits) {
            size_t words = mcc_words_for_bits(res.len);
            memcpy(msg->msg_data, res.bits, words * sizeof(uint64_t));
        }
        mcc_transcript_append(transcript, msg);

        parties[speaker].bits_sent += res.len;
        parties[speaker].round_count++;
        for (int j = 0; j < proto->num_parties; j++) {
            if (j != speaker) parties[j].bits_received += res.len;
        }

        free(res.bits);
        mcc_message_free(msg);
    }

    /* Cleanup */
    for (int i = 0; i < proto->num_parties; i++) {
        free(parties[i].input_data);
        free(priv_coins[i].private_bits);
    }
    free(parties);
    free(priv_coins);
    free(pub_coins.shared_bits);
    *err_flag = 1; /* protocol didn't halt */
    return -1;
}

void mcc_rand_proto_free(MCCRandomizedProtocol *proto) {
    free(proto->speaker_order);
    free(proto->strategies);
    free(proto->aux_data);
}

MCCRandomizedCost mcc_rand_proto_analyze(
    const MCCRandomizedProtocol *proto,
    const MCCInputDistribution *dist) {
    (void)dist;
    MCCRandomizedCost cost;
    cost.num_parties = proto->num_parties;
    cost.num_rounds = proto->num_rounds;
    cost.error_probability = proto->epsilon;

    /* Public coin protocols can sometimes use fewer bits because
       shared randomness eliminates need to communicate coin flips. */
    if (proto->use_public_coins) {
        cost.public_coin_cost = (double)proto->num_rounds *
            log2((double)proto->input_bits);
        cost.private_coin_cost = cost.public_coin_cost +
            (double)proto->num_parties * 64.0; /* extra for private random */
    } else {
        cost.private_coin_cost = (double)proto->num_rounds *
            log2((double)proto->input_bits);
        cost.public_coin_cost = 0.0; /* not applicable */
    }

    return cost;
}

/* ================================================================
 * Nondeterministic Protocol
 * ================================================================ */

void mcc_nondet_proto_init(MCCNondeterministicProtocol *proto,
    int k, size_t n, size_t g_bits,
    bool (*verifier)(const uint64_t **, const uint64_t *, size_t, int, size_t)) {
    proto->num_parties = k;
    proto->input_bits = n;
    proto->guess_bits = g_bits;
    proto->verifier = verifier;
}

bool mcc_nondet_proto_verify(const MCCNondeterministicProtocol *proto,
    const uint64_t **inputs) {
    if (!proto->verifier) return false;
    /*
     * In nondeterministic protocols, existence of a guess that
     * makes the verifier accept means the function outputs 1.
     * For 1-inputs, such a guess always exists.
     * For 0-inputs, no guess makes the verifier accept.
     *
     * Here we provide NULL as guess to check if f(x)=0:
     * if verifier accepts NULL guess, f(x)=1; else f(x)=0.
     *
     * In a complete implementation, one would iterate over all
     * possible guess strings.
     */
    return proto->verifier(inputs, NULL, proto->guess_bits,
        proto->num_parties, proto->input_bits);
}

MCCNondeterministicCost mcc_nondet_proto_cost(
    const MCCNondeterministicProtocol *proto) {
    MCCNondeterministicCost cost;
    cost.num_parties = proto->num_parties;
    cost.max_proof_length = proto->guess_bits;
    /* Verification cost: each party sends 1 bit + the proof */
    cost.verification_cost = (size_t)proto->num_parties + proto->guess_bits;
    return cost;
}

/* ================================================================
 * Simultaneous Messages (SM) Protocol
 * ================================================================ */

void mcc_sm_proto_init(MCCSMProtocol *proto, int k, size_t n, size_t m) {
    proto->num_parties = k;
    proto->input_bits = n;
    proto->msg_bits_per_player = m;
    proto->referee = NULL;
}

void mcc_sm_proto_set_referee(MCCSMProtocol *proto,
    int (*ref)(const uint64_t **, int, size_t)) {
    proto->referee = ref;
}

int mcc_sm_proto_execute(const MCCSMProtocol *proto,
    const uint64_t **inputs, MCCTranscript *transcript) {
    if (!proto->referee) return -1;

    mcc_transcript_init(transcript);

    /* Each player generates a message of fixed length from their input */
    uint64_t **messages = (uint64_t **)malloc(
        proto->num_parties * sizeof(uint64_t *));
    for (int i = 0; i < proto->num_parties; i++) {
        size_t words = mcc_words_for_bits(proto->msg_bits_per_player);
        messages[i] = (uint64_t *)calloc(words, sizeof(uint64_t));
        /* Player i sends the first msg_bits_per_player bits of their input
           (in real protocols, this would be a computed sketch) */
        if (inputs[i]) {
            memcpy(messages[i], inputs[i],
                words * sizeof(uint64_t));
        }

        MCCMessage *msg = mcc_message_alloc(i, 1, proto->msg_bits_per_player);
        memcpy(msg->msg_data, messages[i], words * sizeof(uint64_t));
        mcc_transcript_append(transcript, msg);
        mcc_message_free(msg);
    }

    /* Referee computes the result from all messages */
    int result = proto->referee((const uint64_t **)messages,
        proto->num_parties, proto->msg_bits_per_player);

    for (int i = 0; i < proto->num_parties; i++) {
        free(messages[i]);
    }
    free(messages);

    return result;
}

/* ================================================================
 * Coordinator Model Protocol
 * ================================================================ */

void mcc_coord_proto_init(MCCCoordinatorProtocol *proto, int k, size_t n) {
    proto->num_parties = k;
    proto->input_bits = n;
    proto->coordinator_id = k; /* index beyond players */
    proto->round_schedule = NULL;
    proto->max_rounds = 0;
    /* strategies: k players + 1 coordinator */
    proto->strategies = (MCCPlayerStrategy *)calloc(
        k + 1, sizeof(MCCPlayerStrategy));
    proto->aux_data = (void **)calloc(k + 1, sizeof(void *));
}

void mcc_coord_proto_set_coordinator(MCCCoordinatorProtocol *proto,
    MCCPlayerStrategy strat, void *aux) {
    proto->strategies[proto->coordinator_id] = strat;
    proto->aux_data[proto->coordinator_id] = aux;
}

int mcc_coord_proto_execute(MCCCoordinatorProtocol *proto,
    const uint64_t **inputs, MCCTranscript *transcript) {
    MCCParty *parties = (MCCParty *)malloc(
        proto->num_parties * sizeof(MCCParty));
    for (int i = 0; i < proto->num_parties; i++) {
        mcc_party_init(&parties[i], i, inputs[i], proto->input_bits);
    }

    /* Coordinator has no private input */
    MCCParty coordinator;
    mcc_party_init(&coordinator, proto->coordinator_id, NULL, 0);

    mcc_transcript_init(transcript);

    for (int r = 0; r < proto->max_rounds; r++) {
        int actor = proto->round_schedule[r];
        MCCParty *current;
        void *aux;

        if (actor == proto->coordinator_id) {
            current = &coordinator;
            aux = proto->aux_data[proto->coordinator_id];
        } else if (actor >= 0 && actor < proto->num_parties) {
            current = &parties[actor];
            aux = proto->aux_data[actor];
        } else {
            continue;
        }

        MCCPlayerStrategy strat = proto->strategies[actor];
        if (!strat) continue;

        MCCStrategyResult res = strat(current, transcript,
            NULL, NULL, aux);

        if (res.len == 0) {
            current->round_count++;
            int output = res.output;
            for (int i = 0; i < proto->num_parties; i++) {
                free(parties[i].input_data);
            }
            free(coordinator.input_data);
            free(parties);
            return output;
        }

        MCCMessage *msg = mcc_message_alloc(actor, r + 1, res.len);
        if (msg && res.bits) {
            size_t words = mcc_words_for_bits(res.len);
            memcpy(msg->msg_data, res.bits, words * sizeof(uint64_t));
        }
        mcc_transcript_append(transcript, msg);
        current->bits_sent += res.len;
        current->round_count++;

        free(res.bits);
        mcc_message_free(msg);
    }

    for (int i = 0; i < proto->num_parties; i++) {
        free(parties[i].input_data);
    }
    free(coordinator.input_data);
    free(parties);
    return -1;
}

void mcc_coord_proto_free(MCCCoordinatorProtocol *proto) {
    free(proto->round_schedule);
    free(proto->strategies);
    free(proto->aux_data);
}
