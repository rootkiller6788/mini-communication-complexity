# Knowledge Graph — mini-direct-sum-theorem

## L1: Definitions

| Entry | Location | Status |
|-------|----------|--------|
| Direct sum instance (ds_instance_t) | `include/direct_sum.h` | Complete |
| Direct sum result (ds_result_t) | `include/direct_sum.h` | Complete |
| Base function type (ds_func_t) | `include/direct_sum.h` | Complete |
| Multi-bit function type (ds_func_multi_t) | `include/direct_sum.h` | Complete |
| Direct product instance (dp_instance_t) | `include/direct_product.h` | Complete |
| Information complexity transcript (ic_transcript_t) | `include/info_complexity.h` | Complete |
| Empirical distribution (ic_empirical_dist_t) | `include/info_complexity.h` | Complete |
| Amortization tracker (dsa_tracker_t) | `include/direct_sum_amortization.h` | Complete |
| Growth class enum (dsa_growth_class_t) | `include/direct_sum_amortization.h` | Complete |
| Communication matrix for f^n (ds_matrix_t) | `include/direct_sum.h` | Complete |

## L2: Core Concepts

| Entry | Location | Status |
|-------|----------|--------|
| Apply f^n (compute all n outputs) | `src/direct_sum.c` | Complete |
| Output comparison (equality, Hamming) | `src/direct_sum.c` | Complete |
| Tensor product rank | `src/direct_sum.c` | Complete |
| Log-rank additivity | `src/direct_sum.c` | Complete |
| Error amplification via repetition | `src/direct_product.c` | Complete |
| Independent success probability | `src/direct_product.c` | Complete |
| Entropy and mutual information | `src/info_complexity.c` | Complete |
| Information cost of protocols | `src/info_complexity.c` | Complete |
| Gap analysis and savings ratio | `src/direct_sum.c` | Complete |
| Amortized per-copy cost | `src/direct_sum.c` | Complete |

## L3: Mathematical Structures

| Entry | Location | Status |
|-------|----------|--------|
| Kronecker product communication matrix | `include/direct_sum.h` | Complete |
| Implicit matrix entry computation | `src/direct_sum.c` | Complete |
| Probability distributions (uniform, product) | `src/info_complexity.c` | Complete |
| Cost function models (power law fitting) | `src/direct_sum_amortization.c` | Complete |
| Growth rate classification | `src/direct_sum_amortization.c` | Complete |
| Transcript compression model | `src/info_complexity.c` | Complete |

## L4: Fundamental Theorems

| Theorem | Location | Status |
|---------|----------|--------|
| Trivial upper bound: D(f^n) <= n*D(f) | `src/direct_sum.c` | Complete |
| FKN lower bound: D(f^n) >= Omega(n*sqrt(D(f))) | `src/direct_sum.c` | Complete |
| Strong direct sum: D(f^n) = Theta(n*D(f)) | `src/direct_sum.c` | Complete |
| Randomized DS via IC: R(f^n) ~ n*IC(f) | `src/direct_sum.c` | Complete |
| IC additivity: IC(f^n) = n*IC(f) | `src/direct_sum.c` | Complete |
| Distributional DS: D_mu^n(f^n) = n*D_mu(f) | `src/direct_sum.c` | Complete |
| IC to CC lower bound: R(f) >= IC(f) | `src/info_complexity.c` | Complete |
| Compression theorem: R(f) <= O(IC(f)*log IC) | `src/info_complexity.c` | Complete |
| IC chain rule | `src/info_complexity.c` | Complete |
| Raz direct product | `src/direct_product.c` | Complete |
| KSW direct product | `src/direct_product.c` | Complete |
| Sherstov pattern matrix DP | `src/direct_product.c` | Complete |
| Yaos XOR Lemma | `src/direct_product.c` | Complete |
| Distributional direct product | `src/direct_product.c` | Complete |
| Quantum direct product | `src/direct_product.c` | Complete |

## L5: Algorithms/Methods

| Algorithm | Location | Status |
|-----------|----------|--------|
| Naive independent repetition protocol | `src/direct_sum.c` | Complete |
| Amortized compression protocol | `src/direct_sum.c` | Complete |
| EQ^n amortized protocol (batch hashing) | `src/direct_sum.c` | Complete |
| Shared randomness protocol | `src/direct_sum.c` | Complete |
| Transcript compression protocol | `src/direct_sum.c` | Complete |
| Independent DP repetition | `src/direct_product.c` | Complete |
| Adaptive DP repetition | `src/direct_product.c` | Complete |
| Majority-vote amplification | `src/direct_product.c` | Complete |
| Monte Carlo IC estimation | `src/info_complexity.c` | Complete |
| Rectangle partition IC bound | `src/info_complexity.c` | Complete |
| Hardest distribution search | `src/info_complexity.c` | Complete |
| Sorted batch processing | `src/direct_sum_amortization.c` | Complete |
| Divide-and-conquer batch | `src/direct_sum_amortization.c` | Complete |
| Hash-based batch verification | `src/direct_sum_amortization.c` | Complete |
| Cost sharing via prefix analysis | `src/direct_sum_amortization.c` | Complete |

## L6: Canonical Problems

| Problem | Location | Status |
|---------|----------|--------|
| EQ^n deterministic | `src/direct_sum.c` | Complete |
| EQ^n randomized | `src/direct_sum.c` | Complete |
| DISJ^n deterministic | `src/direct_sum.c` | Complete |
| DISJ^n randomized | `src/direct_sum.c` | Complete |
| IP^n deterministic | `src/direct_sum.c` | Complete |
| GT^n deterministic | `src/direct_sum.c` | Complete |
| DS exponent estimation | `src/direct_sum.c` | Complete |
| Input generation (random, correlated) | `src/direct_sum.c` | Complete |
| EQ/DISJ/IP hardness under DP | `src/direct_product.c` | Complete |
| IC of EQ/DISJ/IP/GT/AND_n | `src/info_complexity.c` | Complete |
| Amortized EQ/DISJ/GT efficiency | `src/direct_sum_amortization.c` | Complete |

## L7: Applications

| Application | Location | Status |
|-------------|----------|--------|
| Streaming lower bounds | `src/direct_sum_applications.c` | Complete |
| Data structure lower bounds | `src/direct_sum_applications.c` | Complete |
| Differential privacy | `src/direct_sum_applications.c` | Complete |
| Distributed computing (CONGEST, MapReduce) | `src/direct_sum_applications.c` | Complete |
| Circuit lower bounds (KW game) | `src/direct_sum_applications.c` | Complete |
| Proof complexity (Resolution, CP) | `src/direct_sum_applications.c` | Complete |

## L8: Advanced Topics

| Topic | Location | Status |
|-------|----------|--------|
| AM Communication direct sum | `src/direct_sum_applications.c` | Complete |
| SMP direct sum | `src/direct_sum_applications.c` | Complete |
| Bounded-round direct sum | `src/direct_sum_applications.c` | Complete |
| Bounded-error scaling | `src/direct_sum_applications.c` | Complete |
| Quantum direct sum | `src/direct_sum_applications.c` | Complete |
| Informational limit of amortization | `src/direct_sum_amortization.c` | Complete |

## L9: Research Frontiers

| Topic | Location | Status |
|-------|----------|--------|
| Strong direct sum conjecture | `src/direct_sum_applications.c` | Complete |
| Quantum DS improvement (open) | `src/direct_sum_applications.c` | Partial |
| Multi-party direct sum | Documented | Partial |
| DS for non-Boolean functions | Documented | Partial |
