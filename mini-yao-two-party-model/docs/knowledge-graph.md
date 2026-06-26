# Knowledge Graph — mini-yao-two-party-model

## L1: Definitions

| # | Item | Status | Code Location |
|---|------|--------|---------------|
| 1 | Communication matrix M_f[x][y] = f(x,y) | Complete | `include/cc_protocol.h:cc_matrix_t` |
| 2 | Deterministic protocol tree | Complete | `include/cc_protocol.h:cc_protocol_t`, `cc_proto_node_t` |
| 3 | Combinatorial rectangle (A×B ⊆ X×Y) | Complete | `include/cc_protocol.h:cc_rectangle_t` |
| 4 | Communication cost C(P) = tree depth | Complete | `cc_protocol_depth()` |
| 5 | Deterministic complexity D(f) | Complete | `cc_compute_deterministic_complexity()` |
| 6 | One-way complexity D¹(f) | Complete | `cc_compute_oneway_complexity()` |
| 7 | Randomized complexity R_pub(f), R_pri(f) | Complete | `include/cc_randomized.h` |
| 8 | Error models (two-sided, one-sided) | Complete | `include/cc_randomized.h:cc_error_model_t` |
| 9 | Distributional complexity D_μ(f) | Complete | `cc_distributional_complexity()` |

## L2: Core Concepts

| # | Item | Status | Code Location |
|---|------|--------|---------------|
| 1 | Protocol partition → monochromatic rectangles | Complete | `cc_matrix_rect_partition()` |
| 2 | Public vs private randomness | Complete | `include/cc_randomized.h` |
| 3 | Yao's Minimax Principle | Complete | `cc_yao_principle_lower_bound()` |
| 4 | Newman's Theorem | Complete | `cc_newman_simulation()` |
| 5 | Fooling set method | Complete | `cc_fooling_set_build_greedy()` |
| 6 | Log-rank lower bound | Complete | `cc_log_rank_bound()` |
| 7 | Rectangle size method | Complete | `cc_rectangle_size_bound()` |
| 8 | Cover number / partition number | Complete | `cc_cover_number_greedy()` |
| 9 | Nondeterministic CC (N(f), coN(f)) | Complete | `cc_nondeterministic_complexity()` |
| 10 | N(f) vs coN(f) exponential separation | Complete | `cc_compute_np_conp_gap()` |

## L3: Mathematical Structures

| # | Item | Status | Code Location |
|---|------|--------|---------------|
| 1 | Communication matrix (dense, GF(2) ops) | Complete | `cc_matrix_rank_gf2()` |
| 2 | Protocol tree (binary, alternating players) | Complete | `src/cc_protocol.c` |
| 3 | Combinatorial rectangles (Cartesian products) | Complete | `cc_rectangle_t` |
| 4 | Probability distributions over X×Y | Complete | `cc_distribution_t` |
| 5 | ε-biased sample spaces (AGHP construction) | Complete | `cc_epsilon_biased_space()` |
| 6 | GF(2^m) field arithmetic for sample spaces | Complete | `gf2m_mul()`, `gf2m_trace()` |
| 7 | Witness/certificate strings | Complete | `cc_witness_t` in `cc_nondeterministic.h` |

## L4: Fundamental Theorems

| # | Theorem | Status | Code Location |
|---|---------|--------|---------------|
| 1 | D(f) ≥ log₂|F| for any fooling set F | Complete | `cc_fooling_set_bound()` |
| 2 | D(f) ≥ log₂ rank_{GF(2)}(M_f) | Complete | `cc_log_rank_bound()` |
| 3 | Newman: R_pri(f) ≤ R_pub(f) + O(log n + log 1/δ) | Complete | `cc_newman_simulation()` |
| 4 | Yao: R_pub(f) = max_μ D_ε^μ(f) | Complete | `cc_yao_principle_lower_bound()` |
| 5 | D(f) ≥ log₂(1/δ_μ) for rectangle-size bound | Complete | `cc_rectangle_size_bound()` |
| 6 | D(f) ≥ log₂(C^P(f)) (partition bound) | Complete | `cc_matrix_rect_partition()` |
| 7 | N(f) = log₂(C^D_1(f)) (cover number) | Complete | `cc_nondeterministic_complexity()` |
| 8 | N(f) vs coN(f) exponential separation | Complete | `cc_compute_np_conp_gap()` |

## L5: Algorithms/Methods

| # | Method | Status | Code Location |
|---|--------|--------|---------------|
| 1 | Gaussian elimination over GF(2) for rank | Complete | `gf2_rank()` in `cc_protocol.c` |
| 2 | Greedy fooling set construction | Complete | `cc_fooling_set_build_greedy()` |
| 3 | Greedy rectangle cover | Complete | `cc_cover_number_greedy()` |
| 4 | Random tape (xoshiro256** PRNG) | Complete | `cc_random_tape_*()` |
| 5 | Monte Carlo error estimation | Complete | `cc_public_coin_estimate_error()` |
| 6 | ε-biased space generation (AGHP 1992) | Complete | `cc_epsilon_biased_space()` |
| 7 | Greedy 1-cover for N(f) | Complete | `cc_one_cover_number()` |
| 8 | Recursive protocol construction from matrix | Complete | `build_protocol_from_matrix()` |

## L6: Canonical Problems

| # | Problem | Status | Code Location |
|---|---------|--------|---------------|
| 1 | EQ_n (Equality) | Complete | `cc_func_eq()`, `cc_func_eq_randomized()` |
| 2 | DISJ_n (Disjointness) | Complete | `cc_func_disj()` |
| 3 | IP_n (Inner Product mod 2) | Complete | `cc_func_ip2()` |
| 4 | GT_n (Greater-Than) | Complete | `cc_func_gt()` |
| 5 | HAM_n,d (Hamming Threshold) | Complete | `cc_func_ham_threshold()` |
| 6 | INDEX_n | Complete | `cc_func_index()` |
| 7 | MEDIAN | Complete | `cc_func_median()` |
| 8 | Pattern Matrix F ∘ g^n | Complete | `cc_func_pattern_matrix()` |

## L7: Applications

| # | Application | Status | Code Location |
|---|-------------|--------|---------------|
| 1 | Streaming space lower bounds | Complete | `cc_streaming_lower_bound()` |
| 2 | VLSI AT² lower bound (Thompson) | Complete | `cc_vlsi_at2_lower_bound()` |
| 3 | Cell-probe data structure lower bounds | Complete | `cc_cell_probe_lower_bound()` |

## L8: Advanced Topics

| # | Topic | Status | Code Location |
|---|-------|--------|---------------|
| 1 | Log-Rank Conjecture (open problem) | Partial | Documented in `docs/gap-report.md` |
| 2 | Approximate rank and randomized CC | Complete | `cc_matrix_approx_rank()` with epsilon-aware bound |
| 3 | Distributional complexity | Complete | `cc_distributional_complexity()` |
| 4 | Nondeterministic CC and N/coN gap | Complete | `cc_nondeterministic_complexity()`, `cc_compute_np_conp_gap()` |

## L9: Research Frontiers

| # | Topic | Status |
|---|-------|--------|
| 1 | Log-rank conjecture (Lovász-Saks 1988, open) | Partial (documented) |
| 2 | Information complexity (Braverman 2012) | Refer to mini-information-complexity |
| 3 | Interactive compression (Barak et al. 2010) | Partial (documented) |
