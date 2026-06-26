# Knowledge Graph -- Rectangle Rank Method

## L1: Definitions

| # | Concept | C Implementation | Lean Formalization |
|---|---------|-----------------|-------------------|
| 1 | Communication matrix M_f[x][y] = f(x,y) | pm1_matrix_t, real_matrix_t | CommMatrix n m |
| 2 | Rank over GF(2) | rank_gf2() | (defined but not computed) |
| 3 | Rank over R | rank_real() | (defined but not computed) |
| 4 | Rank over GF(p) | rank_gfp() | (defined but not computed) |
| 5 | Deterministic CC: D(f) | log_rank_bound_gf2/real() | ProtocolTree depth |
| 6 | Approximate rank: rank_eps(M) | approx_rank_svd(), approx_rank_discretized() | (not formalized) |
| 7 | Sign-rank | sign_rank_lower_bound() | SignRank M d |
| 8 | Nonnegative rank | nonnegative_rank_lower_bound() | (not formalized) |
| 9 | gamma_2 factorization norm | gamma2_dual(), gamma2_sdp() | (not formalized) |
| 10 | Log-rank conjecture | lrc_check(), lrc_effective_degree() | LogRankConjecture |
| 11 | Monochromatic rectangle | rectangle_t, rectangle_cover_t | (not formalized) |
| 12 | Protocol tree | protocol_node_t, protocol_tree_t | ProtocolTree n m |
| 13 | Fooling set | fooling_set_t | FoolingSet n m M |
| 14 | Rectangle partition | rectangle_cover_t | (not formalized) |
| 15 | Discrepancy | disc_mu(M) | Discrepancy M mu |
| 16 | Margin complexity | margin_compute() | (not formalized) |

## L2: Core Concepts

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Log-rank lower bound: D(f) >= log2(rank(M_f)) | log_rank_bound_gf2/real() |
| 2 | Protocol -> rectangle partition equivalence | protocol_to_partition(), partition_to_protocol() |
| 3 | Rectangle cover number = 2^{D(f)} | rectangle_cover_cc_bound() |
| 4 | Fooling set -> lower bound | fooling_set_bound(), fooling_set_find_greedy() |
| 5 | Approximate rank -> randomized CC | approx_rank_svd() + Krause bound |
| 6 | Sign-rank -> randomized CC (Forster) | forster_bound() |
| 7 | gamma_2 norm -> randomized CC | randomized_bound_from_gamma2() |
| 8 | Discrepancy -> distributional CC | discrepancy_lower_bound() |
| 9 | Nonnegative rank -> randomized CC | nonnegative_rank_lower_bound() |
| 10 | Rank over different fields | rank_gf2(), rank_gfp(), rank_real() |
| 11 | Rectangle-rank connection | protocol_to_partition() |
| 12 | XOR functions: rank = Fourier sparsity | xor_function_upper_bound() |
| 13 | Grothendieck inequality | grothendieck_bound() |
| 14 | Forster transformation | forster_bound(), sign_rank_from_margin() |
| 15 | Johnson-Lindenstrauss -> approximate rank | approx_rank_jl_bound() |

## L3: Mathematical Structures

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | +/-1 communication matrix | pm1_matrix_t |
| 2 | Real-valued matrix | real_matrix_t |
| 3 | GF(2) matrix (bit-vector rows) | rank_gf2() with uint64_t |
| 4 | GF(p) matrix | rank_gfp() |
| 5 | Protocol binary tree | protocol_node_t, protocol_tree_t |
| 6 | Rectangle (row subset x col subset) | rectangle_t |
| 7 | Monochromatic rectangle partition | rectangle_cover_t |
| 8 | Fooling set | fooling_set_t, k_fooling_set_t |
| 9 | Singular value decomposition | singular_values() |
| 10 | Hadamard matrix (Sylvester) | real_matrix_fill_hadamard() |
| 11 | Upper triangular matrix (GT) | rank_gt() |
| 12 | Operator norm ball | operator_norm_inf_to_1() |
| 13 | Cut seminorm | cut_norm() |
| 14 | Burer-Monteiro factorization | gamma2_sdp() |

## L4: Fundamental Laws (Theorems)

| # | Theorem | Statement | Implementation |
|---|---------|-----------|---------------|
| 1 | Mehlhorn-Schmidt (1982) | D(f) >= log2 rank(M_f) | log_rank_bound_gf2/real() |
| 2 | Protocol-Rectangle Equivalence | D(f) = ceil(log2 C^P(f)) | protocol_to_partition() |
| 3 | Fooling Set Lower Bound | D(f) >= log2(|S|) | fooling_set_bound() |
| 4 | Krause (1996) | R_pub >= log2 rank_{1/3} | approx_rank_svd() |
| 5 | Forster (2002) | R_pub >= log(sign-rank) - 3 | forster_bound() |
| 6 | Linial-Shraibman (2009) | R_pub >= log(gamma_2) - O(1) | randomized_bound_from_gamma2() |
| 7 | Grothendieck Inequality | gamma_2 <= K_G * ||M||_{inf->1} | grothendieck_bound() |
| 8 | Lovett (2014) | D(f) <= O(sqrt(rank) log rank) | lovett_upper_bound() |
| 9 | Sign-rank <= 2^{D(f)} | Protocol -> sign representation | sign_rank_upper_from_protocol() |
| 10 | Discrepancy Lower Bound | D_mu(f) >= log(1/(2*disc)) | discrepancy_lower_bound() |
| 11 | Johnson-Lindenstrauss | rank_eps <= O(log(nm)/eps^2) | approx_rank_jl_bound() |
| 12 | Alon (2009) | rank_eps >= log(1/eps)*rank_GF(2)(sign) | approx_rank_discretized() |
| 13 | Discrepancy-Gamma2 | gamma_2 = Theta(1/disc) | discrepancy_from_gamma2() |

## L5: Algorithms/Methods

| # | Algorithm | Complexity | Implementation |
|---|-----------|-----------|---------------|
| 1 | GF(2) Gaussian elimination (64-bit) | O(n^2 m/64) | rank_gf2() |
| 2 | Real rank via Modified Gram-Schmidt (QR) | O(nm*min(n,m)) | rank_real() |
| 3 | GF(p) Gaussian elimination | O(n^2 m) | rank_gfp() |
| 4 | Singular values via power iteration | O(k*n^2*iters) | singular_values() |
| 5 | Approximate rank via epsilon-net | O(nm + rank) | approx_rank_discretized() |
| 6 | Sign-rank via voted perceptron | O(d*nm*updates) | sign_rank_perceptron() |
| 7 | Sign-rank via margin maximization | O(d*nm*iters) | sign_rank_greedy() |
| 8 | gamma_2 via dual formulation | O(mn*iters) | gamma2_dual() |
| 9 | gamma_2 via Burer-Monteiro SDP | O(mnr*iters) | gamma2_sdp() |
| 10 | Cut norm via greedy rounding | O(mn) | cut_norm() |
| 11 | Nonnegative rank via rectangle cover | O(mn) | nonnegative_rank_rectangle_bound() |
| 12 | Fooling set via greedy search | O(n^2*2^n) | fooling_set_find_greedy() |
| 13 | Protocol from rectangle partition | O(C*log C) | partition_to_protocol() |
| 14 | Rectangle extraction from protocol | O(leaves*mn) | protocol_to_partition() |
| 15 | Hadamard matrix (Sylvester) | O(N^2) | real_matrix_fill_hadamard() |
| 16 | Discrepancy estimation | O(mn*iters) | discrepancy_uniform() |

## L6: Canonical Problems

| # | Problem | Rank | Lower Bound | Implementation |
|---|---------|------|-------------|---------------|
| 1 | EQ_n: f(x,y) = 1 iff x=y | rank = 2^n | D(EQ_n) >= n | rank_eq() |
| 2 | IP_n: f(x,y) = <x,y> mod 2 | rank = 2^n-1 (GF(2)) | D(IP_n) >= n-1 | rank_ip2() |
| 3 | DISJ_n: disjointness | rank = 2^n | D(DISJ_n) >= n | rank_disj() |
| 4 | GT_n: greater-than (lex) | rank = n+1 (R) | D(GT_n) >= log(n+1) | rank_gt() |
| 5 | Pattern Matrix F o g^n | rank = (rank(g))^n | lifting theorem | rank_pattern_matrix() |
| 6 | Inner Product mod p | rank = p^n | D >= n*log p | rank_gfp() |

## L7: Applications

| # | Application | Implementation |
|---|------------|---------------|
| 1 | Streaming lower bounds (EQ_n -> distinct elements) | rank_eq() bound |
| 2 | Data structure lower bounds (GT_n -> predecessor) | rank_gt() bound |
| 3 | Circuit complexity (IP_n -> AC0 lower bound) | rank_ip2() bound |
| 4 | Extended formulations (nonnegative rank -> LP size) | nonnegative_rank_lower_bound() |

## L8: Advanced Topics

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Log-rank conjecture (open since 1988) | lrc_check(), lovett_analyze() |
| 2 | Lovett's O(sqrt(rank) log rank) bound | lovett_upper_bound() |
| 3 | Grothendieck inequality in CC | grothendieck_bound() |
| 4 | Sign-rank/margin/randomized CC connection | forster_bound(), margin_compute() |
| 5 | Discrepancy method | discrepancy_lower_bound() |
| 6 | XOR function special case | xor_function_upper_bound() |

## L9: Research Frontiers

| # | Topic | Status |
|---|-------|--------|
| 1 | Log-rank conjecture | Open since 1988; analysis via lrc_check() |
| 2 | Approximate log-rank conjecture | Equivalent to log-rank conjecture |
| 3 | Quantum log-rank conjecture | Stronger form; quantum_log_rank placeholder |
| 4 | PFR conjecture and rank | Connection via additive combinatorics |
| 5 | Lifting theorems | Pattern matrix construction |
