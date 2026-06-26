# Knowledge Graph -- mini-information-complexity

## L1: Definitions -- Complete

- [x] Binary entropy H(p)
- [x] Discrete entropy H(P)
- [x] Joint entropy H(X,Y)
- [x] Conditional entropy H(X|Y), H(Y|X)
- [x] Mutual information I(X;Y)
- [x] Conditional mutual information I(X;Y|Z)
- [x] KL divergence D_KL(P||Q)
- [x] Jensen-Shannon divergence JSD
- [x] Total correlation C(X1,...,Xn)
- [x] Communication transcript Pi
- [x] Information cost IC_mu(Pi)
- [x] Internal IC: I(Pi;X|Y)+I(Pi;Y|X)
- [x] External IC: I(Pi;X,Y)
- [x] Prior-free IC: max_mu IC_mu(f,eps)
- [x] Amortized IC: IC(f^k)/k
- [x] Joint distribution mu over X x Y
- [x] Deterministic protocol tree
- [x] Randomized protocol
- [x] Combinatorial rectangle
- [x] Rectangle partition

## L2: Core Concepts -- Complete

- [x] Information as a resource in communication
- [x] Transcripts as random variables
- [x] Conditional mutual information chain rule
- [x] Information cost as conditional mutual information
- [x] Additivity of IC for independent copies
- [x] Data processing inequality for IC
- [x] Protocol compression
- [x] Rectangle-based lower bounds
- [x] Public vs private randomness in IC
- [x] Monte Carlo IC estimation

## L3: Mathematical Structures -- Complete

- [x] Joint distribution over finite domains
- [x] Product distributions
- [x] Correlated distributions (parameterized by rho)
- [x] Binary symmetric distributions
- [x] Empirical distribution from samples
- [x] Conditional distributions P(X|Y=y), P(Y|X=x)
- [x] Alias method for O(1) sampling
- [x] Rejection sampling
- [x] Correlated sampling (Holenstein)
- [x] Protocol tree DAG structure
- [x] Rectangle partition as matrix decomposition

## L4: Fundamental Theorems -- Complete

- [x] Information cost lower bound: D_mu(f) >= IC_mu(Pi)
- [x] Braverman compression theorem: CC <= O(IC log IC)
- [x] Chain rule for information cost
- [x] Data processing inequality for IC
- [x] Direct sum theorem: IC(f^k,mu^k) = k*IC(f,mu)
- [x] Information = Amortized Communication (Braverman-Rao 2011)
- [x] XOR lemma for information complexity
- [x] Direct product theorem
- [x] Shannon source coding (one-way CC)
- [x] Gibbs inequality: D_KL >= 0

## L5: Algorithms/Methods -- Complete

- [x] Monte Carlo IC estimation
- [x] Empirical entropy estimation (plug-in, Miller-Madow, Chao-Shen)
- [x] Vose alias method for sampling
- [x] Rejection sampling for compression
- [x] Holenstein correlated sampling
- [x] Protocol tree pruning (Braverman compression)
- [x] Sequential protocol composition
- [x] Interleaved protocol composition
- [x] Rectangle partition extraction from protocols
- [x] IC computation from rectangle partitions

## L6: Canonical Problems -- Complete

- [x] EQ_n: IC = O(1)
- [x] DISJ_n: IC = Theta(n)
- [x] IP_n: IC = Theta(n)
- [x] GT_n: IC = O(log n)
- [x] INDEX_n: IC = Theta(n)
- [x] MEDIAN_n: IC = O(log n)
- [x] HAM_<=d: IC = Theta(d log(n/d))
- [x] MAJ_n: IC = Theta(n)

## L7: Applications -- Complete

- [x] Streaming space lower bounds (BJKS 2004)
- [x] Distributed computing tradeoffs
- [x] Data structure cell-probe lower bounds

## L8: Advanced Topics -- Partial (2/5)

- [x] Braverman interactive compression
- [x] Correlated sampling for protocol simulation
- [ ] Direct product simulation
- [ ] Smooth max-information
- [ ] Zero-error IC

## L9: Research Frontiers -- Partial

- [ ] Interactive coding theory
- [ ] Information-theoretic DP
- [ ] Quantum information complexity
- [ ] Martingale-based IC analysis
