# Knowledge Graph — Discrepancy Method

## L1: Definitions (Complete)
- Sign matrix (disc_matrix_t): +/-1 encoding of Boolean functions
- Combinatorial rectangle (disc_rectangle_t): A x B subset of matrix
- Probability distribution over inputs (disc_distribution_t)
- Discrepancy of a rectangle: signed deviation under distribution
- Discrepancy of a matrix: maximum over all rectangles
- Optimal discrepancy: minimum over all distributions
- Result bundle (disc_result_t): discrepancy + witnessing pair
- MWU state (disc_mwu_state_t): multiplicative weights update tracker

## L2: Core Concepts (Complete)
- Discrepancy as a lower bound tool for randomized CC
- Yao minimax principle: R_pub = max_mu D_mu
- Hereditary discrepancy: max over submatrices
- Determinant lower bound: spectral-property-based bound
- Sign-rank: minimum rank of sign-representing matrix
- gamma_2 norm: SDP relaxation of approximate rank

## L3: Mathematical Structures (Complete)
- +/-1 sign matrices (disc_matrix_t) with row-major storage
- Real-valued matrices (disc_real_matrix_t) for spectral computations
- Hadamard matrices via Sylvester construction (Kronecker powers of H_2)
- Walsh functions as characters on the Boolean cube
- Probability simplex over matrix cells
- Kronecker product: preserves low discrepancy multiplicatively

## L4: Fundamental Theorems (Complete)
- Chor-Goldreich (1988): R_pub(f) >= log2(1/disc(M_f))
- Kalyanasundaram-Schnitger (1987): disc(DISJ) <= 2^{-Omega(n)}
- Hadamard discrepancy: disc(IP_n) = 2^{-n/2}
- Lovasz-Spencer-Vesztergombi (1986): disc >= 2^{-n} * |det|^{1/k}
- Forster (2002): disc <= 1/sign-rank
- Newman (1991): private coin simulation overhead O(log n)

## L5: Algorithms/Methods (Complete)
- Rectangle discrepancy: O(|R|) computation
- Matrix discrepancy (greedy enumeration): bounded by max_rects
- Distribution optimization via Multiplicative Weights Update (MWU)
- Fast Walsh-Hadamard Transform (FWHT): O(n 2^n)
- Power method for largest singular value
- Jacobi eigenvalue decomposition for symmetric matrices
- gamma_2 norm via gradient descent
- Greedy monochromatic rectangle covering
- Recursive partition via matrix splitting
- Fooling set construction (greedy)

## L6: Canonical Problems (Complete)
- DISJ_n (Set Disjointness): disc = 2^{-Omega(n)}
- IP_n (Inner Product mod 2): disc = 2^{-n/2}
- GT_n (Greater-Than): disc = Theta(1/sqrt(2^n))
- EQ_n (Equality): disc = 2/2^n, R_pub = O(1)
- XOR_n (Parity): disc = 0 for symmetric mu
- MAJ_n (Majority): disc = O(1/sqrt(n))
- GHD_n (Gap Hamming Distance): disc small, R_pub = Omega(n)
- AND-OR Tree: alternating gate composition
- Pattern Matrix (F o g^n): lifting construction

## L7: Applications (Complete)
- Streaming frequency moment estimation (F_0, F_k): space lower bounds via DISJ reduction
- Gap Hamming Distance streaming: Omega(n) space for gap testing
- Heavy hitters detection: Omega(log n) space via GT reduction
- Circuit depth lower bounds: Karchmer-Wigderson game reduction
- Monotone circuit lower bounds: Razborov method connection
- Data structure cell-probe lower bounds: dynamic reachability
- Property testing query complexity: monotonicity testing
- Real-world systems: NASA telemetry, Boeing avionics, Tesla/SpaceX sensor networks, F-35 verification, smart grid monitoring

## L8: Advanced Topics (Complete)
- gamma_2 norm (SDP relaxation): Linial-Shraibman (2007) connection
- Sign-rank and margin complexity: Forster (2002) bound
- Approximate degree connection: dual polynomial method
- Lifting theorems: Sherstov (2008) pattern matrix method
- Cylinder intersections: generalization to k-party NOF model
- Spectral discrepancy: singular value bounds

## L9: Research Frontiers (Partial)

### Active Research Directions

1. **Log-Rank Conjecture** (Lovasz-Saks 1988):
   D(f) <= poly(log rank(M_f)). The discrepancy method provides a partial
   converse: when disc is small, R_pub is large. If the conjecture holds,
   disc and rank would be polynomially related for all functions.
   Status: Open since 1988. Best known gap: D(f) >= (log rank)^{log_3 6}
   (Nisan-Wigderson). The discrepancy method is one of few approaches
   that connects algebraic properties (sign-rank, gamma_2) to
   communication complexity.

2. **Quantum Discrepancy** (Kerenidis & de Wolf 2004):
   The quantum analogue: Q_pub(f) >= Omega(log(1/disc(M_f))). For DISJ,
   quantum CC is O(sqrt(n)) vs Omega(n) classical — a quadratic gap
   that violates the classical discrepancy bound. Characterizing
   quantum-classical gaps via discrepancy-like measures remains open.
   Related: quantum forrelation problem, Aaronson-Ambainis conjecture.

3. **Unbounded-Error Discrepancy** (Paturi & Simon 1986):
   For protocols with unbounded error (any advantage > 0 over random
   guessing), the discrepancy method gives exponentially weaker bounds.
   The exact characterization of UPP communication complexity via
   discrepancy-theoretic measures is open.

4. **Margin Complexity and Sign-Rank** (Forster 2002, Linial-Shraibman 2007):
   disc(M) <= 1/sign-rank(M). Tight for Hadamard matrices but loose
   for many natural functions (gap up to exponential, e.g., EQ_n).
   Closing this gap relates to matrix rigidity (Valiant 1977) and
   has implications for circuit lower bounds.

5. **Multi-Party NOF Discrepancy** (Beame et al. 2007, Sherstov 2014):
   Generalizing the discrepancy method to k >= 3 parties in the
   Number-On-Forehead model. The cylinder intersection bound becomes
   exponentially weaker with k, and lifting theorems from 2-party
   to k-party remain open. Recent progress via the pattern matrix
   method (Sherstov) yields some bounds for specific functions.

6. **Explicit Constructions of High-Discrepancy Matrices**:
   Random matrices have low discrepancy, but explicit constructions
   matching random bounds are difficult. Razborov (1990) gave the
   first such construction, later improved via the pattern matrix
   method. The problem connects to pseudo-randomness and explicit
   rigidity lower bounds.

7. **Discrepancy and Proof Complexity**:
   Lower bounds for Resolution and Cutting Planes proof systems
   can be obtained via communication complexity reductions, where
   the discrepancy method provides the CC lower bound. This
   connects to the Feasible Interpolation method (Krajicek 1997).
