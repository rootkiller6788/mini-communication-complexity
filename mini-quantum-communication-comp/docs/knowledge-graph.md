# Knowledge Graph — mini-quantum-communication-comp

## L1: Definitions
- Qubit: complex amplitudes |psi> = alpha|0> + beta|1>
- Quantum state vector: 2^n dimensional Hilbert space
- Density matrix: mixed state, positive semi-definite, trace 1
- EPR pair (Bell state): maximally entangled 2-qubit state |Phi+>
- Superdense coding: 1 qubit + 1 ebit = 2 cbits
- Quantum teleportation: 1 ebit + 2 cbits = 1 qubit
- Quantum communication complexity Q(f): min qubits for error <= 1/3
- Entanglement-assisted communication model
- Holevo bound: n qubits <= n classical bits
- Quantum fingerprint: O(log n) qubit state encoding n-bit string

## L2: Core Concepts
- Quantum advantage in communication: exponential (EQ, Matching), quadratic (DISJ)
- SWAP test for state comparison
- Grover search in communication model
- Quantum-classical separations (unconditional)
- Entanglement as communication resource
- Quantum simultaneous message passing (SMP) model
- Quantum one-way vs two-way communication
- Exponential separation: HM_n, MATCHING, VSP

## L3: Mathematical Structures
- Bloch sphere representation: (theta, phi) -> qubit state
- Complex vector spaces, tensor products
- Density matrices: Hermitian, PSD, trace 1
- Pauli matrices X, Y, Z + Hadamard H
- Bell basis: |Phi+/->, |Psi+/->
- GF(2) rank of communication matrix
- Fourier characters over {0,1}^n
- Approximate degree of Boolean functions

## L4: Fundamental Theorems
- Holevo's Theorem (1973): n qubits => I(X:Y) <= n
- Nayak's Theorem (1999): Q(f) >= (1/2)log rank(M_f)
- Kremer's Theorem (1995): quantum log-rank lower bound
- Razborov's Theorem (2002): Q(DISJ_n) = Omega(sqrt(n))
- BCWW Fingerprinting Lemma: Q(EQ_n) = O(log n)
- Bar-Yossef-Jayram-Kerenidis: Q(HM_n) = O(log n) vs R=Omega(sqrt(n))
- Gavinsky et al.: Q||(MATCHING) = O(log n) vs R||=Omega(sqrt(n))

## L5: Algorithms/Methods
- SWAP test algorithm
- Quantum fingerprinting (BCWW construction)
- Reed-Solomon based fingerprint codes
- Grover search in communication model
- Quantum counting for Hamming distance estimation
- Superdense coding encode/decode
- Quantum teleportation protocol
- Jacobi eigenvalue algorithm for entropy computation

## L6: Canonical Problems
- EQ_n: Equality (Q=O(log n), D=n+1)
- DISJ_n: Disjointness (Q=Theta(sqrt n), D=Theta(n))
- IP_n: Inner Product mod 2 (Q=Theta(n), D=Theta(n))
- GT_n: Greater-Than (Q=O(log n), D=n+1)
- HAM_n: Hamming Distance (Q=O(log n/eps))
- MATCHING: Q||=O(log n), R||=Omega(sqrt n)
- HM_n: Hidden Matching (Q=O(log n), R->=Omega(sqrt n))
- VSP_n: Vector in Subspace (Q=O(log n), R=Omega(n))

## L7: Applications
- Quantum set reconciliation (A==B with O(log N) qubits)
- Quantum database record matching
- Quantum authentication via fingerprinting
- QKD authentication preamble
- Data stream lower bounds via quantum CC

## L8: Advanced Topics
- Pattern matrix method (Sherstov 2008)
- Approximate degree and quantum lower bounds
- Exponential quantum-classical separations
- Quantum SMP model lower bounds
- Entanglement-assisted classical communication
- Coherent quantum protocols
- Quantum de Finetti theorem for CC
- QRAC: (2,1,0.85), (3,1,0.79) codes
- Log-rank conjecture status (quantum version)
- Quantum information complexity

## L9: Research Frontiers
- Log-rank conjecture: Is Q(f) = Theta(log rank)?
- Direct sum for quantum CC: Is Q(f^k) = k*Q(f)?
- Quantum vs EACC: equivalent power?
- VSP and stronger exponential separations
- Quantum CC in the noisy intermediate-scale quantum era
