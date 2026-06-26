# Knowledge Graph — mini-lifting-theorems

## L1: Definitions
- [x] Boolean function f: {0,1}^n → {0,1} (`bool_func_t`)
- [x] Decision tree (DT) (`decision_tree_t`, `dt_node_t`)
- [x] DT depth, size, leaves
- [x] Deterministic DT complexity D^dt(f)
- [x] Randomized DT (`random_decision_tree_t`)
- [x] Gadget g: X × Y → {0,1} (`gadget_t`)
- [x] Composed function F = f ∘ g^n (`composed_func_t`)
- [x] Communication matrix M_F (`cc_matrix_t`)
- [x] Composed input pairs (`composed_input_t`)
- [x] Lifting theorem statement

## L2: Core Concepts
- [x] Query-to-communication lifting
- [x] Simulation direction: DT → CC protocol
- [x] Upper bound: D(F) ≤ D^dt(f) · D(g)
- [x] Lower bound: D(F) ≥ D^dt(f) · (log χ(g) - O(1))
- [x] Fooling set lower bound
- [x] Log-rank lower bound
- [x] Discrepancy method for composed functions
- [x] Certificate complexity C(f)
- [x] Sensitivity s(f)
- [x] Block sensitivity bs(f)
- [x] Randomized decision tree complexity R^dt(f)

## L3: Mathematical Structures
- [x] Boolean hypercube and subcubes (`subcube_t`, `cube_bit_t`)
- [x] Communication matrices over GF(2) and reals
- [x] Matrix rank computation (GF(2) Gaussian elimination)
- [x] Combinatorial rectangles (`cc_rect_t`, `composed_rectangle_t`)
- [x] Monochromatic rectangles
- [x] Partition number χ(F)
- [x] Cover number C^D(F)
- [x] Fooling sets (`fooling_entry_t`)
- [x] Discrepancy under uniform distribution
- [x] Kronecker (tensor) product structure
- [x] Fourier/Walsh-Hadamard transform
- [x] Approximate degree deg_ε(f)
- [x] Exact degree deg(f)
- [x] Adversary bound ADV(f)

## L4: Fundamental Laws
- [x] Deterministic Lifting Theorem (Göös-Pitassi-Watson 2015)
- [x] Raz-McKenzie Simulation Theorem (1999)
- [x] Log-rank lower bound for CC
- [x] Discrepancy lower bound for CC
- [x] Partition number characterization
- [x] Sensitivity Theorem (Huang 2019)
- [x] Nisan's D^dt ≤ C · bs bound
- [x] Beals-Buhrman-Cleve-Mosca-de Wolf bound
- [x] Quantum lifting (Lee-Shraibman 2009)
- [x] Randomized lifting theorem

## L5: Algorithms/Methods
- [x] GF(2) Gaussian elimination for matrix rank
- [x] Greedy decision tree construction (ID3-like)
- [x] Exhaustive optimal DT search
- [x] Fast Walsh-Hadamard Transform
- [x] Greedy monochrome rectangle partition
- [x] Fooling set construction (greedy)
- [x] Discrepancy computation (enumeration)
- [x] Decision tree builders (OR, AND, PARITY, MAJORITY, ADDRESS)
- [x] Greedy certificate computation
- [x] Block sensitivity greedy algorithm

## L6: Canonical Problems
- [x] PARITY_n
- [x] MAJORITY_n
- [x] AND_n, OR_n
- [x] ADDRESS (pointer chasing)
- [x] AND-OR trees
- [x] NAND tree evaluation
- [x] INDEX_n gadget
- [x] IP_k (Inner Product) gadget
- [x] NAND, NOR, XOR gadgets
- [x] EQ_k (Equality) gadget
- [x] GT_k (Greater-Than) gadget
- [x] DISJ_k (Disjointness) gadget

## L7: Applications
- [x] Circuit lower bounds via lifting
- [x] Pointer chasing lower bounds
- [x] AND-OR tree evaluation complexity
- [x] Decision list representation
- [x] OBDD size bounds
- [x] Property testing query complexity
- [ ] Streaming space lower bounds
- [ ] VLSI AT² lower bounds
- [ ] Proof complexity lower bounds
- [ ] Data structure lower bounds

## L8: Advanced Topics
- [x] Randomized lifting theorem
- [x] Quantum lifting theorem
- [x] Discrepancy-based lifting
- [x] Partition number vs cover number
- [ ] XOR lifting
- [ ] Multi-party lifting
- [ ] Lifting with product distributions
- [ ] Information complexity lifting

## L9: Research Frontiers
- [ ] Lifting in the NOF (Number-On-Forehead) model
- [ ] Lifting for quantum communication with entanglement
- [ ] Lifting for interactive compression
- [ ] Lifting via sum-of-squares
- [ ] Tight bounds on log chi vs partition number
- [ ] Lifting for composed query complexity