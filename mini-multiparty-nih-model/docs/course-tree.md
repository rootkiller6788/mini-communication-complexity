# Course Tree — Prerequisite Dependencies

## Upward Dependencies (This module depends on)

```
mini-multiparty-nih-model
├── mini-complexity-foundations (L1-L4)
│   ├── mini-cook-levin-theorem (NP-completeness → reduction methods)
│   ├── mini-p-np-np-completeness (complexity classes)
│   ├── mini-time-hierarchy-theorem (diagonalization)
│   └── mini-reductions-completeness (reduction types)
├── mini-circuit-complexity (L3-L4)
│   └── mini-boolean-circuits-model (circuit → protocol translation)
├── mini-communication-complexity (2-party)
│   ├── Communication matrix definition
│   ├── Fooling set method
│   ├── Rank lower bound
│   └── Discrepancy method
└── Mathematics prerequisites
    ├── Linear algebra (rank, Gaussian elimination)
    ├── Probability theory (Markov, Chernoff bounds)
    ├── Information theory (entropy, mutual information)
    └── Abstract algebra (GF(p) for GIP_k)
```

## Downward Dependencies (Modules that depend on this)

```
mini-multiparty-nih-model
├── mini-pcp-theorem (multiparty protocol composition)
├── mini-ip-pspace (interactive proofs → multiparty generalization)
├── mini-fine-grained-complexity (SETH-based lower bounds)
└── mini-parameterized-complexity (communication as parameter)
```

## Internal Topic Order (Recommended Learning Path)

1. **L1**: NIH model definition, party, message, transcript (mcc_nih_types.h)
2. **L1**: SM model, coordinator model (mcc_nih_protocol.h)
3. **L2**: Protocol tree, protocol decomposition (mcc_nih_core.c)
4. **L3**: Communication matrix, rank, rectangle partition (mcc_nih_lower_bounds.c)
5. **L4**: Fooling set theorem, discrepancy method, information complexity
6. **L6**: DISJ_k, EQ_k — simple NIH protocols (mcc_nih_functions.c)
7. **L5**: AMS sketch, Count-Min sketch — frequency moments
8. **L5**: HyperLogLog, reservoir sampling, Bloom filter
9. **L6**: IP_k, GIP_k — advanced functions
10. **L7**: Distributed join, traffic monitoring, federated learning
11. **L8**: NIH vs NOF, direct sum, secure protocols
12. **L9**: Research frontiers (reading only)

## Knowledge Dependencies Graph

```
                    L1: Definitions
                         |
                    L2: Core Concepts
                    /              \
           L3: Math Structures    L4: Fundamental Laws
                    \              /
                     L5: Algorithms
                         |
                    L6: Canonical Problems
                         |
                    L7: Applications
                         |
              L8: Advanced Topics
                         |
              L9: Research Frontiers
```

## Cross-Module Integration Points

| Integration | With Module | Shared Concept |
|------------|-------------|----------------|
| Fooling set | mini-communication-complexity (2-party) | Rectangle/cube partition |
| Rank bound | mini-boolean-circuits-model | Matrix representation of functions |
| Information complexity | mini-complexity-foundations | Shannon entropy, mutual information |
| Secure MPC | mini-cryptography | Secret sharing, secure computation |
| Federated learning | mini-approximation-algorithms | Gradient compression, SGD |
