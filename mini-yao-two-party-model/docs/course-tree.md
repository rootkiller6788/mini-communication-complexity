# Course Tree — mini-yao-two-party-model

## Prerequisites
- Basic complexity theory (P, NP, Turing machines) → `0. mini-complexity-foundations`
- Linear algebra (GF(2) operations, rank) → `mini-boolean-circuits-model`
- Basic probability theory → general math background

## Provides Foundation For
- `mini-rectangle-rank-method` — Rank-based lower bounds
- `mini-discrepancy-method` — Distributional lower bounds
- `mini-information-complexity` — Information-theoretic approach
- `mini-direct-sum-theorem` — Composing protocols
- `mini-lifting-theorems` — Query → communication lifting
- `mini-multiparty-nih-model` — k-player Number-In-Hand
- `mini-quantum-communication-comp` — Quantum communication model

## Dependency Graph
```
mini-yao-two-party-model (foundational)
├── mini-rectangle-rank-method
├── mini-discrepancy-method
├── mini-information-complexity
│   └── mini-direct-sum-theorem
├── mini-lifting-theorems
├── mini-multiparty-nih-model
└── mini-quantum-communication-comp
```

This module is the **root** of the communication complexity tree. All other communication complexity submodules depend on the definitions and structures established here.
