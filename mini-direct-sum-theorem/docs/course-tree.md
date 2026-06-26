# Course Tree — mini-direct-sum-theorem

## Prerequisites

```
Yao Two-Party Communication Model (mini-yao-two-party-model)
  |
  +--> D(f), R(f), communication matrix, protocol trees
  |
  v
Direct Sum Theorem (mini-direct-sum-theorem)
  |
  +--> Information Complexity (mini-information-complexity)
  |      |
  |      +--> IC additivity, compression theorem
  |
  +--> Lifting Theorems (mini-lifting-theorems)
  |      |
  |      +--> Query-to-communication lifting
  |
  +--> Rectangle/Rank Method (mini-rectangle-rank-method)
  |      |
  |      +--> Log-rank conjecture, matrix factorization
  |
  +--> Discrepancy Method (mini-discrepancy-method)
         |
         +--> Lower bounds via discrepancy
```

## Dependency Graph

- **Direct Prerequisites**: Yao's two-party model (communication matrix, protocol trees)
- **Parallel Modules**: Information complexity, lifting theorems, rectangle/rank method
- **Feeds Into**: Circuit lower bounds, streaming algorithms, proof complexity

## Knowledge Flow

1. Start with single-copy communication complexity (Yao model)
2. Extend to n copies: direct sum question
3. Learn FKN bound (deterministic lower bound)
4. Study information complexity and its additivity
5. Understand IC=CC paradigm and compression
6. Apply to specific functions (EQ, DISJ, IP, GT)
7. Study direct product theorems (stronger than direct sum)
8. Explore applications (streaming, data structures, privacy, circuits)
