# Course Tree — mini-lifting-theorems

## Prerequisites
```
mini-yao-two-party-model       (communication protocol definitions)
  └── mini-rectangle-rank-method  (matrix rank, fooling sets)
       └── mini-discrepancy-method  (discrepancy lower bounds)
            └── **mini-lifting-theorems**  (this module)
```

## Internal Dependency Tree
```
decision_tree.h/c      ← L1-L3 core definitions
    ↓
gadgets.h/c            ← L1 gadget functions
    ↓
lifting_core.h/c       ← L2-L4 lifting theorems
    ↓
communication_matrix.h/c ← L3-L4 matrix analysis
    ↓
query_complexity.h/c   ← L1-L5 query complexity measures
```

## External Dependencies
- **mini-complexity-foundations**: Boolean functions, basic complexity classes
- **mini-circuit-complexity**: Boolean circuits as background
- **mini-yao-two-party-model**: Communication protocol definitions
- **mini-rectangle-rank-method**: Matrix rank, fooling sets
- **mini-discrepancy-method**: Discrepancy lower bounds

## What This Module Depends On
1. Boolean function representation (from complexity foundations)
2. Decision tree model (self-contained in this module)
3. Communication matrix operations (from rectangle-rank method)
4. Gadget functions (self-contained definitions)

## What Depends On This Module
- **mini-information-complexity**: Lifting with information cost
- **mini-multiparty-nih-model**: Multi-party lifting
- **mini-quantum-communication-comp**: Quantum lifting applications