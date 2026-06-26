# Mini Communication Complexity

A collection of **from-scratch, zero-dependency C implementations** of communication complexity theory — from Yao's two-party model and lower bound techniques (rank, discrepancy, fooling set) to information complexity, direct sum theorems, lifting theorems, multiparty NIH model, and quantum communication complexity. Each module maps to MIT/CMU graduate-level courses, translating the seminal textbook results of Kushilevitz & Nisan and Rao & Yehudayoff into runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|-----------|--------|-------------|
| [mini-yao-two-party-model](mini-yao-two-party-model/) | Deterministic/randomized/nondeterministic protocols, canonical problems (DISJ, EQ, IP), lower bound methods, protocol trees | MIT 6.895, CMU 15-859, Kushilevitz & Nisan Ch.1-3 |
| [mini-rectangle-rank-method](mini-rectangle-rank-method/) | Combinatorial rectangles, rank lower bounds, fooling set method, log-rank conjecture, sign-rank, matrix factorization norms | MIT 6.895, CMU 15-859, Rao & Yehudayoff Ch.1-2 |
| [mini-discrepancy-method](mini-discrepancy-method/) | Discrepancy method, sign matrices, spectral bounds, Yao minimax principle, multiplicative weights update, distributional complexity | MIT 6.895, IAS/Princeton CS 522, K&N Ch.3-4 |
| [mini-information-complexity](mini-information-complexity/) | Information cost, protocol compression, information-theoretic direct sum, joint distributions, interactive information measures | MIT 6.895, Barak-Braverman-Chen-Rao, Braverman 2014 |
| [mini-direct-sum-theorem](mini-direct-sum-theorem/) | Direct product theorems, direct sum savings, amortized communication, streaming space lower bounds, information complexity reduction | MIT 6.895, Jain-Radhakrishnan-Sen, Braverman-Rao |
| [mini-lifting-theorems](mini-lifting-theorems/) | Decision tree lifting, composed functions, gadget functions (Index, IP), query-to-communication simulation, query complexity measures | MIT 6.895, Göös-Pitassi-Watson, Raz-McKenzie |
| [mini-multiparty-nih-model](mini-multiparty-nih-model/) | k-party Number-In-Hand model, SM/coordinator protocols, cylinder intersections, frequency moments, GIP, distributed database joins | MIT 6.895, CMU 15-859, Chakrabarti et al. |
| [mini-quantum-communication-comp](mini-quantum-communication-comp/) | Quantum protocols, exponential fingerprinting savings, quantum lower bound methods, qubit communication vs. classical bits | MIT 6.845, Nielsen & Chuang, de Wolf |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `tests/`
- **Theory-to-code mapping** — every module directly implements textbook theorems, lower bounds, and protocol constructions as callable C functions
- **Pedagogical clarity** — code mirrors lecture-numbered concepts (L1-L8), with thorough comments referencing original papers

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-yao-two-party-model
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-communication-complexity/
├── mini-yao-two-party-model/          # Yao's two-party model, canonical problems, lower bounds
├── mini-rectangle-rank-method/        # Rectangle rank bounds, fooling set, log-rank conjecture
├── mini-discrepancy-method/           # Discrepancy method, Yao minimax, MWU algorithm
├── mini-information-complexity/       # Information-theoretic communication complexity
├── mini-direct-sum-theorem/           # Direct sum/product theorems, amortized communication
├── mini-lifting-theorems/             # Lifting from decision trees to communication protocols
├── mini-multiparty-nih-model/         # k-party Number-In-Hand model, SM/coordinator protocols
└── mini-quantum-communication-comp/   # Quantum communication complexity, fingerprinting
```

## License

MIT
