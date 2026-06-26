# mini-yao-two-party-model — Yao's Two-Party Communication Complexity

**Reference**: Yao (1979), Kushilevitz & Nisan (1997)

## Module Status: COMPLETE ✅

- L1-L6: Complete
- L7: Complete (3 applications)
- L8: Partial (3/5 advanced topics: distributional complexity, nondeterministic CC, approximate rank)
- L9: Partial (documented, not implemented)
- **Score: 17/18**

## Core Definitions (L1)

| Definition | Notation | Struct/Function |
|-----------|----------|-----------------|
| Communication matrix | M_f[x][y] = f(x,y) | `cc_matrix_t` |
| Deterministic protocol tree | Π | `cc_protocol_t`, `cc_proto_node_t` |
| Combinatorial rectangle | A × B ⊆ X × Y | `cc_rectangle_t` |
| Communication cost | C(Π) = depth | `cc_protocol_depth()` |
| Deterministic complexity | D(f) | `cc_compute_deterministic_complexity()` |
| One-way complexity | D¹(f) | `cc_compute_oneway_complexity()` |

## Core Theorems (L4)

| Theorem | Statement |
|---------|-----------|
| Fooling Set Lower Bound | D(f) ≥ log₂\|F\| |
| Log-Rank Bound (Mehlhorn-Schmidt 1982) | D(f) ≥ log₂ rank_{GF(2)}(M_f) |
| Newman's Theorem (1991) | R_pri(f) ≤ R_pub(f) + O(log n + log 1/δ) |
| Yao's Minimax Principle (1977) | R_pub(f) = max_μ D_ε^μ(f) |
| Thompson's AT² (1979) | AT² ≥ D(f)²/4 |
| N(f) = log₂ C^D_1(f) (Cover Number) | Nondeterministic CC = log of 1-cover |
| N(f) vs coN(f) Separation | N(DISJ)=O(log n), coN(DISJ)=Ω(n) |

## Core Algorithms (L5)

- GF(2) Gaussian elimination for matrix rank
- Greedy fooling set construction
- Greedy monochromatic rectangle cover
- ε-biased sample space generation (AGHP 1992)
- Monte Carlo error estimation for randomized protocols
- Greedy 1-cover for nondeterministic complexity
- Recursive protocol construction from matrix partition

## Canonical Problems (L6)

| Problem | D(f) | R_pub(f) | Q(f) |
|---------|------|----------|------|
| EQ_n (Equality) | n+1 | O(1) | O(1) |
| DISJ_n (Disjointness) | n+1 | Θ(n) | Θ(√n) |
| IP_n (Inner Product mod 2) | n+1 | Θ(n) | Θ(n) |
| GT_n (Greater-Than) | n+1 | O(log n) | O(log n) |
| INDEX_n | n+1 | Ω(n) one-way, O(log n) two-way | — |
| HAM_n (Hamming) | Θ(n) | O(1/ε²) approx | — |

## Applications (L7)

- Streaming space lower bounds for DISTINCT-ELEMENTS
- VLSI area-time AT² lower bound
- Cell-probe data structure lower bounds

## Nine-School Course Mapping

| School | Course | Topic Mapping |
|--------|--------|--------------|
| MIT | 6.841 | Communication complexity fundamentals |
| Stanford | CS254 | Randomized CC, Newman's theorem |
| Berkeley | CS278 | Lower bounds, fooling sets |
| CMU | 15-855 | Deterministic CC, rank method |
| Princeton | COS 522 | Two-party model, applications |
| Cambridge | Part III | Communication complexity foundations |
| Oxford | Advanced CT | Quantum CC comparison |
| ETH | 263-4650 | Matrix rank, rectangle bounds |

## File Structure

```
mini-yao-two-party-model/
├── include/
│   ├── cc_protocol.h            # Communication matrices, protocol trees
│   ├── cc_functions.h           # Canonical problems (EQ, DISJ, IP, GT...)
│   ├── cc_lower_bounds.h        # Fooling set, log-rank, rectangle methods
│   ├── cc_randomized.h          # Public/private coins, Newman, Yao minimax
│   └── cc_nondeterministic.h    # Nondeterministic CC, N vs coN
├── src/
│   ├── cc_protocol.c            # ~580 lines (protocol search + rectangles)
│   ├── cc_functions.c           # ~520 lines
│   ├── cc_lower_bounds.c        # ~660 lines (improved approx rank)
│   ├── cc_randomized.c          # ~530 lines
│   ├── cc_nondeterministic.c    # ~370 lines (witness, N(f), 1-cover)
│   └── yao_model.lean           # Lean 4 formalization
├── tests/
│   ├── test_protocols.c
│   ├── test_functions.c
│   ├── test_lower_bounds.c
│   └── test_nondeterministic.c
├── examples/
│   ├── example_deterministic.c
│   ├── example_randomized.c
│   └── example_lower_bound.c
├── docs/
│   ├── knowledge-graph.md
│   ├── coverage-report.md
│   ├── gap-report.md
│   ├── course-alignment.md
│   └── course-tree.md
└── Makefile
```
