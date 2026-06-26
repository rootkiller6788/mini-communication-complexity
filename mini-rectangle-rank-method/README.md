# mini-rectangle-rank-method — Rectangle/Rank Method for CC Lower Bounds

**Ref**: Mehlhorn & Schmidt (1982), Lovász & Saks (1988), Lovett (2014),
        Kushilevitz & Nisan (1997)

## Module Status: COMPLETE ✅

- **L1-L6**: Complete
- **L7**: Partial (4 applications: streaming, DS, circuit, LP)
- **L8**: Complete (Log-rank conjecture, Lovett bound, Grothendieck, sign-rank)
- **L9**: Partial (documented: log-rank conjecture, quantum, lifting)
- **Score**: 16/18
- **include/ + src/ lines**: > 3000 ✅

## Core Definitions (L1)
- Communication matrix rank (GF(2), ℝ, GF(p))
- Approximate rank rank_ε(M)
- Sign-rank (dimension complexity)
- Nonnegative rank rank_+(M)
- γ₂ factorization norm
- Protocol trees and rectangle partitions
- Fooling sets (1-fooling, k-fooling)
- Discrepancy, margin complexity
- Cut norm, trace norm, operator norms

## Core Theorems (L4)
- Log-rank bound: D(f) ≥ log₂ rank(M_f) (Mehlhorn-Schmidt 1982)
- Protocol-Rectangle Equivalence: D(f) = ⌈log₂ C^P(f)⌉
- Fooling Set Lower Bound: D(f) ≥ log₂(|S|)
- Approximate rank → R_pub: R_pub ≥ log rank_{1/3} (Krause 1996)
- Sign-rank → R_pub: R_pub ≥ log(sign-rank) - 3 (Forster 2002)
- γ₂ → R_pub: R_pub ≥ log(γ₂) (Linial-Shraibman 2009)
- Lovett bound: D(f) ≤ O(√rank · log rank) (Lovett 2014)
- Grothendieck inequality: γ₂(M) ≤ K_G · ||M||_{∞→1}
- Discrepancy Lower Bound: D_μ(f) ≥ log(1/(2·disc_μ(M)))
- Johnson-Lindenstrauss: rank_ε(M) ≤ O(log(nm)/ε²)

## Core Algorithms (L5)
- GF(2) Gaussian elimination with 64-bit word parallelism
- Real rank via Modified Gram-Schmidt (QR decomposition)
- GF(p) Gaussian elimination with modular arithmetic
- Singular value decomposition via power iteration + deflation
- Approximate rank via ε-net discretization
- Sign-rank via voted perceptron and margin maximization
- γ₂ norm via dual gradient ascent and Burer-Monteiro SDP
- Cut norm via greedy sign rounding
- Fooling set detection via greedy compatibility search
- Protocol ↔ rectangle partition conversion

## Canonical Problems (L6)
| Function | GF(2) Rank | Real Rank | Fooling Set | D(f) Known |
|----------|-----------|-----------|-------------|------------|
| EQ_n | 2^n | 2^n | 2^n | n+1 |
| IP_n | 2^n - 1 | 2^n | n | n+1 |
| DISJ_n | 2^n | 2^n | 2^n | n+1 |
| GT_n | n+1 | n+1 | n+1 | n+1 |
| Pattern Matrix | r^n | r^n | — | n·log r |

## Log-Rank Conjecture (L8)
Open since 1988: Is D(f) ≤ poly(log rank(M_f))?
- Best known upper bound: D(f) ≤ O(√rank · log rank) (Lovett 2014)
- Known to hold for: XOR functions, low-degree GF(2) polynomials, read-once formulas
- Our tools: lrc_check(), lrc_effective_degree(), lovett_analyze()

## File Structure
```
include/
  rank_bounds.h, sign_rank.h, matrix_factorization.h,
  log_rank_conjecture.h, protocol_partition.h, fooling_set.h
src/
  rank_bounds.c, matrix_factorization.c, approx_rank.c,
  log_rank_conjecture.c, protocol_partition.c, fooling_set.c,
  discrepancy_bound.c, rectangle_rank.lean
tests/
  test_rank_bounds.c, test_protocol_partition.c, test_fooling_set.c
examples/
  example_rank_method.c, example_fooling_set.c
docs/
  knowledge-graph.md, coverage-report.md, gap-report.md,
  course-alignment.md, course-tree.md
demos/
  demo_rank_lb.c
benches/
  bench_rank.c
```

## Build & Test
```
make          # Build and run all tests + examples
make test     # Run tests only
make examples # Run examples only
make clean    # Remove built artifacts
```
