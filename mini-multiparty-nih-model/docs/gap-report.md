# Gap Report — Multiparty NIH Model

## Current Gaps

### L8: Advanced Topics — 1 gap

| Gap | Priority | Description |
|-----|----------|-------------|
| Protocol verification for large inputs | Medium | `mcc_verify_protocol_bruteforce` only handles n ≤ 6, k ≤ 4. A symbolic verification approach using protocol tree analysis could scale to larger instances. |

### L9: Research Frontiers — documentation gaps

| Gap | Priority | Description |
|-----|----------|-------------|
| Quantum multiparty communication implementation | Low | Lean stub `QuantumMultipartyProtocol` exists; full quantum circuit simulation would require a quantum computing library. |
| Multiparty interactive proof implementation | Low | Lean stub `MultipartyInteractiveProof` exists; full implementation requires PCP-style verification framework. |

### Lean 4 Formalization Gaps

| Gap | Priority | Description |
|-----|----------|-------------|
| Fooling set proof completion | Medium | The `foolingSetLowerBound` theorem uses `sorry` — completing this proof requires full protocol tree induction and "distinct leaves" argument. |
| EQ_k definition | Low | The `eqK` function in Lean uses `sorry` for the Fin bound proof. |
| IP_k definition | Low | The `ipK` function in Lean uses `sorry` for Fin bound proof. |

### Non-Gaps (Design Decisions)

The following are intentional absences, not gaps:
- NOF model implementation: This module focuses on NIH; NOF is briefly compared.
- Quantum protocols: Designated as L9 (documentation-only per SKILL.md).
- Streaming model with deletions: The turnstile model adds complexity; currently support insertion-only.
- Multi-round randomized DISJ lower bound: The O(n/k) tight bound (Braverman 2013) is documented but its full analysis requires information complexity machinery beyond scope.

## Action Plan

1. **Medium Priority**: Complete fooling set proof in Lean (requires induction on protocol tree depth).
2. **Low Priority**: Fill `sorry` in Lean helper functions for Fin bounds.
3. **Deferred**: Quantum multiparty communication (future mini-quantum-complexity module).
