# Gap Report — mini-lifting-theorems

## Missing Items by Priority

### High Priority (Implementation Missing)
- None — all core knowledge levels (L1-L6) fully implemented

### Medium Priority (Partial Implementation)
1. **L7: Streaming space lower bounds** — The relationship between
   communication complexity and streaming algorithms is documented
   but no concrete streaming algorithm examples are implemented.
2. **L7: Proof complexity lower bounds** — Tree-resolution size
   lower bounds via lifting are mentioned but not explicitly computed.
3. **L8: XOR lifting** — The specific XOR gadget lifting (Hatami-Hatami-Lovett 2018)
   is not implemented; only the general framework is present.
4. **L8: Multi-party lifting** — Lifting in the number-in-hand (NIH)
   model is not covered.

### Low Priority (Documentation Only)
1. **L9: NOF model lifting** — Number-On-Forehead lifting (Chattopadhyay et al.)
   is a research frontier topic, only documented.
2. **L9: Quantum entanglement lifting** — The interplay between shared
   entanglement and lifting is not explored in code.
3. **L9: Sum-of-squares lifting** — Recent work on lifting via convex
   relaxations (LRS 2015) not implemented.

## Proposed Enhancements
1. Add streaming algorithm examples using communication lower bounds
2. Implement concrete resolution size lower bounds
3. Add XOR gadget specialization
4. Explore multi-party NIH model extensions