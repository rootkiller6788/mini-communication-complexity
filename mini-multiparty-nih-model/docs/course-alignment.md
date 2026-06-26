# Course Alignment — Multiparty NIH Model

## Nine-School Curriculum Mapping

### MIT — 6.841 Advanced Complexity Theory
- **Topic**: Communication Complexity (Lecture 14-16)
- **Alignment**: Fooling set, rank bound, discrepancy method
- **Mapped**: `mcc_nih_lower_bounds.c` — All three methods implemented

### MIT — 6.845 Quantum Complexity Theory
- **Topic**: Quantum communication complexity
- **Alignment**: L9 research frontier
- **Mapped**: `mcc_nih.lean` → `QuantumMultipartyProtocol` (stub)

### Stanford — CS254 Computational Complexity
- **Topic**: Communication complexity lower bounds (Weeks 6-7)
- **Alignment**: Rectangle/cube partition, fooling set
- **Mapped**: `mcc_rectangle_cover_number`, `mcc_fooling_set_bound`

### Berkeley — CS278 Computational Complexity
- **Topic**: Multiparty communication and PCP (Weeks 10-12)
- **Alignment**: Cylinder intersection, DISJ_k lower bound
- **Mapped**: `MCCCylinderIntersection`, `mcc_disj_k_nih_protocol`

### CMU — 15-855 Graduate Complexity Theory
- **Topic**: Information complexity and direct sum (Weeks 8-9)
- **Alignment**: IC-based lower bounds, direct sum theorems
- **Mapped**: `mcc_information_cost`, `mcc_direct_sum_bound`

### Princeton — COS 522 Computational Complexity
- **Topic**: Communication complexity and cryptography
- **Alignment**: Secure multiparty computation, NIH vs NOF
- **Mapped**: `mcc_secure_sum_protocol`, `mcc_nih_nof_gap_disj`

### Caltech — CS 151 Complexity Theory
- **Topic**: Boolean function complexity and communication
- **Alignment**: Matrix rank methods, spectral bounds
- **Mapped**: `mcc_matrix_rank`, `mcc_rank_bound`

### Cambridge — Part III Advanced Complexity
- **Topic**: Multiparty communication models (Lent Term)
- **Alignment**: NIH, NOF, SM model comparisons
- **Mapped**: `MCCSMProtocol`, `MCCCoordinatorProtocol`, `mcc_nof_disj_complexity`

### Oxford — Advanced Complexity Theory
- **Topic**: Quantum and multiparty communication
- **Alignment**: L9 quantum communication, interactive proofs
- **Mapped**: `mcc_nih.lean` research frontier stubs

### ETH — 263-4650 Advanced Complexity
- **Topic**: Algebraic methods in complexity (Spring)
- **Alignment**: GIP_k completeness, tensor rank
- **Mapped**: `mcc_gip_k`, `mcc_gip_k_protocol`

## Cross-Reference Matrix

| Topic | MIT | Stanford | Berkeley | CMU | Princeton | Caltech | Cambridge | Oxford | ETH |
|-------|-----|----------|----------|-----|-----------|---------|-----------|--------|-----|
| NIH model definition | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ |
| Fooling set | ✓ | ✓ | ✓ | ✓ | | ✓ | ✓ | | ✓ |
| Rank lower bound | ✓ | ✓ | | ✓ | | ✓ | | | ✓ |
| Discrepancy method | ✓ | ✓ | ✓ | | ✓ | | ✓ | | |
| Information complexity | ✓ | | ✓ | ✓ | | | ✓ | | |
| Cylinder intersection | | | ✓ | | | | ✓ | | |
| DISJ_k lower bounds | ✓ | ✓ | ✓ | ✓ | ✓ | | ✓ | ✓ | ✓ |
| Frequency moments | | | ✓ | ✓ | | | | | |
| Direct sum | ✓ | | | ✓ | | | ✓ | | |
| NIH vs NOF | ✓ | | ✓ | | ✓ | | ✓ | ✓ | |
| Secure MPC | | | | | ✓ | | | | |
| Federated learning | | | | ✓ | | | | | |

## Textbooks

| Textbook | Chapters | Coverage |
|----------|----------|----------|
| Kushilevitz & Nisan (1997) | Ch. 1-3, 6 | Full |
| Arora & Barak (2009) | Ch. 12-13 | Core |
| Chattopadhyay & Pitassi (2016) | Full survey | DISJ_k story |
| Braverman et al. (2013) | STOC paper | Information = Communication |
| Alon, Matias, Szegedy (1999) | JCSS paper | Frequency moments |
| Cormode & Muthukrishnan (2005) | J. Algorithms | Count-Min sketch |
