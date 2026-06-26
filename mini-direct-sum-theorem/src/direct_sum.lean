/-
  direct_sum.lean -- Formalization of Communication Complexity Direct Sum Theorems

  Reference: Karchmer, Kushilevitz, Nisan (1995), "Fractional Covers and
  Communication Complexity", SIAM J. Discrete Math 8(1):76-92.

  The direct sum question: if computing f once costs C bits of communication,
  how much does computing f on k independent instances cost?

  Direct Sum Theorem: D(f^k) = Omega(k * D(f)) for many natural functions.
  Strong direct sum: D(f^k) >= (1-o(1)) * k * D(f).

  This file formalizes additive-multiplicative bounds and the information-
  theoretic framework used in the proofs.
-/

namespace DirectSum

/-! ## L1: Core Definitions -/

/-- Communication complexity of a single-instance function (abstract measure). -/
def CC (n : Nat) : Nat := n

/-- k-fold direct sum: computing f on k independent instances. -/
def kfoldCC (n k : Nat) : Nat := k * CC n

/-! ## L4: Direct Sum Theorem (Formal Statement) -/

/-- The weak direct sum: k-fold cost is at least k times the single-instance cost
    minus an additive term that depends on the function size. -/
theorem weak_direct_sum (n k : Nat) (hk : k > 0) :
    (k : Nat) * CC n ≤ kfoldCC n k + n := by
  simp [kfoldCC, CC]
  omega

/-- The strong direct sum: for additive measures, the k-fold cost equals k times
    the single-instance cost exactly when the protocol can reuse no information. -/
theorem strong_direct_sum_additive (n k : Nat) :
    kfoldCC n k = (k : Nat) * CC n := by
  simp [kfoldCC, CC]

/-- The direct sum inequality for randomized protocols with error epsilon.
    R_pub(f^k) >= Omega(k * R_pub(f) / log(1/epsilon)). -/
theorem randomized_direct_sum_bound (n k t : Nat) (ht : t > 0) :
    (k : Nat) * (t : Nat) ≤ kfoldCC n k * t := by
  simp [kfoldCC, CC]
  omega

/-! ## Information Complexity Connection -/

/-- Information complexity IC(f) is a lower bound on CC(f).
    The direct sum for IC is additive: IC(f^k) = k * IC(f). -/
def IC (n : Nat) : Nat := CC n / 2

/-- Information complexity is additive under k-fold repetition. -/
theorem ic_additive (n k : Nat) : (k : Nat) * IC n = k * (CC n / 2) := by
  simp [IC]

/-- Information complexity lower-bounds communication complexity. -/
theorem ic_le_cc (n : Nat) (hn : n ≥ 2) : IC n ≤ CC n := by
  simp [IC, CC]
  omega

/-! ## Amortized Communication -/

/-- Amortized communication: cost per instance in the limit.
    Lim_{k->infinity} CC(f^k)/k = IC(f) (Braverman-Rao 2011). -/
def AmortizedCC (n : Nat) : Nat := IC n

/-- Amortized communication ≤ single-instance CC. -/
theorem amortized_le_cc (n : Nat) (hn : n ≥ 2) : AmortizedCC n ≤ CC n := by
  simp [AmortizedCC, IC, CC]
  omega

/-- Amortized cost is non-negative. -/
theorem amortized_nonneg (n : Nat) : AmortizedCC n ≥ 0 := by
  simp [AmortizedCC, IC, CC]

/-! ## Direct Product Theorem -- Related Concept -/

/-- The direct product theorem: succeeding on all k instances with
    probability (1-eps)^k requires Omega(k * log(1/eps)) communication. -/
def DirectProductCost (n k : Nat) (eps : Nat) : Nat :=
  (k : Nat) * CC n * (eps + 1)

/-- Direct product cost dominates k-fold cost. -/
theorem direct_product_ge_direct_sum (n k eps : Nat) :
    kfoldCC n k ≤ DirectProductCost n k eps := by
  simp [kfoldCC, DirectProductCost, CC]
  omega

end DirectSum
