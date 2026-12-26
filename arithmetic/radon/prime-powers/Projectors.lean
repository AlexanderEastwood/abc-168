import Mathlib

/-!
Rank of a positive combination of two nested families of averaging operators.
All arguments use matrix products and kernel equality. Symmetry is unnecessary.
-/

namespace PPR
open Finset Matrix
variable {X : Type*} [Fintype X] [DecidableEq X]

private theorem projector_trace (P : Matrix X X ℝ) (hp : P * P = P) :
    (P.rank : ℝ) = P.trace := by
  have idp : IsIdempotentElem P.mulVecLin := by
    change P.mulVecLin.comp P.mulVecLin = P.mulVecLin
    rw [← Matrix.mulVecLin_mul, hp]
  have ht := (LinearMap.isProj_range_iff_isIdempotentElem P.mulVecLin).mpr idp
  have eqt := ht.trace
  rw [← P.trace_toLin'_eq]
  exact eqt.symm

omit [DecidableEq X] in
private theorem same_rank_of_kernels (G P : Matrix X X ℝ)
    (hker : ∀ x : X → ℝ, G *ᵥ x = 0 ↔ P *ᵥ x = 0) : G.rank = P.rank := by
  have hk : LinearMap.ker G.mulVecLin = LinearMap.ker P.mulVecLin := by
    ext x
    exact hker x
  have hg := G.mulVecLin.finrank_range_add_finrank_ker
  have hp := P.mulVecLin.finrank_range_add_finrank_ker
  rw [hk] at hg
  exact Nat.add_right_cancel (hg.trans hp.symm)

omit [DecidableEq X] in
/-- A kernel vector is killed by each member of a nested family with positive weights. -/
private theorem nested_kernel (s : ℕ) (A : ℕ → Matrix X X ℝ) (α : ℕ → ℝ)
    (x : X → ℝ) (hα : ∀ k ∈ Icc 1 s, 0 < α k)
    (hx : ∀ j ∈ Icc 1 s, (∑ i ∈ Icc 1 s, α i • (A (min j i) *ᵥ x)) = 0) :
    ∀ j ∈ Icc 1 s, A j *ᵥ x = 0 := by
  intro j
  induction j using Nat.strong_induction_on with
  | h j ih =>
    intro hj
    let w : ℕ → ℝ := fun i => if j ≤ i then α i else 0
    have hw : 0 < ∑ i ∈ Icc 1 s, w i := by
      refine Finset.sum_pos' (fun i hi => ?_) ⟨j, hj, ?_⟩
      · dsimp [w]
        split
        · exact (hα i hi).le
        · exact le_rfl
      · simpa [w] using hα j hj
    have hz : (∑ i ∈ Icc 1 s, w i) • (A j *ᵥ x) = 0 := by
      rw [Finset.sum_smul, ← hx j hj]
      apply Finset.sum_congr rfl
      intro i hi
      by_cases h : j ≤ i
      · simp [w, h]
      · have hij := Nat.lt_of_not_le h
        simp [w, h, min_eq_right hij.le, ih i hij hi]
    exact (smul_eq_zero.mp hz).resolve_left hw.ne'

/-- Algebraic support with the same null space as the original matrix. -/
structure ProjectionLaws (G P : Matrix X X ℝ) : Prop where
  idem : P * P = P
  fixed : G * P = G
  kernel : ∀ x : X → ℝ, G *ᵥ x = 0 ↔ P *ᵥ x = 0

set_option maxHeartbeats 800000 in
omit [DecidableEq X] in
private theorem supported_matrix (s : ℕ) (A B : ℕ → Matrix X X ℝ) (α β : ℕ → ℝ)
    (G : Matrix X X ℝ) (hs : 1 ≤ s)
    (hA : ∀ i ∈ Icc 1 s, ∀ j ∈ Icc 1 s, A i * A j = A (min i j))
    (hAB : ∀ i ∈ Icc 1 s, ∀ j ∈ Icc 1 s, A i * B j = 0)
    (hBA : ∀ i ∈ Icc 1 s, ∀ j ∈ Icc 1 s, B i * A j = 0)
    (hB : ∀ i ∈ Icc 1 s, ∀ j ∈ Icc 1 s, B i * B j = if i = j then B i else 0)
    (hα : ∀ k ∈ Icc 1 s, 0 < α k) (hβ : ∀ k ∈ Icc 1 s, 0 < β k)
    (hG : G = ∑ k ∈ Icc 1 s, (α k • A k + β k • B k)) :
    ProjectionLaws G (A s + ∑ k ∈ Icc 1 s, B k) := by
  let P := A s + ∑ i ∈ Icc 1 s, B i
  have htop : s ∈ Icc 1 s := Finset.mem_Icc.mpr ⟨hs, le_rfl⟩
  have ha : ∀ i ∈ Icc 1 s, A i * P = A i := by
    intro i hi
    dsimp [P]
    rw [mul_add, Matrix.mul_sum, hA i hi s htop, min_eq_left (mem_Icc.mp hi).2,
      Finset.sum_eq_zero (fun j hj => hAB i hi j hj), add_zero]
  have hb : ∀ i ∈ Icc 1 s, B i * P = B i := by
    intro i hi
    dsimp [P]
    rw [mul_add, Matrix.mul_sum, hBA i hi s htop, zero_add,
      Finset.sum_eq_single_of_mem i hi, hB i hi i hi, ite_eq_left rfl]
    intro j hj hji
    rw [hB i hi j hj, ite_eq_right (Ne.symm hji)]
  have hpid : P * P = P := by
    calc
      P * P = A s * P + ∑ i ∈ Icc 1 s, B i * P := by rw [← Matrix.sum_mul, ← add_mul]
      _ = P := by rw [ha s htop, Finset.sum_congr rfl hb]
  have hgp : G * P = G := by
    rw [hG, Matrix.sum_mul]
    apply Finset.sum_congr rfl
    intro i hi
    rw [add_mul, Matrix.smul_mul, Matrix.smul_mul, ha i hi, hb i hi]
  have hbg : ∀ i ∈ Icc 1 s, B i * G = β i • B i := by
    intro i hi
    rw [hG, Matrix.mul_sum, Finset.sum_eq_single_of_mem i hi]
    · rw [mul_add, Matrix.mul_smul, Matrix.mul_smul, hBA i hi i hi, hB i hi i hi,
        ite_eq_left rfl, smul_zero, zero_add]
    · intro j hj hji
      rw [mul_add, Matrix.mul_smul, Matrix.mul_smul, hBA i hi j hj, hB i hi j hj,
        ite_eq_right (Ne.symm hji), smul_zero, smul_zero, zero_add]
  have hk : ∀ x : X → ℝ, G *ᵥ x = 0 ↔ P *ᵥ x = 0 := by
    intro x
    constructor
    · intro hx
      have hax : ∀ j ∈ Icc 1 s, A j *ᵥ x = 0 := by
        apply nested_kernel s A α x hα
        intro j hj
        have hjx : (A j * G) *ᵥ x = 0 := by rw [← Matrix.mulVec_mulVec, hx, Matrix.mulVec_zero]
        rw [hG, Matrix.mul_sum, Matrix.sum_mulVec] at hjx
        apply Eq.trans _ hjx
        apply Finset.sum_congr rfl
        intro i hi
        rw [mul_add, Matrix.mul_smul, Matrix.mul_smul, hAB j hj i hi, hA j hj i hi,
          smul_zero, add_zero, Matrix.smul_mulVec]
      have hbx : ∀ j ∈ Icc 1 s, B j *ᵥ x = 0 := by
        intro j hj
        have hz : β j • (B j *ᵥ x) = 0 := by
          rw [← Matrix.smul_mulVec, ← hbg j hj, ← Matrix.mulVec_mulVec, hx, Matrix.mulVec_zero]
        exact (smul_eq_zero.mp hz).resolve_left (hβ j hj).ne'
      dsimp [P]
      rw [Matrix.add_mulVec, Matrix.sum_mulVec, hax s htop, Finset.sum_eq_zero hbx, add_zero]
    · intro hx
      rw [← hgp, ← Matrix.mulVec_mulVec, hx, Matrix.mulVec_zero]
  exact ⟨hpid, hgp, hk⟩


omit [DecidableEq X] in
private theorem cross_product {a b c d : Matrix X X ℝ} (hc : c * b = b * c) :
    (a * b) * (c * d) = a * c * (b * d) := by
  rw [mul_assoc, ← mul_assoc b, ← hc, mul_assoc c, mul_assoc a c]

set_option maxHeartbeats 800000 in
/-- A nested direction family and a commuting nested lag family. The support
of the weighted operator is the sum of the constant-lag projection and one
direction-restricted lag contrast at each level. -/
theorem projectors_support
    (s : ℕ) (D L : ℕ → Matrix X X ℝ) (α β : ℕ → ℝ) (G : Matrix X X ℝ)
    (hs : 1 ≤ s)
    (hD : ∀ i ∈ Finset.Icc 1 s, ∀ j ∈ Finset.Icc 1 s, D i * D j = D (min i j))
    (hL : ∀ i ≤ s, ∀ j ≤ s, L i * L j = L (min i j))
    (hC : ∀ i ∈ Finset.Icc 1 s, ∀ j ≤ s, D i * L j = L j * D i)
    (htop : D s = 1)
    (hα : ∀ k ∈ Finset.Icc 1 s, 0 < α k) (hβ : ∀ k ∈ Finset.Icc 1 s, 0 < β k)
    (hG : G = ∑ k ∈ Finset.Icc 1 s, D k * (α k • L 0 + β k • (L k - L (k-1)))) :
    ProjectionLaws G (L 0 + ∑ k ∈ Finset.Icc 1 s, D k * (L k - L (k-1))) := by
  let Δ := fun i => L i - L (i-1)
  let A := fun i => D i * L 0
  let B := fun i => D i * Δ i
  have hz := Nat.zero_le s
  have hdelta : ∀ i ≤ s, ∀ j ∈ Icc 1 s,
      L i * Δ j = if i < j then 0 else Δ j := by
    intro i hi j hj
    obtain ⟨_,hjs⟩ := mem_Icc.mp hj
    dsimp [Δ]
    rw [mul_sub, hL i hi j hjs, hL i hi (j-1) (by omega)]
    by_cases hij : i < j
    · rw [ite_eq_left hij, min_eq_left hij.le, min_eq_left (show i ≤ j-1 by omega), sub_self]
    · rw [ite_eq_right hij, min_eq_right (by omega : j ≤ i), min_eq_right (by omega : j-1 ≤ i)]
  have hcross : ∀ i ∈ Icc 1 s, ∀ j ∈ Icc 1 s, D i * Δ j = Δ j * D i := by
    intro i hi j hj
    have hjs := (mem_Icc.mp hj).2
    dsimp [Δ]
    rw [mul_sub, sub_mul, hC i hi j hjs, hC i hi (j-1) (by omega)]
  have hA : ∀ i ∈ Icc 1 s, ∀ j ∈ Icc 1 s, A i * A j = A (min i j) := by
    intro i hi j hj
    dsimp [A]
    rw [cross_product (hC j hj 0 hz), hD i hi j hj, hL 0 hz 0 hz, min_self]
  have hAB : ∀ i ∈ Icc 1 s, ∀ j ∈ Icc 1 s, A i * B j = 0 := by
    intro i hi j hj
    change (D i * L 0) * (D j * Δ j) = 0
    rw [cross_product (hC j hj 0 hz), hdelta 0 hz j hj,
        ite_eq_left (show 0 < j from (mem_Icc.mp hj).1), mul_zero]
  have hBA : ∀ i ∈ Icc 1 s, ∀ j ∈ Icc 1 s, B i * A j = 0 := by
    intro i hi j hj
    have his := (mem_Icc.mp hi).2
    change (D i * Δ i) * (D j * L 0) = 0
    rw [cross_product (hcross j hj i hi)]
    dsimp [Δ]
    rw [sub_mul, hL i his 0 hz, hL (i-1) (by omega) 0 hz,
      Nat.min_zero, Nat.min_zero, sub_self, mul_zero]
  have hB : ∀ i ∈ Icc 1 s, ∀ j ∈ Icc 1 s,
      B i * B j = if i = j then B i else 0 := by
    intro i hi j hj
    obtain ⟨hip,his⟩ := mem_Icc.mp hi
    change (D i * Δ i) * (D j * Δ j) = if i = j then D i * Δ i else 0
    rw [cross_product (hcross j hj i hi), hD i hi j hj]
    have hpair : Δ i * Δ j = if i = j then Δ i else 0 := by
      change (L i - L (i-1)) * Δ j = _
      rw [sub_mul, hdelta i his j hj, hdelta (i-1) (by omega) j hj]
      rcases lt_trichotomy i j with h | h | h
      · rw [ite_eq_left h, ite_eq_left (by omega : i-1 < j), ite_eq_right h.ne, sub_self]
      · subst j
        simp [show i-1 < i by omega]
      · rw [ite_eq_right h.not_gt, ite_eq_right (by omega : ¬ i-1 < j),
          ite_eq_right (Ne.symm h.ne), sub_self]
    rw [hpair]
    by_cases e : i = j
    · subst j
      simp
    · simp [e]
  have hg : G = ∑ k ∈ Icc 1 s, (α k • A k + β k • B k) := by
    rw [hG]
    apply Finset.sum_congr rfl
    intro k _
    rw [mul_add, Matrix.mul_smul, Matrix.mul_smul]
  have final := supported_matrix s A B α β G hs hA hAB hBA hB hα hβ hg
  dsimp [A,B,Δ] at final
  rw [htop, one_mul] at final
  exact final

/-- Trace count on the support of the nested positive combination. -/
theorem rank_projectors
    (s : ℕ) (D L : ℕ → Matrix X X ℝ) (α β : ℕ → ℝ) (G : Matrix X X ℝ)
    (hs : 1 ≤ s)
    (hD : ∀ i ∈ Finset.Icc 1 s, ∀ j ∈ Finset.Icc 1 s, D i * D j = D (min i j))
    (hL : ∀ i ≤ s, ∀ j ≤ s, L i * L j = L (min i j))
    (hC : ∀ i ∈ Finset.Icc 1 s, ∀ j ≤ s, D i * L j = L j * D i)
    (htop : D s = 1)
    (hα : ∀ k ∈ Finset.Icc 1 s, 0 < α k) (hβ : ∀ k ∈ Finset.Icc 1 s, 0 < β k)
    (hG : G = ∑ k ∈ Finset.Icc 1 s, D k * (α k • L 0 + β k • (L k - L (k-1)))) :
    (G.rank : ℝ) = (L 0).trace + ∑ k ∈ Finset.Icc 1 s, (D k * (L k - L (k-1))).trace := by
  have spec := projectors_support s D L α β G hs hD hL hC htop hα hβ hG
  rw [same_rank_of_kernels G _ spec.kernel, projector_trace _ spec.idem,
      Matrix.trace_add, Matrix.trace_sum]

end PPR
