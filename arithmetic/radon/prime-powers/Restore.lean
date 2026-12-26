import Fixed

/-!
A division-free recovery rule. At level k, changing between directions
with the same first k digits adds the same offset to every lag block sum.
-/
noncomputable section
namespace PPR
open Matrix Finset
open scoped Kronecker

variable {p r s k : ℕ}

/-- On projected vectors every lag contrast resolvable at level k is
constant across each level-k family of directions. -/
theorem project_contrast (hp : 0 < p) (hk : k ≤ s) (r : ℕ) :
    D p r s k * ((L p r s k - L p r s 0) * projection p r s) =
      (L p r s k - L p r s 0) * projection p r s := by
  have commute (i : ℕ) : (L p r s k - L p r s 0) * D p r s i =
      D p r s i * (L p r s k - L p r s 0) := by
    rw [sub_mul, mul_sub, commute_DL, commute_DL]
  have z : (L p r s k - L p r s 0) * L p r s 0 = 0 := by
    rw [sub_mul, L_mul hp hk (Nat.zero_le s), L_mul hp (Nat.zero_le s) (Nat.zero_le s)]
    simp
  unfold projection
  rw [mul_add, z, zero_add, Finset.mul_sum, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i hi
  have his := (mem_Icc.mp hi).2
  rw [← mul_assoc (L p r s k - L p r s 0) (D p r s i), commute i,
    mul_assoc (D p r s i) (L p r s k - L p r s 0)]
  by_cases hik : i ≤ k
  · rw [← mul_assoc, D_mul hp hk his, min_eq_right hik]
  · have q : (L p r s k - L p r s 0) * (L p r s i - L p r s (i-1)) = 0 := by
      have hi' : i-1 ≤ s := by omega
      rw [sub_mul, mul_sub, mul_sub, L_mul hp hk his, L_mul hp hk hi',
        L_mul hp (Nat.zero_le _) his, L_mul hp (Nat.zero_le _) hi']
      simp [min_eq_left (show k ≤ i by omega), min_eq_left (show k ≤ i-1 by omega)]
    simp [q]

private theorem D_equal {d t : Dir p r s} (hdt : agree k d t)
    (v : Key p r s → ℝ) (a : Lag p s) :
    (D p r s k *ᵥ v) (d,a) = (D p r s k *ᵥ v) (t,a) := by
  unfold mulVec dotProduct
  apply Finset.sum_congr rfl
  intro i _
  have h : agree k d i.1 ↔ agree k t i.1 :=
    ⟨fun h => agree_trans (agree_sym hdt) h, fun h => agree_trans hdt h⟩
  simp only [D, kroneckerMap_apply, avg, Matrix.of_apply, h]

private theorem L_zero_equal (d : Dir p r s) (v : Key p r s → ℝ) (a b : Lag p s) :
    (L p r s 0 *ᵥ v) (d,a) = (L p r s 0 *ᵥ v) (d,b) := by
  simp only [mulVec, dotProduct, L, kroneckerMap_apply, lag_mean]

def lagSum (k : ℕ) (d : Dir p r s) (a : Lag p s) (v : Key p r s → ℝ) : ℝ :=
  ∑ c ∈ univ.filter (agree k a), v (d,c)

private theorem L_sum (k : ℕ) (d : Dir p r s) (a : Lag p s) (v : Key p r s → ℝ) :
    (L p r s k *ᵥ v) (d,a) = (width (Dig p) p s k)⁻¹ * lagSum k d a v := by
  unfold mulVec dotProduct
  rw [Fintype.sum_prod_type, Fintype.sum_eq_single d]
  · simp [L, kroneckerMap_apply, avg, lagSum, Finset.sum_filter,
      Finset.mul_sum, ite_mul, mul_ite]
  · intro u hu
    simp [L, Ne.symm hu]

/-- For any score vector fixed by the projection, all differences of
level-k lag-block sums can be transferred across a level-k direction family. -/
theorem restore_fixed (hp : 0 < p) (hk : k ∈ Icc 1 s)
    {d t : Dir p r s} (hdt : agree k d t) (a b : Lag p s)
    (v : Key p r s → ℝ) (fix : projection p r s *ᵥ v = v) :
    lagSum k d a v - lagSum k d b v = lagSum k t a v - lagSum k t b v := by
  obtain ⟨hk1, hks⟩ := mem_Icc.mp hk
  have h := congrArg (fun M : Square p r s => M *ᵥ v) (project_contrast hp hks r)
  simp only [← Matrix.mulVec_mulVec, fix] at h
  have f (c : Lag p s) :
      (L p r s k *ᵥ v) (d,c) - (L p r s 0 *ᵥ v) (d,c) =
        (L p r s k *ᵥ v) (t,c) - (L p r s 0 *ᵥ v) (t,c) := by
    have e := D_equal hdt ((L p r s k - L p r s 0) *ᵥ v) c
    rw [h] at e; simpa only [Matrix.sub_mulVec, Pi.sub_apply] using e
  have z : (width (Dig p) p s k)⁻¹ ≠ 0 := by
    rw [width, ite_eq_right (show k ≠ 0 by omega)]
    positivity
  apply mul_left_cancel₀ z
  rw [mul_sub, mul_sub, ← L_sum, ← L_sum, ← L_sum, ← L_sum]
  linarith only [f a, f b, L_zero_equal d v a b, L_zero_equal t v a b]

variable [NeZero p]

def lagBlock (k : ℕ) (d : Dir p r s) (a : Lag p s) (x : Image p r s) : ℝ :=
  ∑ c ∈ univ.filter (agree k a), energy (d,c) x

/-- Exact transfer of lag-block differences for every image. -/
theorem restore (hp : Nat.Prime p) (ho : 2 < p) (hs : 1 ≤ s)
    (hk : k ∈ Icc 1 s) {d t : Dir p r s} (hdt : agree k d t)
    (a b : Lag p s) (x : Image p r s) :
    lagBlock k d a x - lagBlock k d b x = lagBlock k t a x - lagBlock k t b x :=
  restore_fixed hp.pos hk hdt a b _ (fixes_scores hp ho hs x)

/-- If exactly one measurement is missing from a lag block, use a known
block at that direction and both block sums at a reference direction.
No division appears in the decoding formula. -/
theorem restore_one (hp : Nat.Prime p) (ho : 2 < p) (hs : 1 ≤ s)
    (hk : k ∈ Icc 1 s) {d t : Dir p r s} (hdt : agree k d t)
    (a b : Lag p s) (x : Image p r s) :
    energy (d,a) x = lagBlock k d b x + lagBlock k t a x - lagBlock k t b x -
      ∑ c ∈ (univ.filter (agree k a)).erase a, energy (d,c) x := by
  have ha : a ∈ univ.filter (agree k a) := mem_filter.mpr ⟨mem_univ _, agree_refl _ _⟩
  have h : energy (d,a) x + ∑ c ∈ (univ.filter (agree k a)).erase a, energy (d,c) x =
      lagBlock k d a x := Finset.add_sum_erase _ (fun c => energy (d,c) x) ha
  linarith only [h, restore hp ho hs hk hdt a b x]

end PPR

#print axioms PPR.restore
#print axioms PPR.restore_one
