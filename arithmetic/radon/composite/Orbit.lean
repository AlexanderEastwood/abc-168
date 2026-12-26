import Bank
import Chart

/-! Isolate the direction part that must be corrected in signed CRT. -/
noncomputable section
namespace CR
open Matrix Finset
variable {n : ℕ} [NeZero n]

theorem mean_perm (u : (ZMod n)ˣ) : mean n * perm u = mean n := by
  unfold mean
  rw [Matrix.smul_mul,Matrix.sum_mul]
  simp_rw [perm_mul]
  exact congrArg _ (Equiv.sum_comp (Equiv.mulLeft u) perm)

theorem perm_mean (u : (ZMod n)ˣ) : perm u * mean n = mean n := by
  unfold mean
  rw [Matrix.mul_smul,Matrix.mul_sum]
  simp_rw [perm_mul]
  exact congrArg _ (Equiv.sum_comp (Equiv.mulRight u) perm)

theorem mean_fixes {X : Type} (A : Matrix (Normal n) X ℝ)
    (h : ∀ u : (ZMod n)ˣ, perm u * A = A) : mean n * A = A := by
  have hn : (Fintype.card (ZMod n)ˣ:ℝ) ≠ 0 := by positivity
  rw [mean,Matrix.smul_mul,Matrix.sum_mul]
  simp only [h,sum_const,card_univ,← Nat.cast_smul_eq_nsmul ℝ,smul_smul,inv_mul_cancel₀ hn,one_smul]

theorem mean_idem (n : ℕ) [NeZero n] : mean n * mean n = mean n := mean_fixes _ perm_mean

theorem mean_zero (n : ℕ) [NeZero n] : mean n * B (0:ZMod n) = B 0 := by
  apply mean_fixes
  intro u
  ext v z
  exact Eq.trans (perm_apply u (B (0 : ZMod n)) v z) (by
    have hu (x : ZMod n) : u.val*x = 0 ↔ x = 0 := by
      simp
    simp only [B,act,of_apply,dot_scale,hit,hu])

theorem mean_sym (h : ZMod n) : mean n * symBank h = center h := by
  rw [symBank,← flip_B,Matrix.mul_smul,Matrix.mul_add,← Matrix.mul_assoc,flip,mean_perm,center]
  ext v z
  simp only [Matrix.smul_apply,smul_eq_mul,Matrix.add_apply]
  ring

theorem mean_range (h : ZMod n) :
    (mean n * symBank h).mulVecLin.range ≤ (symBank h).mulVecLin.range := by
  let R := (Fintype.card (ZMod n)ˣ:ℝ)⁻¹ • ∑ u : (ZMod n)ˣ, side u
  have he (u : (ZMod n)ˣ) : perm u * symBank h = symBank h * side u := by
    rw [symBank,Matrix.mul_smul,Matrix.smul_mul,Matrix.mul_add,Matrix.add_mul,perm_B,perm_B]
  have e : mean n * symBank h = symBank h * R := by
    unfold R mean
    rw [Matrix.smul_mul,Matrix.mul_smul,Matrix.sum_mul,Matrix.mul_sum]
    simp_rw [he]
  rw [e,mulVecLin_mul]
  exact LinearMap.range_comp_le_range _ _

omit [NeZero n] in
theorem kernel_eq (h : ZMod n) :
    kernels h = (2:ℝ) • (B (0:ZMod n) - symBank h) := by
  ext v z
  simp only [kernels,of_apply,K,B,symBank,Matrix.smul_apply,Matrix.sub_apply,Matrix.add_apply,
    smul_eq_mul]
  ring



omit [NeZero n] in
theorem free_action (v : Normal n) : Function.Injective (fun u : (ZMod n)ˣ => act u v) := by
  intro u w h
  have h1 : u.val*v.val.1 = w.val*v.val.1 := congrArg (fun i : Normal n => i.val.1) h
  have h2 : u.val*v.val.2 = w.val*v.val.2 := congrArg (fun i : Normal n => i.val.2) h
  obtain ⟨a,b,hb⟩ := v.property
  apply Units.ext
  linear_combination a*h1+b*h2+(w.val-u.val)*hb

theorem mean_apply (v w : Normal n) : mean n w v =
    (Fintype.card (ZMod n)ˣ:ℝ)⁻¹ * (if det v.val w.val = 0 then 1 else 0) := by
  simp only [mean, Matrix.smul_apply,smul_eq_mul,Matrix.sum_apply,perm,of_apply]
  congr 1
  have he : det v.val w.val = 0 ↔ ∃ u : (ZMod n)ˣ, act u w = v := by
    rw [show det v.val w.val = 0 ↔ det w.val v.val = 0 by
      unfold det; constructor <;> intro h <;> linear_combination -h,
      det_iff w.property v.property]
    exact ⟨fun ⟨u,e⟩ => ⟨u,Subtype.ext e.symm⟩, fun ⟨u,e⟩ => ⟨u,congrArg Subtype.val e.symm⟩⟩
  by_cases h : det v.val w.val = 0
  · obtain ⟨u,hu⟩ := he.mp h
    rw [ite_eq_left h]
    have ha (x : (ZMod n)ˣ) : act x w = v ↔ x=u := by
      rw [←hu]
      exact (free_action w).eq_iff
    simp [ha]
  rw [ite_eq_right h]
  exact sum_eq_zero (fun u _ => ite_eq_right (fun e => h (he.mpr ⟨u,e⟩)))

private theorem enough_columns (A : Bank n)
    (ha : ∀ v : Normal n, ∃ f : Grid n → ℝ, ∀ w : Normal n, (∑ z, A w z * f z) =
      if det v.val w.val = 0 then 1 else 0) :
    (mean n).mulVecLin.range ≤ A.mulVecLin.range := by
  choose f hf using ha
  let W : Matrix (Grid n) (Normal n) ℝ :=
    Matrix.of fun z v => (Fintype.card (ZMod n)ˣ:ℝ)⁻¹ * f v z
  have h : A * W = mean n := by
    ext w v
    rw [mean_apply,← hf v w,mul_apply,Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro z _
    exact mul_left_comm _ _ _
  rw [← h, Matrix.mulVecLin_mul]
  exact LinearMap.range_comp_le_range _ _

theorem span_zero (n : ℕ) [NeZero n] :
    (B (0:ZMod n)).mulVecLin.range = (mean n).mulVecLin.range := by
  apply le_antisymm
  · conv => lhs; rw [← mean_zero n, Matrix.mulVecLin_mul]
    exact LinearMap.range_comp_le_range _ _
  apply enough_columns
  intro v
  obtain ⟨f,hf⟩ := isolate_zero v.val
  exact ⟨f,fun w => hf w.val⟩

theorem span_energy {h : ZMod n} (hh : h ≠ 0) :
    (mean n).mulVecLin.range ≤ (B 0 - symBank h).mulVecLin.range := by
  apply enough_columns
  intro v
  obtain ⟨f,hf⟩ := isolate v.property hh
  refine ⟨fun z => 2 * f z, fun w => ?_⟩
  rw [← hf w.val w.property]
  apply Finset.sum_congr rfl
  intro z _
  simp only [symBank,B,Matrix.sub_apply,Matrix.add_apply,Matrix.smul_apply,smul_eq_mul,
    of_apply,K]
  ring

end CR
