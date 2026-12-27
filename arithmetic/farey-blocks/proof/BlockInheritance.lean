import BlockReverse

/-!
A negative test value for an entire block transfers to every nonempty
subblock. The argument does not use the global endpoint criterion.
-/
noncomputable section
namespace FareyProfile

theorem smaller_target {D E : ℕ} [NeZero D] [NeZero E]
    (hd : Odd D) (he : Odd E) (pe : ∀ p ∈ E.primeFactors, 11 < p)
    (hc : D.Coprime E) {z : ℝ} (hz : z ≤ 12) (hw : 19/2 < floorDensity (D*E)*z)
    (hn : blockKernel (D*E) z 1 1 < 0) :
    ∃ y : ℝ, y ≤ z ∧ 19/2 < floorDensity D*y ∧ blockKernel D y 1 1 < 0 := by
  have hct : Continuous (fun t => blockKernel D z t t) := by
    have hh : Continuous (fun t : ℝ => (z,t)) := by fun_prop
    simpa only [Function.comp_def,Function.uncurry] using (block_continuous D).comp hh
  have h5 : ∀ q ∈ E.primeFactors, 5 ≤ q := fun q hq => by have := pe q hq; omega
  have hneg : signAvg E (blockKernel D z) < 0 := by
    rw [← block_crt hc]
    simpa only [blockKernel,mul_one] using hn
  obtain ⟨t,ht,hf,hv⟩ := sparse_point he h5 (blockKernel D z) (block_no_marks hd hz) hct
  have ht0 := zero_lt_one.trans_le ht
  have hz0 := pos_of_mul_pos_right (lt_trans (by norm_num) hw) (floor_bounds _).1.le
  refine ⟨z/t, div_le_self hz0.le ht,?_,?_⟩
  · rw [block_floor hc] at hw
    have h : floorDensity E*z ≤ z/t := by
      rw [le_div_iff₀ ht0]
      linarith only [mul_le_mul_of_nonneg_left hf hz0.le]
    exact hw.trans_le (by rw [mul_assoc]; exact mul_le_mul_of_nonneg_left h (floor_bounds D).1.le)
  have hh := div_neg_of_neg_of_pos hneg (diagMoment_pos h5)
  rwa [hv,block_scale D z ht,mul_div_cancel_left₀ _ ht0.ne'] at hh

theorem reverse_target {D : ℕ} [NeZero D] (hd : 1 < D) (hod : Odd D) (sd : Squarefree D)
    (pd : ∀ q ∈ D.primeFactors, 11 < q) (B : ℕ) {z : ℝ}
    (hu : z ≤ 12) (hw : 19/2 < floorDensity D*z) (hn : blockKernel D z 1 1 < 0) :
    blockReversal D B := by
  rcases hu.eq_or_lt with h|h
  · subst z
    exact reverse_endpoint hd hod sd pd B (by linarith only [hw]) hn
  rcases le_total swapRoot (floorDensity D * 12) with hb|hb
  · exact reverse_large_floor hd hod sd pd B hb
  exact reverse_at hod sd pd B (block_feasible pd hw (block_floor_lt hd).le) h hn hw
    ((mul_le_mul_of_nonneg_left hu (floor_bounds D).1.le).trans hb)

theorem every_subblock {R D : ℕ} [NeZero R] (hor : Odd R) (sr : Squarefree R)
    (pr : ∀ p ∈ R.primeFactors, 11 < p) (hd : 1 < D) (hdv : D ∣ R)
    (hw : 19/24 < floorDensity R) (hn : blockKernel R 12 1 1 < 0) (B : ℕ) :
    blockReversal D B := by
  have hD := hor.of_dvd_nat hdv
  have pD (p : ℕ) (hp : p ∈ D.primeFactors) := pr p (Nat.primeFactors_mono hdv (NeZero.ne R) hp)
  obtain ⟨E,rfl⟩ := hdv
  have hE : E ∣ D*E := dvd_mul_left _ _
  let : NeZero D := ⟨by omega⟩
  let : NeZero E := ⟨(Nat.pos_of_dvd_of_pos hE (NeZero.pos (D*E))).ne'⟩
  have pE (p : ℕ) (hp : p ∈ E.primeFactors) :=
    pr p (Nat.primeFactors_mono hE (NeZero.ne (D*E)) hp)
  have hc := (Nat.coprime_of_squarefree_mul sr)
  obtain ⟨z,hz,hpre,hn'⟩ := smaller_target hD (hor.of_dvd_nat hE) pE hc le_rfl
    (by linarith only [hw]) hn
  exact reverse_target hd hD ((Nat.squarefree_mul hc).mp sr).1 pD B hz hpre hn'

end FareyProfile
#print axioms FareyProfile.smaller_target
#print axioms FareyProfile.reverse_target
#print axioms FareyProfile.every_subblock
