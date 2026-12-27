import DensityFloor

/-! A unit with lower entry p−1 has exactly one marked layer. The
terminal correction appears precisely when the exponent is one.
The other orientation is ordinary. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits Finset
open scoped Fin.CommRing

def markExtra (n p : ℕ) : ℝ := if p^2 ∣ n then 0 else 1/((p:ℝ)-1)

theorem markExtra_pow {p e m : ℕ} (hp : p.Prime) (h5 : 5 ≤ p) (he : 0 < e)
    (hc : p.Coprime m) :
    markExtra (p^e*m) p = if e=1 then 1/((p:ℝ)-1) else 0 := by
  by_cases h : e = 1
  · subst e
    have hn : ¬ p^2 ∣ p*m := by
      rw [pow_two]
      exact fun hd => hp.coprime_iff_not_dvd.mp hc
        (Nat.dvd_of_mul_dvd_mul_left (by omega : 0 < p) hd)
    simp [markExtra,hn]
  have hh := dvd_mul_of_dvd_left (Nat.pow_dvd_pow p (by omega : 2 ≤ e)) m
  simp [markExtra,h,hh]

private theorem first_layer {p e : ℕ} (hp : p.Prime) (he : 0 < e) :
    layer p p e (baseWeight (1/(p:ℝ))) (1-(1/(p:ℝ))^2) =
      (2 + if e=1 then 1/((p:ℝ)-1) else 0)*baseWeight (1/(p:ℝ)) := by
  by_cases h : e = 1
  · subst e
    have hp' : 1 < (p:ℝ) := by exact_mod_cast hp.one_lt
    have hp0 : 0 < (p:ℝ) := by linarith
    have hpm : 0 < (p:ℝ)-1 := by linarith
    simp [layer,baseWeight]
    field_simp
    ring
  have he2 : 2 ≤ e := by omega
  have hn (j : ℕ) (hj : 2 ≤ j) : ¬ p^j ∣ p := by
    intro hdiv
    have hd : p*p ∣ p*1 := by simpa [pow_two] using (Nat.pow_dvd_pow p hj).trans hdiv
    exact hp.not_dvd_one (Nat.dvd_of_mul_dvd_mul_left hp.pos hd)
  rw [layer,ite_eq_right h,ite_eq_right (hn e he2),add_zero,add_zero]
  let f (j : ℕ) := if p^j ∣ p then baseWeight (1/(p:ℝ)) else 0
  have hs : (∑ j ∈ range 2, f j) = ∑ j ∈ range e, f j := by
    apply sum_subset (range_mono he2)
    intro j _ hj
    exact ite_eq_right (hn j (le_of_not_gt (mt mem_range.mpr hj)))
  rw [← hs]
  simp [sum_range_succ,f,two_mul]

private theorem local_low {p e : ℕ} [NeZero p] (hp : p.Prime) (h5 : 5 ≤ p) (he : 0 < e) :
    ∃ z : Primitive (p^e),
      countDensity z = (2 + if e=1 then 1/((p:ℝ)-1) else 0)*baseWeight (1/(p:ℝ)) ∧
      countDensity (primitiveNeg z) = baseWeight (1/(p:ℝ)) := by
  have hpe : p ≤ p^e := Nat.le_self_pow he.ne' _
  let z : Primitive (p^e) := ⟨(1,⟨p-1,by omega⟩),(0,1),by simp [det]⟩
  have hv : z.val.2.val = p-1 := rfl
  have hn : z.val.2 ≠ 0 := by
    intro h
    rw [h,Fin.val_zero] at hv
    omega
  have hu : ¬ p ∣ z.val.2.val := fun hd =>
    (by omega : z.val.2.val < p).not_ge (Nat.le_of_dvd (by omega) hd)
  have hneg : (primitiveNeg z).val.2.val+p = p^e+1 := by
    change (-z.val.2).val+p = p^e+1
    rw [Fin.val_neg,ite_eq_right hn,hv]
    omega
  have hpdiv : p ∣ p^e := dvd_pow_self _ he.ne'
  have hu' : ¬ p ∣ (primitiveNeg z).val.2.val := by
    intro hd
    have h := dvd_add hd (dvd_refl p)
    rw [hneg,Nat.dvd_add_right hpdiv] at h
    exact hp.not_dvd_one h
  have ht : ¬ p ∣ (primitiveNeg z).val.2.val+1 := by
    intro hd
    have h := dvd_add hd (dvd_refl p)
    rw [show (primitiveNeg z).val.2.val+1+p = p^e+2 by omega,Nat.dvd_add_right hpdiv] at h
    have := Nat.le_of_dvd (by decide : 0 < 2) h
    omega
  refine ⟨z,?_,?_⟩
  · rw [layer_density hp he,ite_eq_right hu,hv,show p-1+1 = p by omega,first_layer hp he]
  · rw [layer_density hp he,ite_eq_right hu',layer_ordinary he ht]

private theorem low_split {l m : ℕ} [NeZero l] [NeZero m] (c : l.Coprime m)
    (z : Primitive (l*m)) :
    countDensity z = countDensity (primitiveCRT c z).1 * countDensity (primitiveCRT c z).2 := by
  have h : localCount z = localCount (primitiveCRT c z).1 * localCount (primitiveCRT c z).2 :=
    orientedCRT c z
  unfold countDensity
  rw [Fintype.card_congr (primitiveCRT c),Fintype.card_prod,h]
  push_cast
  ring

theorem low_mark {p e m : ℕ} [NeZero p] [NeZero m]
    (hp : p.Prime) (h5 : 5 ≤ p) (he : 0 < e) (hc : p.Coprime m) {t : ℝ} (h : matched m t) :
    ∃ z : Primitive (p^e*m),
      countDensity z = (2 + markExtra (p^e*m) p)*baseWeight (1/(p:ℝ))*t ∧
      countDensity (primitiveNeg z) = baseWeight (1/(p:ℝ))*t := by
  rw [markExtra_pow hp h5 he hc]
  obtain ⟨x,hx,hx'⟩ := local_low hp h5 he
  obtain ⟨y,hy,hy'⟩ := h
  have c := hc.pow_left e
  refine ⟨(primitiveCRT c).symm (x,y),?_,?_⟩
  · rw [low_split c,Equiv.apply_symm_apply]
    exact congrArg₂ (· * ·) hx hy
  · rw [low_split c,fourNegCRT c,Equiv.apply_symm_apply]
    exact congrArg₂ (· * ·) hx' hy'

end FareyProfile
#print axioms FareyProfile.markExtra_pow
#print axioms FareyProfile.low_mark
