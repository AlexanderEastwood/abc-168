import PrimeFiber

/-! Primitive additive characters separate normal directions for every
positive modulus. The real sum over all units makes the test independent
of which primitive normal is chosen to name the direction. -/

noncomputable section
namespace CR
open Finset
variable {n : ℕ} [NeZero n]

def ramanujan (t : ZMod n) : ℝ :=
  ∑ u : (ZMod n)ˣ, (ZMod.stdAddChar (u.val*t)).re

theorem ramanujan_unit (a : (ZMod n)ˣ) (t : ZMod n) :
    ramanujan (a.val*t) = ramanujan t := by
  unfold ramanujan
  apply Fintype.sum_equiv (Equiv.mulRight a)
  intro i
  simp [mul_assoc]

omit [NeZero n] in
private theorem unit_preserves (u : (ZMod n)ˣ) {t : ZMod n} (ht : t ≠ 0) :
    u.val * t ≠ 0 := by
  intro e
  have h := congrArg (fun z : ZMod n => u⁻¹.val*z) e
  exact ht (by simpa [← mul_assoc] using h)

private theorem char_re_lt {t : ZMod n} (ht : t ≠ 0) : (ZMod.stdAddChar t).re < 1 := by
  have hn : ‖ZMod.stdAddChar t‖ = 1 := Circle.norm_coe _
  refine lt_of_le_of_ne (hn ▸ Complex.re_le_norm _) ?_
  intro h
  apply ht
  apply ZMod.injective_stdAddChar
  rw [AddChar.map_zero_eq_one]
  apply Complex.ext
  · exact h
  · exact Complex.abs_re_eq_norm.mp (by rw [hn,h,abs_one])

theorem ramanujan_strict {t : ZMod n} (ht : t ≠ 0) : ramanujan t < ramanujan (0 : ZMod n) := by
  unfold ramanujan
  apply Finset.sum_lt_sum_of_nonempty univ_nonempty
  intro i _
  simp only [mul_zero,AddChar.map_zero_eq_one, Complex.one_re]
  exact char_re_lt (unit_preserves i ht)

theorem ramanujan_orthogonal (a : ZMod n) {b : ZMod n} (hb : b ≠ 0) :
    ∑ j : ZMod n, ramanujan (a+b*j) = 0 := by
  unfold ramanujan
  rw [Finset.sum_comm]
  apply Finset.sum_eq_zero
  intro u _
  have ch : ∑ j : ZMod n, ZMod.stdAddChar (u.val*b*j) = 0 :=
    AddChar.sum_eq_zero_of_ne_one (ZMod.isPrimitive_stdAddChar n (unit_preserves u hb))
  rw [← Complex.re_sum]
  simp only [mul_add, ← mul_assoc, AddChar.map_add_eq_mul, ← Finset.mul_sum, ch, mul_zero,
    Complex.zero_re]

private theorem bins {w : Grid n} (hw : Primitive w) (F : ZMod n → ℝ) :
    (∑ z, F (dot w z)) = (n:ℝ) * ∑ t, F t := by
  obtain ⟨x,y,bez⟩ := hw
  rw [← Equiv.sum_comp (coordinate bez), Fintype.sum_prod_type, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  have e (j : ZMod n) : dot w (coordinate bez (i,j)) = i := by
    simp only [dot,coordinate,Equiv.coe_fn_mk]
    linear_combination i * bez
  simp [e,ZMod.card]

private theorem orthogonal {w : Grid n} (hw : Primitive w) {v : Grid n} (hne : det v w ≠ 0)
    (F : ZMod n → ℝ) :
    (∑ z, F (dot w z) * ramanujan (dot v z)) = 0 := by
  obtain ⟨x,y,bez⟩ := hw
  rw [← Equiv.sum_comp (coordinate bez), Fintype.sum_prod_type]
  apply Finset.sum_eq_zero
  intro i _
  have e (j : ZMod n) : dot w (coordinate bez (i,j)) = i := by
    simp only [dot,coordinate,Equiv.coe_fn_mk]
    linear_combination i * bez
  have f (j : ZMod n) : dot v (coordinate bez (i,j)) =
      (x*v.1+y*v.2)*i + (-(det v w))*j := by
    simp only [dot,det,coordinate,Equiv.coe_fn_mk]
    ring
  simp only [e, f, ← Finset.mul_sum, ramanujan_orthogonal _ (neg_ne_zero.mpr hne), mul_zero]

def weight (h : ZMod n) : ℝ :=
  (n:ℝ) * (2 * ramanujan (0 : ZMod n) - ramanujan h - ramanujan (-h))

theorem weight_pos {h : ZMod n} (hh : h ≠ 0) : 0 < weight h := by
  unfold weight
  apply mul_pos (Nat.cast_pos.mpr (Nat.pos_of_ne_zero (NeZero.ne n)))
  linarith only [ramanujan_strict hh, ramanujan_strict (neg_ne_zero.mpr hh)]

private theorem diagonal {w : Grid n} (hw : Primitive w) (h : ZMod n) :
    (∑ z, K h w z * ramanujan (dot w z)) = weight h := by
  unfold K
  rw [bins hw (fun t => (2*hit 0 t-hit h t-hit (-h) t)*ramanujan t)]
  simp [weight,hit,sub_mul,Finset.sum_sub_distrib,ite_mul]

theorem direction_character {v w : Grid n} (hv : Primitive v) (hw : Primitive w) (h : ZMod n) :
    (∑ z, K h w z * ramanujan (dot v z)) = if det v w = 0 then weight h else 0 := by
  by_cases hdet : det v w = 0
  · rw [ite_eq_left hdet, ← diagonal hw]
    obtain ⟨a,ha⟩ := (det_iff hv hw).mp hdet
    apply Finset.sum_congr rfl
    intro z _
    have hdot : dot w z = a.val * dot v z := by rw [ha]; simp [dot,mul_add,mul_assoc]
    rw [hdot,ramanujan_unit]
  rw [ite_eq_right hdet]
  exact orthogonal hw hdet (fun t => 2*hit 0 t-hit h t-hit (-h) t)

/-- A single real-valued linear test isolates exactly a primitive direction.
It works at every positive modulus and every nonzero lag, including order two. -/
theorem isolate {v : Grid n} (hv : Primitive v) {h : ZMod n} (hh : h ≠ 0) :
    ∃ f : Grid n → ℝ, ∀ w : Grid n, Primitive w →
       (∑ z, K h w z * f z) = if det v w = 0 then 1 else 0 := by
  refine ⟨fun z => ramanujan (dot v z) / weight h, fun w hw => ?_⟩
  simp only [← mul_div_assoc, ← Finset.sum_div, direction_character hv hw h]
  split
  · exact div_self (weight_pos hh).ne'
  · exact zero_div _

end CR

#print axioms CR.intersect
#print axioms CR.det_iff
#print axioms CR.isolate_zero
#print axioms CR.isolate
