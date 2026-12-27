import LayerPair

/-! Paired local laws against tests vanishing on every marked pair.
The surviving ordinary and flat probabilities do not depend on the
prime exponent. At 3 with exponent one we give the full normalized law. -/
noncomputable section
namespace FareyProfile

def unitMass (p : ℕ) : ℝ := (p:ℝ)*((p:ℝ)-3)/((p:ℝ)^2-1)
def flatMass (p : ℕ) : ℝ := 1/((p:ℝ)+1)
def flatRatio (p : ℕ) : ℝ := (p:ℝ)/((p:ℝ)-1)

private theorem sparse_mean {r b c : ℝ} {e : ℕ} (hb : 0 < b) (hbc : b ≤ c)
    (he : 0 < e) (g : ℝ → ℝ) (hg : ∀ x, 2*b ≤ x → g x = 0) :
    layerMean g r b c e = -(r/(1-r^2))*g b := by
  induction e with
  | zero => omega
  | succ e ih =>
    by_cases h : e = 0
    · subst e
      norm_num [layerMean,layerWeight,deltaTest]
      rw [hg (b+c) (by linarith)]
      ring
    have he' := Nat.pos_of_ne_zero h
    have he1 : (1:ℝ) ≤ e := by exact_mod_cast he'
    have hx : b ≤ (e:ℝ)*b := le_mul_of_one_le_left hb.le he1
    have hc := layer_change g r b c he'
    rw [hg ((e:ℝ)*b+c) (by linarith),hg (((e:ℝ)+1)*b) (by linarith),
      hg (((e:ℝ)+1)*b+c) (by linarith)] at hc
    simp only [mul_zero,add_zero,sub_zero] at hc
    exact (sub_eq_zero.mp hc).symm.trans (ih he')

private theorem sparse_coeff {p : ℕ} (h5 : 5 ≤ p) :
    let r := 1/(p:ℝ)
    r/(1+r) = flatMass p ∧ 1-r/(1+r)-2*r/(1-r^2) = unitMass p ∧
    (1-r^2)/baseWeight r = flatRatio p := by
  intro r
  have hx : (5:ℝ) ≤ p := by exact_mod_cast h5
  have hp : 0 < (p:ℝ) := by linarith
  have hp1 : 0 < (p:ℝ)-1 := by linarith
  have hp2 : 0 < (p:ℝ)^2-1 := by nlinarith
  have hr : 0 < r := by unfold r; positivity
  have hr1 : r ≤ 1/5 := one_div_le_one_div_of_le (by norm_num) hx
  have h2 : 0 < 1-r^2 := by nlinarith
  have h1 : 0 < 1-r := by linarith
  refine ⟨?_,?_,?_⟩
  · rw [flatMass]
    field_simp
    unfold r
    field_simp
  · rw [unitMass]
    field_simp
    unfold r
    field_simp
    ring
  · rw [baseWeight,flatRatio]
    field_simp
    unfold r
    field_simp

theorem sparse_pair {p e : ℕ} [NeZero p] (hp : p.Prime) (h5 : 5 ≤ p) (he : 0 < e)
    (F : ℝ → ℝ → ℝ)
    (hF : ∀ x y : ℝ, (2 ≤ x ∧ 1 ≤ y ∨ 2 ≤ y ∧ 1 ≤ x) → F x y = 0) :
    pairAvg (p^e) (fun x y =>
      F (x / baseWeight (1/(p:ℝ))) (y / baseWeight (1/(p:ℝ)))) =
      unitMass p * F 1 1 + flatMass p * F (flatRatio p) (flatRatio p) := by
  let r := 1/(p:ℝ)
  let b := baseWeight r
  let c := 1-r^2
  have hr : 0 < r := by unfold r; positivity
  have hr1 : r ≤ 1/5 := one_div_le_one_div_of_le (by norm_num) (by exact_mod_cast h5)
  have hc : 0 < c := by unfold c; nlinarith
  have hb : 0 < b := mul_pos hc (by linarith : 0 < 1-r)
  have hbc : b ≤ c := mul_le_of_le_one_right hc.le (by linarith : 1-r ≤ 1)
  obtain ⟨ha,hu,hc'⟩ := sparse_coeff h5
  have hm := sparse_mean (r:=r) hb hbc he (fun t => F (t/b) 1)
    (fun t ht => hF _ _ (Or.inl ⟨(le_div_iff₀ hb).mpr ht,le_rfl⟩))
  have hn := sparse_mean (r:=r) hb hbc he (fun t => F 1 (t/b))
    (fun t ht => hF _ _ (Or.inr ⟨(le_div_iff₀ hb).mpr ht,le_rfl⟩))
  rw [pair_layer_avg hp he (by omega)]
  change layerPair (fun x y => F (x/b) (y/b)) r b c e = _
  simp only [layerPair,div_self hb.ne'] at hm hn ⊢
  rw [hm,hn,show c/b = flatRatio p from hc',← ha,← hu]
  unfold r
  ring

theorem sparse_three (F : ℝ → ℝ → ℝ) :
    pairAvg 3 (fun x y => F (x / baseWeight (1/3)) (y / baseWeight (1/3))) =
      3/8*(F 1 (5/2) + F (5/2) 1) + 1/4*F (3/2) (3/2) := by
  refine (pair_layer_avg Nat.prime_three (show 0 < 1 by decide) (by decide)
    (fun x y => F (x / baseWeight (1/3)) (y / baseWeight (1/3)))).trans ?_
  norm_num [layerPair,layerMean,layerWeight,deltaTest,baseWeight]
  ring

end FareyProfile
#print axioms FareyProfile.sparse_pair
#print axioms FareyProfile.sparse_three
