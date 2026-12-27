import FourBounds
/-! A single prime gives a lower bound after passage to the joint sign.
The constant is sharp, with equality at modulus three. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk

private theorem prime_gap (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1/3) :
    x^2/12 ≤ (1-Fourth.loss x) - (1-3*x^2+2*x^3) := by
  have hs : x^2 ≤ 1/9 := by nlinarith
  have h1 : 0 < 1-x^2 := by linarith
  have h2 : Fourth.loss x ≤ (9/4)*x^2 := by
    rw [Fourth.loss, div_le_iff₀ h1]
    nlinarith only [mul_nonneg (sq_nonneg x) (sub_nonneg.mpr hs)]
  nlinarith only [h2,mul_nonneg (sq_nonneg x) (sub_nonneg.mpr hu)]

theorem factor_floor {n p : ℕ} [NeZero n] (hn : 2 < n) (ho : Odd n)
    (hp : p ∈ n.primeFactors) : (1/(p:ℝ))^2 / 12 ≤ distance n 4 := by
  obtain ⟨hpr,hd,hne⟩ := Nat.mem_primeFactors.mp hp
  have h3 : 2 < p := lt_of_le_of_ne hpr.two_le (fun e => by
    subst p
    exact (by decide : ¬ Odd 2) (ho.of_dvd_nat hd))
  obtain ⟨e,m,hnd,heq⟩ := Nat.exists_eq_pow_mul_and_not_dvd hne p hpr.ne_one
  have he : 0 < e := by
    by_contra! h
    rw [Nat.eq_zero_of_le_zero h,pow_zero,one_mul] at heq
    exact hnd (heq ▸ hd)
  have hc := (Nat.coprime_pow_left_iff he p m).mpr (hpr.coprime_iff_not_dvd.mpr hnd)
  let : NeZero p := ⟨hpr.ne_zero⟩
  let : NeZero m := ⟨fun hm => hnd (hm.symm ▸ dvd_zero p)⟩
  subst n
  have hl : Witness (p^e) (stay p) (moved p) ((1/(p:ℝ))^2) := local_event hpr he h3
  have hr : Witness m 1 1 (tv (fourMass (n:=m)) (fun _ => uniformWeight m)) := by
    refine ⟨le_rfl,fun _ => True,inferInstance,fun _ => Iff.rfl,?_,?_⟩
    · simpa only [Fourth.mass,ite_true] using stat_sum m
    · simpa only [Fourth.mass,ite_true] using four_sum m
  obtain ⟨h,g,d,hg,hu,hv⟩ := witness_join hc hl hr
  have hlow := (@four_projection _ _ hn _ _ _ h g d hg hu hv).1
  rw [mul_one, mul_one] at hlow
  exact (prime_gap (1/(p:ℝ)) (by positivity)
    (one_div_le_one_div_of_le (by norm_num) (by exact_mod_cast h3))).trans hlow

end FareyProfile
#print axioms FareyProfile.factor_floor
