import MarkBound
import MarkCross
import ThreeFlat

/-!
For an odd tail coprime to 3, adding a factor 3 leaves the distance
unchanged exactly when neither an unmarked column nor a marked column
can cross. Both threshold inequalities are inclusive.
-/
noncomputable section
namespace FareyProfile
open FareyMoment.Digits Finset

private theorem mark_cross_of_mem {N : ℕ} [NeZero N] (hn : 2 < N) (ho : Odd N)
    (hc : Nat.Coprime 3 N) {p : ℕ} (hp : p ∈ N.primeFactors) (h5 : 5 ≤ p)
    (hs : 8/27*floorDensity N*(9/2+markExtra N p) < 1) :
    distance N 3 < distance (3*N) 3 := by
  obtain ⟨hprime,hd,hne⟩ := Nat.mem_primeFactors.mp hp
  obtain ⟨e,m,h,rfl⟩ := Nat.exists_eq_pow_mul_and_not_dvd hne p hprime.ne_one
  have he : 0 < e := Nat.pos_of_ne_zero (fun hz => h (by simpa [hz] using hd))
  let : NeZero p := ⟨hprime.ne_zero⟩
  let : NeZero m := ⟨fun hz => hne (by rw [hz,mul_zero])⟩
  exact mark_cross hprime h5 he (hprime.coprime_iff_not_dvd.mpr h) (Nat.odd_mul.mp ho).2 hc hn hs

theorem three_criterion {N : ℕ} [NeZero N] (hn : 2 < N) (ho : Odd N)
    (hc : Nat.Coprime 3 N) :
    distance N 3 = distance (3*N) 3 ↔ flatDensity N ≤ 27/28 ∧
      (∀ p ∈ N.primeFactors, 1 ≤ (8/27)*floorDensity N*(9/2+markExtra N p)) := by
  have hq (p : ℕ) (h : p ∈ N.primeFactors) : 5 ≤ p := by
    obtain ⟨hp,hd,_⟩ := Nat.mem_primeFactors.mp h
    have h2 := hp.two_le
    have h3 : p ≠ 3 := by
      rintro rfl
      exact Nat.prime_three.coprime_iff_not_dvd.mp hc hd
    obtain ⟨j,hj⟩ := ho.of_dvd_nat hd
    omega
  constructor
  · intro h
    refine ⟨le_of_not_gt (fun h' => (unmarked_three hn ho hc h').ne h),?_⟩
    intro p hp
    exact le_of_not_gt fun h' => (mark_cross_of_mem hn ho hc hp (hq p hp) h').ne h
  rintro ⟨hf,ht⟩
  apply le_antisymm (fresh_mono Nat.prime_three (by decide) hc hn)
  apply le_of_not_gt
  intro h
  obtain ⟨z,hl,hu,hyx⟩ := (fresh_three hc hn).mp h
  have hne : N.primeFactors.Nonempty := by
    obtain ⟨p,hp,hd⟩ := Nat.exists_prime_and_dvd (show N ≠ 1 by omega)
    exact ⟨p,Nat.mem_primeFactors.mpr ⟨hp,hd,NeZero.ne N⟩⟩
  obtain ⟨p,hp,hmin⟩ := exists_min_image N.primeFactors (markExtra N) hne
  have hd : 0 ≤ markExtra N p := by
    have h1 : (1:ℝ) < p := by exact_mod_cast (Nat.prime_of_mem_primeFactors hp).one_lt
    unfold markExtra
    split
    · exact le_rfl
    exact div_nonneg zero_le_one (sub_nonneg.mpr h1.le)
  have hdF := mul_nonneg hd (floor_bounds N).1.le
  have hy := density_floor N (by omega) ho (primitiveNeg z)
  have hx : (2+markExtra N p)*floorDensity N ≤ countDensity z := by
    rcases mark_bound N (by omega) ho hq hmin z with ⟨heq,hle⟩ | hx | hx
    · exfalso
      linarith only [heq,hle,hf,hu]
    · exact hx
    exact hx.trans hyx
  rcases hl with h₁|h₂
  · linarith only [ht p hp,hdF,hx,hy,h₁]
  · linarith only [ht p hp,hx,hy,h₂]

end FareyProfile
#print axioms FareyProfile.three_criterion
