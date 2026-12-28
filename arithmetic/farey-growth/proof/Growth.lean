import SharpWeights
import SharpTarget
import SharpBase
import SharpEnvelope
import OrdinaryGrowth

/-! For the (11,q) family a reversal exists exactly when the score window
leaves room for both comparisons. The same cutoff B is used throughout. -/
namespace FareyProfile.Growth
open Vary

theorem density_of_allowed {a : Pair} {R S B : ℕ} (hr : 1 < R)
    (hp : ∀ p ∈ R.primeFactors, a.q < p) (ha : Allowed a R S B) :
    19/24 < floorDensity R := by
  obtain ⟨hS,hT,hc,_⟩ := ha
  let : NeZero R := ⟨by omega⟩
  let : NeZero S := ⟨hS.1.ne'⟩
  have hlo := hS.2.2.2.2.1
  rw [(score_mul a hp hS.2.2.2.1 hc).2.2] at hlo
  have hu := mul_lt_mul_of_pos_left hT.2.2.2.2.2 (floor_bounds R).1
  linarith only [hlo,hu]

theorem reverses_iff {q R : ℕ} (hq : q.Prime) (hl : 127 ≤ q)
    (hr : 1 < R) (hs : Squarefree R) (hp : ∀ p ∈ R.primeFactors, q < p) (B : ℕ) :
    Reverses (largePair q hq hl) R B ↔ 19/24 < floorDensity R := by
  constructor
  · rintro ⟨S,ha,_⟩
    exact density_of_allowed hr hp ha
  intro hf
  let l := R.primeFactors.sort (· ≤ ·)
  have pr (p : ℕ) (h : p ∈ l) : q < p := hp p ((Finset.mem_sort (· ≤ ·)).mp h)
  have hv : Seed.Valid l := by
    refine ⟨Finset.sort_nodup _ _,fun p h => ?_⟩
    have hm := (Finset.mem_sort (· ≤ ·)).mp h
    exact ⟨Nat.prime_of_mem_primeFactors hm,by have := hp p hm; omega⟩
  have he : l.prod = R := by
    have e := List.prod_toFinset (fun p : ℕ => p) hv.nd
    simpa [l, Finset.sort_toFinset, Nat.prod_primeFactors_of_squarefree hs] using e.symm
  have hne : l ≠ [] := by
    intro he'
    rw [he',List.prod_nil] at he
    omega
  rw [← he] at hf ⊢
  let : NeZero l.prod := ⟨hv.ne⟩
  have hfactors (r : ℕ) (hm : r ∈ l.prod.primeFactors) : q < r := by
    rw [hv.factors] at hm
    exact pr r (List.mem_toFinset.mp hm)
  obtain ⟨ρ,h1,h2,hz,hpos,hneg⟩ := large_root hq hl
  obtain ⟨x,hu,hlo,hi,hx,hsp⟩ := target hv hne hf h1 h2
  refine reverses _ hv.odd hv.sq hfactors hu hlo ?_ ?_ B
  · rcases le_or_gt (114/10) x with hx' | hx'
    · exact landing hl (sharp_base hq hl) (fun _ ht _ => high_nonpos hq hl (by linarith))
        (weights hl) (power_small hl) hv pr hf hx' hu.le hsp
    · have hm := (min_le_iff.mp hx).resolve_right (not_le.mpr hx')
      exact (spread_negative (by linarith : 0 < ρ) hz hneg hv hm hx'.le).2 (Or.inl hne)
  · rcases le_total (floorDensity l.prod * x) (1055/100) with h | h
    · exact low_positive hq hl hlo h
    · exact hpos _ h hi

/-- The reversing start may differ from the given start. -/
theorem allowed_iff_reverses {q R : ℕ} (hq : q.Prime) (hl : 127 ≤ q)
    (hr : 1 < R) (hs : Squarefree R) (hp : ∀ p ∈ R.primeFactors, q < p) (B : ℕ) :
    (∃ S, Allowed (largePair q hq hl) R S B) ↔ Reverses (largePair q hq hl) R B := by
  constructor
  · rintro ⟨S,h⟩
    exact (reverses_iff hq hl hr hs hp B).mpr (density_of_allowed hr hp h)
  · rintro ⟨S,h,_⟩
    exact ⟨S,h⟩

theorem no_nonvacuous {q : ℕ} (hq : q.Prime) (hl : 127 ≤ q) (B : ℕ) :
    ¬ ∃ R, 1 < R ∧ Squarefree R ∧ (∀ p ∈ R.primeFactors, q < p) ∧
      (∃ S, Allowed (largePair q hq hl) R S B) ∧ ¬ Reverses (largePair q hq hl) R B := by
  rintro ⟨R,hr,hs,hp,ha,hb⟩
  exact hb ((allowed_iff_reverses hq hl hr hs hp B).mp ha)

theorem minimal_iff {q R : ℕ} (hq : q.Prime) (hl : 127 ≤ q)
    (hr : 1 < R) (hs : Squarefree R) (hp : ∀ p ∈ R.primeFactors, q < p) (B : ℕ) :
    MinimalAt (largePair q hq hl) R B ↔ floorDensity R ≤ 19/24 ∧
      ∀ D : ℕ, 1 < D → D ∣ R → D ≠ R → 19/24 < floorDensity D := by
  have t (D : ℕ) (hd : 1 < D) (hv : D ∣ R) :=
    reverses_iff hq hl hd (hs.squarefree_of_dvd hv)
      (fun _ hh => hp _ (Nat.primeFactors_mono hv (by omega) hh)) B
  have u := (reverses_iff hq hl hr hs hp B).not
  rw [not_lt] at u
  constructor
  · rintro ⟨_,_,_,hb,hmin⟩
    exact ⟨u.mp hb, fun D hd hv hn => (t D hd hv).mp (hmin D hd hv hn)⟩
  · rintro ⟨hb,hmin⟩
    exact ⟨hr,hs,hp,u.mpr hb,fun D hd hv hn => (t D hd hv).mpr (hmin D hd hv hn)⟩

/-- If empty comparison windows count, even their least size is superlinear. -/
theorem superlinear {q R : ℕ} (hq : q.Prime) (hl : 127 ≤ q)
    (hlog : 13000 ≤ Real.log (q:ℝ)) (hr : 1 < R) (hs : Squarefree R)
    (hp : ∀ p ∈ R.primeFactors, q < p) (B : ℕ)
    (hb : ¬ Reverses (largePair q hq hl) R B) :
    q ^ 22 < R.primeFactors.card ^ 21 := by
  by_contra! hc
  exact hb ((reverses_iff hq hl hr hs hp B).mpr (ordinary_growth hlog hp hc))

end FareyProfile.Growth
#print axioms FareyProfile.Growth.density_of_allowed
#print axioms FareyProfile.Growth.reverses_iff
#print axioms FareyProfile.Growth.allowed_iff_reverses
#print axioms FareyProfile.Growth.no_nonvacuous
#print axioms FareyProfile.Growth.minimal_iff
#print axioms FareyProfile.Growth.superlinear
