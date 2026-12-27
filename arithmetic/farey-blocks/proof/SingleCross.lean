import CrossWindows
import WindowCrossing

/-!
A prescribed sufficiently large prime can take the common score across
the root. Choose a squarefree tail above that prime, then bound the
single score increment and the cost in the reciprocal-square sum.
-/
noncomputable section
namespace FareyProfile

private theorem single_increment {r z : ℝ} (hr : 0 < r) (hr' : r ≤ 1/10000)
    (hl : 11 < z) (hu : z < 12) :
    11*r < z / baseWeight r - z ∧ z / baseWeight r - z < 13*r := by
  let b := baseWeight r
  have h₁ : b ≤ 1-r :=
    mul_le_of_le_one_left (by linarith) (sub_le_self _ (sq_nonneg _))
  have h₂ : 1-101/100*r ≤ b := by
    unfold b baseWeight
    nlinarith [show 0 ≤ r^3 by positivity]
  have hb : 99/100 ≤ b := by linarith
  have hb0 : 0 < b := by linarith
  have hz : 0 ≤ z := by linarith
  change 11*r < z / b - z ∧ z / b - z < 13*r
  rw [lt_sub_iff_add_lt,lt_div_iff₀ hb0,sub_lt_iff_lt_add,div_lt_iff₀ hb0]
  constructor
  · linarith only [mul_le_mul_of_nonneg_left h₁ hz,
      mul_le_mul_of_nonneg_left (show b ≤ 1 by linarith) hr.le,
      mul_lt_mul_of_pos_left hl hr]
  · linarith only [mul_le_mul_of_nonneg_left h₂ hz, mul_le_mul_of_nonneg_left hb hr.le,
      mul_lt_mul_of_pos_left hu hr,hr]

private theorem before_root {P : ℕ} (hl : 10000 ≤ P) {r : ℝ}
    (hr : 0 < r) (hr' : r ≤ 1/10000) :
    ∃ S : ℕ, 0 < S ∧ Odd S ∧ Squarefree S ∧ (∀ p ∈ S.primeFactors, P < p) ∧
      swapRoot-6*r < 2/floorDensity (swapBase S) ∧
      2/floorDensity (swapBase S) < swapRoot-5*r ∧ beta S < r/10000 := by
  let C := 2 / ((16/27)*baseWeight (1/7)*baseWeight (1/11))
  have hc : 0 < C := by norm_num [C,baseWeight]
  have hcl : C < swapRoot-6*r := by
    have : C < 10 := by norm_num [C,baseWeight]
    linarith only [this,hr',swap_root_bounds.1]
  have hpos := hc.trans hcl
  have hgap : swapRoot-6*r < swapRoot-5*r := by linarith
  have hpos' := hpos.trans hgap
  obtain ⟨S,hs,hos,hss,hbs,hlo,hhi,hes⟩ := first_crossing_squarefree
    (div_pos hc hpos') (div_lt_div_of_pos_left hc hpos hgap) ((div_lt_one hpos).mpr hcl)
    (show 0 < r/10000 by positivity) P
  refine ⟨S,hs,hos,hss,hbs,?_,?_,hes⟩
  · rw [swap_floor hs (fun q hq => lt_trans (by omega : 11 < P) (hbs q hq)),← div_div]
    rw [lt_div_iff₀ (floor_bounds S).1,mul_comm]
    exact (lt_div_iff₀ hpos).mp hhi
  · rw [swap_floor hs (fun q hq => lt_trans (by omega : 11 < P) (hbs q hq)),← div_div]
    rw [div_lt_iff₀ (floor_bounds S).1,mul_comm (swapRoot-5*r)]
    exact (div_lt_iff₀ hpos').mp hlo

theorem single_window {P : ℕ} (hp : P.Prime) (hl : 10000 ≤ P) :
    ∃ S : ℕ,
      (0 < S ∧ Odd S ∧ Squarefree S ∧ (∀ p ∈ S.primeFactors, P < p) ∧
        5/(P:ℝ) ≤ swapRoot-2/floorDensity (swapBase S) ∧
        swapRoot-2/floorDensity (swapBase S) ≤ 2*(5/(P:ℝ)) ∧ beta S < (5/(P:ℝ))/10000) ∧
      (0 < P*S ∧ Odd (P*S) ∧ Squarefree (P*S) ∧ (∀ p ∈ (P*S).primeFactors, 11 < p) ∧
        5/(P:ℝ) ≤ 2/floorDensity (swapBase (P*S))-swapRoot ∧
        2/floorDensity (swapBase (P*S))-swapRoot ≤ 2*(5/(P:ℝ)) ∧
        beta (P*S) < (5/(P:ℝ))/10000) := by
  let r := 1/(P:ℝ)
  have hp0 : (10000:ℝ) ≤ P := by exact_mod_cast hl
  have hr : 0 < r := one_div_pos.mpr (by linarith)
  have hr' : r ≤ 1/10000 := one_div_le_one_div_of_le (by norm_num) hp0
  obtain ⟨S,hs,hos,hss,hbs,hlo,hhi,hes⟩ := before_root hl hr hr'
  have hc : P.Coprime S := hp.coprime_iff_not_dvd.mpr fun h =>
    lt_irrefl P (hbs P (Nat.mem_primeFactors.mpr ⟨hp,h,hs.ne'⟩))
  have hlarge (q : ℕ) (h : q ∈ S.primeFactors) : 11 < q :=
    lt_trans (by omega : 11 < P) (hbs q h)
  have hlarge' (q : ℕ) (h : q ∈ (P*S).primeFactors) : 11 < q := by
    rw [Nat.primeFactors_mul hp.ne_zero hs.ne',hp.primeFactors,Finset.singleton_union] at h
    exact (Finset.mem_insert.mp h).elim (fun he => by omega) (hlarge q)
  have hprod : 0 < P*S := mul_pos hp.pos hs
  have hf : floorDensity (swapBase (P*S)) = floorDensity (swapBase S)*baseWeight r := by
    have h := floorDensity_mul hp (by decide : 0 < 1) hs hc
    rw [pow_one] at h
    rw [swap_floor hprod hlarge',swap_floor hs hlarge,h]
    unfold r
    ring
  have hβ : beta (P*S) = r^2+beta S := by
    simpa only [pow_one,beta,r] using prime_sum hp (show 0 < 1 by decide) hs
      (hc.pow_left 1) (fun p => (1/(p:ℝ))^2)
  have hd := single_increment hr hr' (z := 2/floorDensity (swapBase S))
    (by linarith only [hlo,hr',swap_root_bounds.1]) (by linarith only [hhi,hr,swap_root_bounds.2])
  rw [div_div,← hf] at hd
  have heq : 5/(P:ℝ) = 5*r := by unfold r; ring
  simp only [heq]
  refine ⟨S,⟨hs,hos,hss,hbs,?_,?_,?_⟩,hprod,(hp.odd_of_ne_two (by omega)).mul hos,
    (Nat.squarefree_mul hc).mpr ⟨hp.squarefree,hss⟩,hlarge',?_,?_,?_⟩
  · linarith only [hhi]
  · linarith only [hlo,hr]
  · linarith only [hes,hr]
  · linarith only [hd.1,hlo]
  · linarith only [hd.2,hhi,hr]
  · nlinarith only [hβ,hes,hr,mul_le_mul_of_nonneg_right hr' hr.le]

end FareyProfile
#print axioms FareyProfile.single_window
