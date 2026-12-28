import PairExamples

/-! Existence for the ordinary definition. A lack of admissible starting
points is allowed here. No strict or nonvacuous conclusion follows. -/
namespace FareyProfile.Vary

theorem minimal_exists (a : Pair) (B : ℕ) : ∃ R : ℕ, MinimalAt a R B := by
  classical
  let P := fun R : ℕ => 1 < R ∧ Squarefree R ∧ (∀ p ∈ R.primeFactors, a.q < p) ∧
    ¬ Reverses a R B
  have h : ∃ R, P R := by
    obtain ⟨R,hr,_,hs,hp,_,hd,_⟩ := first_crossing_squarefree
      (by norm_num : (0:ℝ) < 1/2) (by norm_num : (1:ℝ)/2 < 3/4) (by norm_num)
      zero_lt_one a.q
    have h1 : 1 < R := by
      by_contra! h
      have : R = 1 := by omega
      rw [this] at hd
      norm_num [floorDensity] at hd
    let : NeZero R := ⟨hr.ne'⟩
    refine ⟨R,h1,hs,hp,?_⟩
    rintro ⟨S,⟨hs',ht,hc,_⟩,_,_⟩
    let : NeZero S := ⟨hs'.1.ne'⟩
    have hl := hs'.2.2.2.2.1
    rw [(score_mul a hp hs'.2.2.2.1 hc).2.2] at hl
    have hle := mul_lt_mul_of_pos_left ht.2.2.2.2.2 (floor_bounds R).1
    linarith only [hle,hd,hl]
  obtain ⟨hr,hs,hp,hb⟩ := Nat.find_spec h
  refine ⟨Nat.find h,hr,hs,hp,hb,?_⟩
  intro D hd hv hne
  by_contra hn
  have hpos := (lt_trans Nat.zero_lt_one hr).ne'
  have hD : P D := ⟨hd,hs.squarefree_of_dvd hv,
    fun p hq => hp _ (Nat.primeFactors_mono hv hpos hq),hn⟩
  exact hne (le_antisymm (Nat.le_of_dvd (Nat.pos_of_ne_zero hpos) hv) (Nat.find_min' h hD))

end FareyProfile.Vary
#print axioms FareyProfile.Vary.minimal_exists
