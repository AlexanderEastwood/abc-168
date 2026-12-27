import SeedMinimal

/-! The tail in the minimality theorem must be allowed to depend on the
subblock. If T and 23*T are both regular, T is strictly below the core
root. In particular a single choice of S cannot reverse both 29 and
23*29. The argument uses neither an endpoint test nor a seed certificate. -/
noncomputable section
namespace FareyProfile.Seed

theorem nested_score {p T : ℕ} (hp : p.Prime) (ht : 11 < p)
    (hb : 12 * baseWeight (1/(p:ℝ)) ≤ swapRoot)
    (h : regularSwap T) (h' : regularSwap (p*T)) :
    swapScore T < swapRoot ∧ 0 < swapGap T := by
  obtain ⟨hT,ho,_,pr,hl,_,_⟩ := h
  have hcop := Nat.coprime_of_squarefree_mul h'.2.2.1
  have hp' : ∀ q ∈ p.primeFactors, 11 < q := by
    rw [hp.primeFactors]
    simpa using ht
  have hs := (block_score hp.pos hT hp' pr hcop).2.2
  have hu : swapScore T < swapRoot := by
    rw [hs]
    apply (mul_lt_mul_of_pos_left h'.2.2.2.2.2.1 (floor_bounds p).1).trans_le
    rw [floorDensity,hp.primeFactors,Finset.prod_singleton,mul_comm]
    exact hb
  exact ⟨hu,before_sign hT ho pr hl hu⟩

/-- The quantifier obstruction already occurs on the nested pair 29 and
23*29. Only regularity of the two resulting comparisons is needed. -/
theorem nested_23 {T : ℕ} (h : regularSwap T) (h' : regularSwap (23*T)) :
    0 < swapGap T :=
  (nested_score (by decide : Nat.Prime 23) (by decide)
    (by norm_num [baseWeight,swapRoot]) h h').2

theorem no_common_nested {p D R : ℕ} (hp : p.Prime) (ht : 11 < p)
    (hb : 12 * baseWeight (1/(p:ℝ)) ≤ swapRoot) (hd : 1 < D)
    (hv : p*D ∣ R) (hlt : p*D < R) :
    ¬ ∃ S : ℕ, ∀ M : ℕ, 1 < M → M ∣ R → M ≠ R →
      regularSwap (M*S) ∧ swapGap (M*S) < 0 := by
  rintro ⟨S,hs⟩
  have hDle : D ≤ p*D := Nat.le_mul_of_pos_left D hp.pos
  obtain ⟨hD,hn⟩ := hs D hd (dvd_trans (dvd_mul_left _ _) hv) (hDle.trans_lt hlt).ne
  have hpair := (hs (p*D) (hd.trans_le hDle) hv hlt.ne).1
  rw [mul_assoc] at hpair
  exact hn.not_ge (nested_score hp ht hb hD hpair).2.le

theorem no_common_23 {D R : ℕ} (hd : 1 < D) (hv : 23*D ∣ R) (hlt : 23*D < R) :
    ¬ ∃ S : ℕ, ∀ M : ℕ, 1 < M → M ∣ R → M ≠ R →
      regularSwap (M*S) ∧ swapGap (M*S) < 0 :=
  no_common_nested (by decide : Nat.Prime 23) (by decide)
    (by norm_num [baseWeight,swapRoot]) hd hv hlt

/-- A single common witness is impossible for any block with at least
three distinct primes, one of which is between 13 and 37. -/
theorem no_common_small {p R : ℕ} (hp : p.Prime) (ht : 11 < p) (hu : p ≤ 37)
    (hd : p ∣ R) (hr : 2 < R.primeFactors.card) :
    ¬ ∃ S : ℕ, ∀ M : ℕ, 1 < M → M ∣ R → M ≠ R →
      regularSwap (M*S) ∧ swapGap (M*S) < 0 := by
  obtain ⟨q,hq,hne⟩ : ∃ q ∈ R.primeFactors, q ≠ p := by
    by_contra! hall
    have hsub : R.primeFactors ⊆ ({p} : Finset ℕ) :=
      fun q h => Finset.mem_singleton.mpr (hall q h)
    have := Finset.card_le_card hsub
    rw [Finset.card_singleton] at this
    omega
  obtain ⟨hq',hdq,hr'⟩ := Nat.mem_primeFactors.mp hq
  have hv := ((Nat.coprime_primes hp hq').mpr hne.symm).mul_dvd_of_dvd_of_dvd hd hdq
  have hl : p*q < R := by
    refine lt_of_le_of_ne (Nat.le_of_dvd (Nat.pos_of_ne_zero hr') hv) ?_
    intro he
    rw [← he,Nat.primeFactors_mul hp.ne_zero hq'.ne_zero,hp.primeFactors,hq'.primeFactors,
      Finset.singleton_union,Finset.card_insert_of_notMem (by simpa using hne.symm),
      Finset.card_singleton] at hr
    omega
  refine no_common_nested hp ht ?_ hq'.one_lt hv hl
  have hpe : (1:ℝ) < p := by exact_mod_cast hp.one_lt
  have hpu : (p:ℝ) ≤ 37 := by exact_mod_cast hu
  have hpos : 0 < (p:ℝ) := by linarith
  have hunit := sub_nonneg.mpr ((div_le_one hpos).mpr hpe.le)
  have hle : baseWeight (1/(p:ℝ)) ≤ 1-1/(p:ℝ) :=
    mul_le_of_le_one_left hunit (sub_le_self _ (sq_nonneg _))
  have hfrac := one_div_le_one_div_of_le hpos hpu
  unfold swapRoot
  linarith only [hle,hfrac]

theorem no_common_six (B : ℕ) :
    ¬ ∃ S : ℕ, ∀ D : ℕ, 1 < D → D ∣ 23*29*31*37*41*43 → D ≠ 23*29*31*37*41*43 →
      admissibleTail D S B ∧ regularSwap S ∧ 0 < swapGap S ∧ swapGap (D*S) < 0 := by
  rintro ⟨S,h⟩
  apply no_common_23 (D:=29) (R:=23*29*31*37*41*43) (by decide) (by decide) (by decide)
  refine ⟨S,?_⟩
  intro M hm hv he
  obtain ⟨hT,_,_,hn⟩ := h M hm hv he
  exact ⟨hT.2.2.2.2.2,hn⟩

end FareyProfile.Seed
#print axioms FareyProfile.Seed.nested_score
#print axioms FareyProfile.Seed.nested_23
#print axioms FareyProfile.Seed.no_common_nested
#print axioms FareyProfile.Seed.no_common_small
#print axioms FareyProfile.Seed.no_common_23
#print axioms FareyProfile.Seed.no_common_six
