import GapDef

/-! Complete classification at one and two primes for either notion of
minimality. The positivity statements include a witness beyond every cutoff. -/
noncomputable section
namespace FareyProfile.Seed
open Finset

private theorem reversal_for_prime {p : ℕ} (hp : p.Prime) (h : 11 < p) (B : ℕ) :
    blockReversal p B ↔ 19 ≤ p := by
  constructor
  · rintro ⟨S,hs,_,_,hg⟩
    exact (negative_factor_iff hp h).mp ⟨p*S,hs.2.2.2.2.2,dvd_mul_right _ _,hg⟩
  intro hl
  obtain ⟨S,hb,hs,ht,hg,hg'⟩ := (single_prime_iff hp h B).mpr hl
  have hc := Nat.coprime_of_squarefree_mul ht.2.2.1
  have hb' (q : ℕ) (hq : q ∈ S.primeFactors) : max B 11 < q :=
    (max_le_max le_rfl h.le).trans_lt (hb q hq)
  exact ⟨S,⟨hs.1,hs.2.1,hs.2.2.1,hb',hc,ht⟩,hs,hg,hg'⟩

private theorem strong_of_positive {R : ℕ} [NeZero R] (hr : 1 < R) (ho : Odd R)
    (sr : Squarefree R) (pr : ∀ q ∈ R.primeFactors, 11 < q)
    (hf : 19/24 < floorDensity R)
    (hs : ∀ B S : ℕ, admissibleTail R S B → 0 < swapGap (R*S))
    (hd : ∀ B D : ℕ, 1 < D → D ∣ R → D ≠ R → blockReversal D B) : Strong R := by
  constructor
  · intro B
    refine ⟨hr,sr,pr,?_,hd B⟩
    rintro ⟨S,h,_,_,hn⟩
    exact hn.not_ge (hs B S h).le
  intro B
  refine ⟨fun S h => hs B S (allowed_iff.mp h).1,?_⟩
  have hmid : 19/2 < min (12*floorDensity R) swapRoot :=
    lt_min (by linarith only [hf]) (by norm_num [swapRoot])
  obtain ⟨w,hw,hw'⟩ := exists_between hmid
  have f := (floor_bounds R).1
  have hpre : 19/2 < floorDensity R*(w/floorDensity R) := by
    rwa [mul_div_cancel₀ _ f.ne']
  have hhi := (div_lt_iff₀ f).mpr (lt_min_iff.mp hw').1
  obtain ⟨S,hS,_,_,_,haux⟩ := block_dense ho sr pr B
    (block_feasible pr hpre (block_floor_lt hr).le) hhi zero_lt_one
  obtain ⟨hreg,hgap⟩ := haux hpre
  refine ⟨S,allowed_iff.mpr ⟨hS,hreg⟩,hgap ?_,hs B S hS⟩
  rw [mul_div_cancel₀ _ f.ne']
  exact (lt_min_iff.mp hw').2.le

theorem small_singleton {p : ℕ} (h : p = 13 ∨ p = 17) : Strong p := by
  have hp : p.Prime := by rcases h with rfl|rfl <;> decide
  have ht : 11 < p := by omega
  let : NeZero p := ⟨hp.ne_zero⟩
  have pr : ∀ q ∈ p.primeFactors, 11 < q := by rw [hp.primeFactors]; simpa using ht
  refine strong_of_positive hp.one_lt (hp.odd_of_ne_two (by omega)) hp.squarefree pr ?_ ?_ ?_
  · rw [floorDensity,hp.primeFactors,prod_singleton]
    rcases h with rfl|rfl <;> norm_num [baseWeight]
  · intro B S hs
    exact blocker hp ht (by omega) hs.2.2.2.2.2 (dvd_mul_right _ _)
  intro _ D hD hd hn
  rcases (Nat.dvd_prime hp).mp hd with h1|h2 <;> omega

private theorem pair_divisor {p q D : ℕ} (hp : p.Prime) (hq : q.Prime)
    (hD : 1 < D) (hv : D ∣ p*q) (hne : D ≠ p*q) : D = p ∨ D = q := by
  obtain ⟨m,hm⟩ := hv
  rcases hp.dvd_mul.mp (show p ∣ D*m by rw [← hm]; exact dvd_mul_right _ _) with hd|hd
  · obtain ⟨k,rfl⟩ := hd
    rw [mul_assoc] at hm
    have he := Nat.eq_of_mul_eq_mul_left hp.pos hm
    rcases (Nat.dvd_prime hq).mp (show k ∣ q from ⟨m,he⟩) with hk|hk
    · left
      rw [hk,mul_one]
    exact (hne (by rw [hk])).elim
  obtain ⟨k,rfl⟩ := hd
  rw [mul_left_comm] at hm
  have he := Nat.eq_of_mul_eq_mul_left hp.pos hm
  rcases (Nat.dvd_prime hq).mp (show D ∣ q from ⟨k,he⟩) with hk|hk
  · omega
  exact Or.inr hk

theorem small_pair {q : ℕ} (h : q = 23 ∨ q = 29 ∨ q = 31) : Strong (19*q) := by
  have hp : Nat.Prime 19 := by decide
  have hq : q.Prime := by rcases h with rfl|rfl|rfl <;> decide
  have hc := (Nat.coprime_primes hp hq).mpr (by omega)
  let : NeZero q := ⟨hq.ne_zero⟩
  have ho := (by decide : Odd 19).mul (hq.odd_of_ne_two (by omega))
  have sq := (Nat.squarefree_mul hc).mpr ⟨hp.squarefree,hq.squarefree⟩
  have pr (r : ℕ) (hr : r ∈ (19*q).primeFactors) : 11 < r := by
    rw [Nat.primeFactors_mul hp.ne_zero hq.ne_zero,hp.primeFactors,hq.primeFactors] at hr
    simp only [mem_union,mem_singleton] at hr
    omega
  refine strong_of_positive (by omega) ho sq pr ?_ ?_ ?_
  · rw [block_floor hc,floorDensity,floorDensity,hp.primeFactors,hq.primeFactors,
      prod_singleton,prod_singleton]
    rcases h with rfl|rfl|rfl <;> norm_num [baseWeight]
  · intro B S hs
    exact pair_strict_block hp hq (by decide) (by omega) (by omega) hs
  intro B D hD hv hn
  rcases pair_divisor hp hq hD hv hn with rfl|rfl
  · exact (reversal_for_prime hp (by decide) B).mpr le_rfl
  exact (reversal_for_prime hq (by omega) B).mpr (by omega)

theorem singleton_strong : Strong 13 := small_singleton (Or.inl rfl)

theorem pair_strong : Strong (19*23) := small_pair (Or.inl rfl)

theorem minimal_at_one {R B : ℕ} (hc : R.primeFactors.card = 1) :
    MinimalAt R B ↔ R = 13 ∨ R = 17 := by
  refine ⟨fun h => ?_,fun h => (small_singleton h).1 B⟩
  obtain ⟨p,hp⟩ := Finset.card_eq_one.mp hc
  have he := Nat.prod_primeFactors_of_squarefree h.2.1
  rw [hp,prod_singleton] at he
  subst R
  have hmem : p ∈ p.primeFactors := by rw [hp]; simp
  have hpr := Nat.prime_of_mem_primeFactors hmem
  have hl := h.2.2.1 p hmem
  have hu : p < 19 := lt_of_not_ge fun hh =>
    h.2.2.2.1 ((reversal_for_prime hpr hl B).mpr hh)
  interval_cases p <;> first | omega | norm_num at hpr

private theorem minimal_ordered_pair {p q B : ℕ} (hp : p.Prime) (hq : q.Prime)
    (hlt : p < q) (h : MinimalAt (p*q) B) : p = 19 ∧ (q = 23 ∨ q = 29 ∨ q = 31) := by
  have hmem := Nat.mem_primeFactors.mpr
    ⟨hp,dvd_mul_right p q,mul_ne_zero hp.ne_zero hq.ne_zero⟩
  have hl := h.2.2.1 p hmem
  have hd : p ≠ p*q := by nlinarith [hp.one_lt,hq.one_lt]
  have hr := (reversal_for_prime hp hl B).mp
    (h.2.2.2.2 p hp.one_lt (dvd_mul_right p q) hd)
  have hn : ¬(19 ≤ p ∧ (p = 19 → 37 ≤ q)) :=
    fun hh => h.2.2.2.1 ((pair_reversal_iff hp hq hl hlt B).mpr hh)
  have he : p = 19 := by omega
  have hu : q < 37 := by omega
  refine ⟨he,?_⟩
  have hg : 20 ≤ q := by omega
  interval_cases q <;> first | omega | norm_num at hq

theorem minimal_at_two {R B : ℕ} (hc : R.primeFactors.card = 2) :
    MinimalAt R B ↔ R = 19*23 ∨ R = 19*29 ∨ R = 19*31 := by
  constructor
  · intro h
    obtain ⟨p,q,hne,hf⟩ := Finset.card_eq_two.mp hc
    have hp := Nat.prime_of_mem_primeFactors
      (show p ∈ R.primeFactors by rw [hf]; simp)
    have hq := Nat.prime_of_mem_primeFactors
      (show q ∈ R.primeFactors by rw [hf]; simp)
    have he := Nat.prod_primeFactors_of_squarefree h.2.1
    rw [hf,prod_insert (by simpa using hne),prod_singleton] at he
    subst R
    rcases lt_or_gt_of_ne hne with hlt|hlt
    · obtain ⟨rfl,hq'⟩ := minimal_ordered_pair hp hq hlt h
      omega
    rw [mul_comm] at h ⊢
    obtain ⟨rfl,hp'⟩ := minimal_ordered_pair hq hp hlt h
    omega
  rintro (rfl|rfl|rfl)
  · exact pair_strong.1 B
  · exact (small_pair (q:=29) (by simp)).1 B
  exact (small_pair (q:=31) (by simp)).1 B

end FareyProfile.Seed
#print axioms FareyProfile.Seed.singleton_strong
#print axioms FareyProfile.Seed.pair_strong
#print axioms FareyProfile.Seed.small_singleton
#print axioms FareyProfile.Seed.small_pair
#print axioms FareyProfile.Seed.minimal_at_one
#print axioms FareyProfile.Seed.minimal_at_two
