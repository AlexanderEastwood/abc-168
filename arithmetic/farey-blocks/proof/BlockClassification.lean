import GapFive
import GapSign
import GapEscape

/-!
# The possible cardinalities of minimal Farey reversal obstructions

A block is nonempty and squarefree, with all primes above 11. Fixing
a cutoff before choosing the block, requiring a strict nonvacuous
witness uniform in the cutoff, and testing the whole real sign
profile give the same set of possible cardinalities.

At sizes at most five the actual blocks are classified, too. There is
no assertion that the construction lists all larger examples.
-/
noncomputable section
namespace FareyProfile.Seed

/-- A size is attained or excluded independently of the cutoff. -/
def Attainable (n : ℕ) : Prop := n = 1 ∨ n = 2 ∨ 6 ≤ n

private theorem one_card : (Nat.primeFactors 13).card = 1 := by
  rw [(by decide : Nat.Prime 13).primeFactors,Finset.card_singleton]

private theorem two_card : (Nat.primeFactors (19*23)).card = 2 := by
  rw [Nat.primeFactors_mul (by decide) (by decide),
    (by decide : Nat.Prime 19).primeFactors,(by decide : Nat.Prime 23).primeFactors,
    Finset.singleton_union,Finset.card_pair (by decide)]

theorem minimal_bound {R B : ℕ} (h : MinimalAt R B) :
    Attainable R.primeFactors.card := by
  have hc := count_pos h.1
  by_contra hn
  unfold Attainable at hn
  exact no_middle (by omega) (by omega) h

theorem sign_bound {R : ℕ} (h : MinimalSign R) : Attainable R.primeFactors.card := by
  by_cases hu : R.primeFactors.card ≤ 5
  · exact minimal_bound ((minimal_iff_sign (B:=0) hu).mpr h)
  exact .inr (.inr (by omega))

/-- A single block witnesses both versions, with strict signs and
nonvacuity for every cutoff. -/
theorem joint_witness {n : ℕ} (hn : Attainable n) :
    ∃ R : ℕ, R.primeFactors.card = n ∧ Strong R ∧ MinimalSign R := by
  rcases hn with rfl|rfl|h
  · exact ⟨13,one_card,singleton_strong,
      (minimal_iff_sign (one_card.le.trans (by decide))).mp (singleton_strong.1 0)⟩
  · exact ⟨19*23,two_card,pair_strong,
      (minimal_iff_sign (two_card.le.trans (by decide))).mp (pair_strong.1 0)⟩
  exact large_sign reversal_not_sign n h

/-- Complete cardinality classification at every fixed cutoff, even
when the definition permits an obstruction with no allowed cofactor. -/
theorem minimal_sizes (n B : ℕ) :
    (∃ R : ℕ, R.primeFactors.card = n ∧ MinimalAt R B) ↔
      n = 1 ∨ n = 2 ∨ 6 ≤ n := by
  constructor
  · rintro ⟨R,rfl,h⟩
    exact minimal_bound h
  intro h
  obtain ⟨R,hc,hs,_⟩ := joint_witness h
  exact ⟨R,hc,hs.1 B⟩

/-- Strict nonvacuous uniform version. -/
theorem strong_sizes (n : ℕ) :
    (∃ R : ℕ, R.primeFactors.card = n ∧ Strong R) ↔ n = 1 ∨ n = 2 ∨ 6 ≤ n := by
  constructor
  · rintro ⟨R,rfl,h⟩
    exact minimal_bound (h.1 0)
  intro h
  obtain ⟨R,hc,hs,_⟩ := joint_witness h
  exact ⟨R,hc,hs⟩

/-- Full open-window profile version. -/
theorem sign_sizes (n : ℕ) :
    (∃ R : ℕ, R.primeFactors.card = n ∧ MinimalSign R) ↔ n = 1 ∨ n = 2 ∨ 6 ≤ n := by
  constructor
  · rintro ⟨R,rfl,h⟩
    exact sign_bound h
  intro h
  obtain ⟨R,hc,_,hs⟩ := joint_witness h
  exact ⟨R,hc,hs⟩

/-- Direct test for the actual two signed distances and the specified score window. -/
theorem walk_test {R : ℕ} (hr : 1 < R) (hs : Squarefree R)
    (hp : ∀ p ∈ R.primeFactors, 11 < p)
    (hu : R.primeFactors.card ≤ 5) (B : ℕ) :
    (∃ S, Allowed R S B ∧ 0 < swapGap S ∧ swapGap (R*S) < 0) ↔
      ¬ 13 ∣ R ∧ ¬ 17 ∣ R ∧ ¬ (19*23) ∣ R ∧ ¬ (19*29) ∣ R ∧ ¬ (19*31) ∣ R := by
  change _ ↔ Free R
  rw [← reversal_through_five hr hs hp hu B]
  constructor
  · rintro ⟨S,ha,h₁,h₂⟩
    exact ⟨S,(allowed_iff.mp ha).1,(allowed_iff.mp ha).2,h₁,h₂⟩
  rintro ⟨S,hs',hg,h₁,h₂⟩
  exact ⟨S,allowed_iff.mpr ⟨hs',hg⟩,h₁,h₂⟩

/-- The complete list of minimal blockers on at most five primes. -/
theorem minimal_through_five {R B : ℕ} (hu : R.primeFactors.card ≤ 5) :
    MinimalAt R B ↔ R = 13 ∨ R = 17 ∨ R = 19*23 ∨ R = 19*29 ∨ R = 19*31 := by
  constructor
  · intro h
    have hc := count_pos h.1
    rcases lt_trichotomy R.primeFactors.card 2 with h'|h'|h'
    · obtain h₁|h₁ := (minimal_at_one (by omega : R.primeFactors.card = 1)).mp h
      · exact .inl h₁
      exact .inr (.inl h₁)
    · exact .inr (.inr ((minimal_at_two h').mp h))
    exact (no_middle h' hu h).elim
  rintro (rfl|rfl|rfl|rfl|rfl)
  · exact singleton_strong.1 B
  · exact (small_singleton (p:=17) (by simp)).1 B
  · exact pair_strong.1 B
  · exact (small_pair (q:=29) (by simp)).1 B
  exact (small_pair (q:=31) (by simp)).1 B

/-- Every cardinality from six on gives a counterexample to extending
the five-divisor criterion with the same list of divisors. -/
theorem beyond_five (n : ℕ) (hn : 6 ≤ n) :
    ∃ R : ℕ, R.primeFactors.card = n ∧ Free R ∧ Strong R ∧ MinimalSign R := by
  obtain ⟨R,hc,hs,hm⟩ := joint_witness (n:=n) (.inr (.inr hn))
  refine ⟨R,hc,free_of_proper (by omega) ?_,hs,hm⟩
  intro D hD hv hne
  exact free_of_reversal ((hs.1 0).2.2.2.2 D hD hv hne)

/-- Six is exactly the first size at which avoiding the five
forbidden divisors ceases to guarantee a reversal. -/
theorem five_test_fails_iff (n B : ℕ) :
    (∃ R : ℕ, R.primeFactors.card = n ∧ 1 < R ∧ Squarefree R ∧
      (∀ p ∈ R.primeFactors, 11 < p) ∧ Free R ∧ ¬ blockReversal R B) ↔ 6 ≤ n := by
  constructor
  · rintro ⟨R,rfl,hr,hs,hp,hf,hn⟩
    by_contra! h
    exact hn ((reversal_through_five hr hs hp (by omega) B).mpr hf)
  intro h
  obtain ⟨R,hc,hf,hs,_⟩ := beyond_five n h
  obtain ⟨hr,hsq,hp,hn,_⟩ := hs.1 B
  exact ⟨R,hc,hr,hsq,hp,hf,hn⟩

end FareyProfile.Seed
#print axioms FareyProfile.Seed.minimal_bound
#print axioms FareyProfile.Seed.sign_bound
#print axioms FareyProfile.Seed.joint_witness
#print axioms FareyProfile.Seed.minimal_sizes
#print axioms FareyProfile.Seed.strong_sizes
#print axioms FareyProfile.Seed.sign_sizes
#print axioms FareyProfile.Seed.walk_test
#print axioms FareyProfile.Seed.minimal_through_five
#print axioms FareyProfile.Seed.beyond_five
#print axioms FareyProfile.Seed.five_test_fails_iff
