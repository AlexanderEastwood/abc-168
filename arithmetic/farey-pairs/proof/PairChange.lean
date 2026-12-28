import PairExamples
import PairLower
import PairEndpoint
import BlockClassification

/-! Compare the two pairs under a single definition on actual walks. -/
namespace FareyProfile.Vary

def original : Pair := ⟨7,11,by decide,by decide,by decide,by decide⟩

theorem original_reverses (R B : ℕ) :
    Reverses original R B ↔ blockReversal R B := by
  change (∃ S, Seed.Allowed R S B ∧ 0 < swapGap S ∧ swapGap (R*S) < 0) ↔ _
  constructor
  · rintro ⟨S,hs,hg,hn⟩
    exact ⟨S,(Seed.allowed_iff.mp hs).1,(Seed.allowed_iff.mp hs).2,hg,hn⟩
  rintro ⟨S,hs,hr,hg,hn⟩
  exact ⟨S,Seed.allowed_iff.mpr ⟨hs,hr⟩,hg,hn⟩

theorem original_minimal (R B : ℕ) : MinimalAt original R B ↔ Seed.MinimalAt R B := by
  simp only [MinimalAt,Seed.MinimalAt,original_reverses]
  rfl

theorem original_strong (R : ℕ) : Strong original R ↔ Seed.Strong R := by
  simp only [Strong,Seed.Strong,original_minimal]
  rfl

/-- Every eligible block on at most two primes permits a reversal at (7,17). -/
theorem small_reverses {R : ℕ} (hr : 1 < R) (hs : Squarefree R)
    (hp : ∀ p ∈ R.primeFactors, 17 < p) (hc : R.primeFactors.card ≤ 2) (B : ℕ) :
    Reverses examplePair R B := by
  by_contra hn
  have := Small.at_least_three hr hs hp (B:=B) hn
  omega

/-- The very same multiplier and arbitrarily high auxiliary cutoff. -/
theorem changed_pair (B : ℕ) :
    ¬ Reverses original (19*23) B ∧ Reverses examplePair (19*23) B := by
  have h19 : Nat.Prime 19 := by decide
  have h23 : Nat.Prime 23 := by decide
  constructor
  · intro h
    have hf := Seed.free_of_reversal ((original_reverses _ _).mp h)
    exact hf.2.2.1 (dvd_refl _)
  exact Small.two_reverses h19 h23 (by decide) (by decide) B

/-- At (7,17), this is an exact classification through five, with no upper
bound on the primes. Nothing is asserted here about its spectrum above five. -/
theorem through_five (n B : ℕ) (hn : n ≤ 5) :
    (∃ R : ℕ, R.primeFactors.card = n ∧ MinimalAt examplePair R B) ↔ 3 ≤ n := by
  constructor
  · rintro ⟨R,rfl,hr,hs,hp,hb,_⟩
    exact Small.at_least_three hr hs hp (B:=B) hb
  intro hl
  have : n = 3 ∨ n = 4 ∨ n = 5 := by omega
  rcases this with rfl|rfl|rfl
  · exact ⟨_,size3.1,size3.2.1 B⟩
  · exact ⟨_,size4.1,size4.2.1 B⟩
  exact ⟨_,size5.1,size5.2.1 B⟩

/-- Each missing size at (7,11) occurs at (7,17), strictly and for every cutoff. -/
theorem gap_disappears (n : ℕ) (hl : 3 ≤ n) (hu : n ≤ 5) :
    (∀ B, ¬ ∃ R : ℕ, R.primeFactors.card = n ∧ MinimalAt original R B) ∧
    (∃ R : ℕ, R.primeFactors.card = n ∧ Strong examplePair R) := by
  constructor
  · rintro B ⟨R,hc,h⟩
    have := (Seed.minimal_sizes n B).mp ⟨R,hc,(original_minimal R B).mp h⟩
    omega
  have : n = 3 ∨ n = 4 ∨ n = 5 := by omega
  rcases this with rfl|rfl|rfl
  · exact ⟨_,size3⟩
  · exact ⟨_,size4⟩
  exact ⟨_,size5⟩

/-- Together just these two prime pairs realize every positive size. -/
theorem all_positive_sizes (n : ℕ) (hn : 0 < n) :
    ∃ R : ℕ, R.primeFactors.card = n ∧ (Strong original R ∨ Strong examplePair R) := by
  by_cases h : 3 ≤ n ∧ n ≤ 5
  · obtain ⟨R,hc,hs⟩ := (gap_disappears n h.1 h.2).2
    exact ⟨R,hc,Or.inr hs⟩
  obtain ⟨R,hc,hs⟩ := (Seed.strong_sizes n).mpr (by omega)
  exact ⟨R,hc,Or.inl ((original_strong R).mpr hs)⟩

end FareyProfile.Vary
#print axioms FareyProfile.Vary.original_reverses
#print axioms FareyProfile.Vary.small_reverses
#print axioms FareyProfile.Vary.changed_pair
#print axioms FareyProfile.Vary.through_five
#print axioms FareyProfile.Vary.gap_disappears
#print axioms FareyProfile.Vary.all_positive_sizes
