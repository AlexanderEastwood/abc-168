import GapSort
import GapCompare
import GapForbidden

/-! Complete divisibility test through five primes. -/
noncomputable section
namespace FareyProfile.Seed

theorem count_pos {R : ℕ} (hr : 1 < R) : 0 < R.primeFactors.card := by
  obtain ⟨p,hp,hd⟩ := Nat.exists_prime_and_dvd hr.ne'
  exact Finset.card_pos.mpr ⟨p,Nat.mem_primeFactors.mpr ⟨hp,hd,by omega⟩⟩

/-- Above two primes, avoiding the small obstructions forces a
negative endpoint and sufficient room for the pre-score. -/
theorem gap_bounds {R : ℕ} (hr : 1 < R) (hs : Squarefree R)
    (hp : ∀ p ∈ R.primeFactors, 11 < p)
    (hc : 3 ≤ R.primeFactors.card) (hu : R.primeFactors.card ≤ 5)
    (hf : Free R) : Odd R ∧ H R 12 < 0 ∧ 19/24 < floorDensity R := by
  obtain ⟨l,hl,rfl,hh⟩ := sorted_cases hr hs hp hc hu hf
  refine ⟨hl.odd,?_⟩
  rcases hh with ⟨ps,rfl,h⟩|h
  · exact box_19 hl h
  exact box_23 hl h

theorem free_of_reversal {R B : ℕ} (h : blockReversal R B) : Free R := by
  obtain ⟨S,hs,_,_,hn⟩ := h
  by_contra hf
  exact hn.not_ge (strict_forbidden hf hs.2.2.2.2.2).le

/-- An exact test on unbounded prime inputs for all support sizes up to five. -/
theorem reversal_through_five {R : ℕ} (hr : 1 < R) (hs : Squarefree R)
    (hp : ∀ p ∈ R.primeFactors, 11 < p)
    (hu : R.primeFactors.card ≤ 5) (B : ℕ) :
    blockReversal R B ↔ Free R := by
  refine ⟨free_of_reversal,?_⟩
  intro hf
  have hc := count_pos hr
  rcases lt_trichotomy R.primeFactors.card 2 with h|h|h
  · exact size1_free hr hs hp (by omega) hf B
  · exact size2_free hr hs hp h hf B
  obtain ⟨ho,hn,hw⟩ := gap_bounds hr hs hp h hu hf
  let : NeZero R := ⟨by omega⟩
  rw [H_eq] at hn
  exact reverse_endpoint hr ho hs hp B hw hn

theorem sign_through_five {R : ℕ} (hr : 1 < R) (hs : Squarefree R)
    (hp : ∀ p ∈ R.primeFactors, 11 < p) (hu : R.primeFactors.card ≤ 5) :
    SignBlock R ↔ ¬ Free R := by
  refine ⟨?_,sign_forbidden hr hs hp⟩
  intro h hf
  exact reversal_not_sign hr hs hp ((reversal_through_five hr hs hp hu 0).mpr hf) h

private theorem subblock {R D : ℕ} (hr : 1 < R) (hs : Squarefree R)
    (hp : ∀ p ∈ R.primeFactors, 11 < p)
    (hu : R.primeFactors.card ≤ 5) (hv : D ∣ R) :
    Squarefree D ∧ (∀ p ∈ D.primeFactors, 11 < p) ∧ D.primeFactors.card ≤ 5 := by
  have hsub := Nat.primeFactors_mono hv (show R ≠ 0 by omega)
  exact ⟨hs.squarefree_of_dvd hv, fun p h => hp p (hsub h),
    (Finset.card_le_card hsub).trans hu⟩

theorem minimal_iff_sign {R B : ℕ} (hu : R.primeFactors.card ≤ 5) :
    MinimalAt R B ↔ MinimalSign R := by
  constructor
  · rintro ⟨hr,hs,hp,hb,hd⟩
    refine ⟨hr,hs,hp,(sign_through_five hr hs hp hu).mpr ?_,?_⟩
    · exact fun h => hb ((reversal_through_five hr hs hp hu B).mpr h)
    intro D hD hv hne
    obtain ⟨sd,pd,_⟩ := subblock hr hs hp hu hv
    exact reversal_not_sign hD sd pd (hd D hD hv hne)
  rintro ⟨hr,hs,hp,hb,hd⟩
  refine ⟨hr,hs,hp,fun h => reversal_not_sign hr hs hp h hb,?_⟩
  intro D hD hv hne
  obtain ⟨sd,pd,hc⟩ := subblock hr hs hp hu hv
  apply (reversal_through_five hD sd pd hc B).mpr
  exact of_not_not fun h => hd D hD hv hne ((sign_through_five hD sd pd hc).mpr h)

theorem no_middle {R B : ℕ} (hc : 3 ≤ R.primeFactors.card)
    (hu : R.primeFactors.card ≤ 5) : ¬ MinimalAt R B := by
  rintro ⟨hr,hs,hp,hb,hd⟩
  have hf := free_of_proper hc fun D hD hv hne => free_of_reversal (hd D hD hv hne)
  exact hb ((reversal_through_five hr hs hp hu B).mpr hf)

end FareyProfile.Seed
#print axioms FareyProfile.Seed.gap_bounds
#print axioms FareyProfile.Seed.free_of_reversal
#print axioms FareyProfile.Seed.reversal_through_five
#print axioms FareyProfile.Seed.sign_through_five
#print axioms FareyProfile.Seed.minimal_iff_sign
#print axioms FareyProfile.Seed.no_middle
