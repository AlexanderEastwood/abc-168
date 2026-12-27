import SeedCommon
import SeedMain
import SeedSmall

/-! Arbitrarily large minimal obstructions in a fixed Farey-walk comparison.
All sign, prime-supply and finite certificate hypotheses are discharged here. -/
noncomputable section
namespace FareyProfile.Seed

/-- A positive gap means the right-hand level is closer to uniform.
Here distance is total variation of the specified row of the transition matrix. -/
theorem gap_as_distance (T : ℕ) [NeZero T] :
    swapGap T = distance (3*7^7*11^6*T) 3 - distance (3*7^6*11^7*T) 3 := by
  rw [swapGap,swapLeft,swapRight,walk3_eq,walk3_eq]

/-- The score window and arithmetic hypotheses, without a distance assumption. -/
def InBand (T : ℕ) : Prop :=
  0 < T ∧ Odd T ∧ Squarefree T ∧ (∀ p ∈ T.primeFactors, 11 < p) ∧
    19/2 < swapScore T ∧ swapScore T < 12

theorem band_iff {T : ℕ} : InBand T ↔ regularSwap T := by
  constructor
  · rintro ⟨ht,ho,hs,hp,hl,hu⟩
    exact ⟨ht,ho,hs,hp,hl,hu,swap_safe ht hs hp hl hu⟩
  · rintro ⟨ht,ho,hs,hp,hl,hu,_⟩
    exact ⟨ht,ho,hs,hp,hl,hu⟩

def Allowed (D S B : ℕ) : Prop :=
  InBand S ∧ InBand (D*S) ∧ D.Coprime S ∧ (∀ q ∈ S.primeFactors, B < q)

theorem allowed_iff {D S B : ℕ} : Allowed D S B ↔ admissibleTail D S B ∧ regularSwap S := by
  constructor
  · rintro ⟨hs,hd,hc,hb⟩
    exact ⟨⟨hs.1,hs.2.1,hs.2.2.1,fun q hq => max_lt (hb q hq) (hs.2.2.2.1 q hq),
      hc,band_iff.mp hd⟩,band_iff.mp hs⟩
  · rintro ⟨⟨_,_,_,hp,hc,hd⟩,hs⟩
    exact ⟨band_iff.mpr hs,band_iff.mpr hd,hc,fun q hq => (max_lt_iff.mp (hp q hq)).1⟩

theorem all_sizes (n : ℕ) (hn : 6 ≤ n) : Obstruction n := by
  have h : ∃ l : List ℕ, l.length = n ∧ Ready l := by
    rcases le_or_gt n 10 with hu | hl
    · exact small_ready pos_pass neg_pass hn hu
    exact large_ready n hl
  obtain ⟨l,rfl,hr⟩ := h
  exact from_ready hr

/-- For each size from six on, one and the same R works beyond every
cutoff B. Every proper nontrivial divisor admits a reversal. No single S
can witness them all. At least one admissible extension exists for R. -/
theorem arbitrary_blocks (n : ℕ) (hn : 6 ≤ n) :
    ∃ R : ℕ, R.primeFactors.card = n ∧ 1 < R ∧ Odd R ∧ Squarefree R ∧
      23 ∣ R ∧ 29 ∣ R ∧ (∀ q ∈ R.primeFactors, 11 < q) ∧ 19/24 < floorDensity R ∧
      ∀ B : ℕ,
        (∀ S, Allowed R S B → 0 < swapGap (R*S)) ∧
        (∃ S, Allowed R S B ∧ 0 < swapGap S ∧ 0 < swapGap (R*S)) ∧
        (∀ D : ℕ, 1 < D → D ∣ R → D ≠ R →
          ∃ S, Allowed D S B ∧ 0 < swapGap S ∧ swapGap (D*S) < 0) ∧
        ¬ ∃ S, ∀ D : ℕ, 1 < D → D ∣ R → D ≠ R →
          Allowed D S B ∧ 0 < swapGap S ∧ swapGap (D*S) < 0 := by
  obtain ⟨R,hcard,hr,ho,sr,h23,h29,pr,hf,hd⟩ := (all_sizes n hn).nonvacuous
  refine ⟨R,hcard,hr,ho,sr,h23,h29,pr,hf,?_⟩
  intro B
  obtain ⟨hp,hdiv,S,hs,hg,hx,hy⟩ := hd B
  refine ⟨fun T ht => hp T (allowed_iff.mp ht).1,
    ⟨S,allowed_iff.mpr ⟨hs,hg⟩,hx,hy⟩,?_,?_⟩
  · intro D hD hv hne
    obtain ⟨T,ht,hreg,h₁,h₂⟩ := hdiv D hD hv hne
    exact ⟨T,allowed_iff.mpr ⟨ht,hreg⟩,h₁,h₂⟩
  · rintro ⟨T,ht⟩
    apply no_common_small (by decide : Nat.Prime 23) (by decide) (by decide) h23 (by omega)
    refine ⟨T,?_⟩
    intro D hD hv hne
    obtain ⟨ha,_,hneg⟩ := ht D hD hv hne
    exact ⟨band_iff.mp ha.2.1,hneg⟩

end FareyProfile.Seed
#print axioms FareyProfile.Seed.gap_as_distance
#print axioms FareyProfile.Seed.band_iff
#print axioms FareyProfile.Seed.allowed_iff
#print axioms FareyProfile.Seed.all_sizes
#print axioms FareyProfile.Seed.arbitrary_blocks
