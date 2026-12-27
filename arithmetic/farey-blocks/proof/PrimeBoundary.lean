import PrimeWitness
import ObstructionTail

noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

/-! A sharp classification in the common-score window for the fixed
pair of swapped exponents. The other primes may be required to exceed
any prescribed bound. The upper endpoint is deliberately excluded
in the definition of regularSwap. -/

theorem blocker {p T : ℕ} (hp : p.Prime) (hgt : 11 < p) (hl : p < 19)
    (hr : regularSwap T) (hd : p ∣ T) : 0 < swapGap T := by
  have small : p = 13 ∨ p = 17 := by
    interval_cases p <;> first | decide | norm_num at hp
  obtain ⟨ht,ho,_,htail,lo,hi,_⟩ := hr
  exact sign_obstruction ht ho htail small hd lo hi.le

theorem single_prime_iff {p : ℕ} (hp : p.Prime) (hgt : 11 < p) (B : ℕ) :
    (∃ S : ℕ, (∀ q ∈ S.primeFactors, max B p < q) ∧ regularSwap S ∧
      regularSwap (p*S) ∧ 0 < swapGap S ∧ swapGap (p*S) < 0) ↔ 19 ≤ p := by
  refine ⟨?_,fun h => prescribed_reversal hp h B⟩
  rintro ⟨S,_,_,hr,_,h⟩
  exact le_of_not_gt (fun hn => (blocker hp hgt hn hr (dvd_mul_right p S)).not_ge h.le)

theorem negative_factor_iff {p : ℕ} (hp : p.Prime) (hgt : 11 < p) :
    (∃ T : ℕ, regularSwap T ∧ p ∣ T ∧ swapGap T < 0) ↔ 19 ≤ p := by
  constructor
  · rintro ⟨T,hr,hd,hn⟩
    exact le_of_not_gt (fun hl => (blocker hp hgt hl hr hd).not_ge hn.le)
  intro hl
  obtain ⟨S,_,_,hr,_,hn⟩ := prescribed_reversal hp hl 0
  exact ⟨p*S,hr,dvd_mul_right _ _,hn⟩

theorem distances_flip {p : ℕ} (hp : p.Prime) (hgt : 11 < p) :
    (∃ S : ℕ, regularSwap S ∧ regularSwap (p*S) ∧
        walk3 (swapRight S) < walk3 (swapLeft S) ∧
        walk3 (p*swapLeft S) < walk3 (p*swapRight S)) ↔ 19 ≤ p := by
  have left (S : ℕ) : p*swapLeft S = swapLeft (p*S) := by unfold swapLeft; ring
  have right (S : ℕ) : p*swapRight S = swapRight (p*S) := by unfold swapRight; ring
  constructor
  · rintro ⟨S,_,hr,_,hn⟩
    rw [left,right] at hn
    exact (negative_factor_iff hp hgt).mp ⟨p*S,hr,dvd_mul_right _ _,sub_neg.mpr hn⟩
  intro hl
  obtain ⟨S,_,hs,hr,hg,hn⟩ := prescribed_reversal hp hl 0
  exact ⟨S,hs,hr,sub_pos.mp hg,by rw [left,right]; exact sub_neg.mp hn⟩

end FareyProfile
#print axioms FareyProfile.blocker
#print axioms FareyProfile.single_prime_iff
#print axioms FareyProfile.negative_factor_iff
#print axioms FareyProfile.distances_flip

