import Combine
import LocalRank

/-!
# Side 24 at lag one

The two local even ranks are 15 and 4. The simultaneous sign quotient
also retains (33 - 15) * (8 - 4) = 72 odd-odd dimensions. The total
energy rank is 12 * 4 + 15 * 4 + 72 - 3 * 4 = 168.
-/
namespace CR
open Finset

theorem profile8 : profile (1 : ZMod 8) = ⟨12,33,3,15⟩ := by
  have hp : Nat.Prime 2 := by decide
  have hn : 0 < 3 := by decide
  have hg : (2^3).gcd (1 : ZMod (2^3)).val = 2^0 := by decide
  have hz := local_zero hp hn
  have hb := local_raw hp hn hn 1 hg
  have hc := local_center hp hn hn 1 hg
  have hs := local_signed hp hn hn 1 hg
  have ints : Icc (0+1) 3 = ({1,2,3}:Finset ℕ) := by decide
  rw [ints] at hb hs
  norm_num [signed,count,size,show Nat.totient 8 = 4 by decide] at hz hb hc hs
  have he : ((symBank (1 : ZMod 8)).rank : ℝ) = 15 := by
    linear_combination (hs + hb) / 2
  unfold profile
  congr 1
  · exact_mod_cast hz
  · exact_mod_cast hb
  · exact_mod_cast hc
  · exact_mod_cast he

theorem profile3 : profile (1 : ZMod 3) = ⟨4,8,4,4⟩ := by
  have hp : Nat.Prime 3 := by decide
  have hn : 0 < 1 := by decide
  have hg : (3^1).gcd (1 : ZMod (3^1)).val = 3^0 := by decide
  have hz := local_zero hp hn
  have hb := local_raw hp hn hn 1 hg
  have hc := local_center hp hn hn 1 hg
  have hs := local_signed hp hn hn 1 hg
  norm_num [signed,count,size,show Nat.totient 3 = 2 by decide] at hz hb hc hs
  have he : ((symBank (1 : ZMod 3)).rank : ℝ) = 4 := by
    linear_combination (hs + hb) / 2
  unfold profile
  congr 1
  · exact_mod_cast hz
  · exact_mod_cast hb
  · exact_mod_cast hc
  · exact_mod_cast he

/-- All four linear-decoding minima on the 24 by 24 periodic grid. -/
theorem example24 : AllMinima (1 : ZMod 24) 168 := by
  have t := composite_minimum (by decide : Nat.Coprime 8 3)
    (h := (1 : ZMod (8*3))) (by decide)
  rw [map_one,Prod.fst_one,Prod.snd_one,profile8,profile3] at t
  exact t

end CR

#print axioms CR.example24
