import SingleSign
import CrossFloor

/-!
Fix a block R. Multiplying by a disjoint squarefree tail S raises the score
by division by its density floor. A first crossing in the reciprocal
interval gives a score strictly below the target, with enough room to keep
the score before adjoining R in the legal window whenever possible.
-/
noncomputable section
namespace FareyProfile
open Finset

theorem block_score {R S : ℕ} (hr : 0 < R) (hs : 0 < S)
    (pr : ∀ q ∈ R.primeFactors, 11 < q) (ps : ∀ q ∈ S.primeFactors, 11 < q)
    (hc : R.Coprime S) :
    (∀ q ∈ (R*S).primeFactors, 11 < q) ∧
      swapScore (R*S) = swapScore R / floorDensity S ∧
      swapScore S = floorDensity R * swapScore (R*S) := by
  have pt (q : ℕ) (h : q ∈ (R*S).primeFactors) : 11 < q := by
    rw [Nat.primeFactors_mul hr.ne' hs.ne'] at h
    exact (mem_union.mp h).elim (pr q) (ps q)
  have hd := (Nat.disjoint_primeFactors hr.ne' hs.ne').mpr hc
  have he : floorDensity (R*S) = floorDensity R * floorDensity S := by
    rw [floorDensity,Nat.primeFactors_mul hr.ne' hs.ne',prod_union hd]
    rfl
  have ht := Nat.mul_pos hr hs
  refine ⟨pt,?_,?_⟩
  · rw [swapScore,swapScore,swap_floor ht pt,swap_floor hr pr,he,div_div,
      ← mul_assoc _ (floorDensity R) (floorDensity S)]
  · have h : swapScore (R*S) = swapScore S / floorDensity R := by
      rw [swapScore,swapScore,swap_floor ht pt,swap_floor hs ps,he,div_div,
        mul_comm (floorDensity R) (floorDensity S),← mul_assoc _ (floorDensity S) (floorDensity R)]
    rw [h,mul_div_cancel₀ _ (floor_bounds R).1.ne']

theorem block_approach {R : ℕ} (hr : 0 < R) (hor : Odd R) (sr : Squarefree R)
    (pr : ∀ q ∈ R.primeFactors, 11 < q) (B : ℕ) {z δ : ℝ} (hz : swapScore R < z)
    (hl : 19/2 < z) (hu : z < 12) (hd : 0 < δ) :
    ∃ S : ℕ, 0 < S ∧ Odd S ∧ Squarefree S ∧ (∀ q ∈ S.primeFactors, max B 11 < q) ∧
      beta S < δ ∧ R.Coprime S ∧ regularSwap (R*S) ∧ |swapScore (R*S)-z| < δ ∧
      swapScore (R*S) < z ∧ swapScore S = floorDensity R * swapScore (R*S) ∧
      (19/2 < floorDensity R * z → regularSwap S) := by
  have hf := (floor_bounds R).1
  let g := if 19/2 < floorDensity R * z then 19/2 / floorDensity R else 19/2
  have hg : g < z := by
    unfold g
    split
    · rwa [div_lt_iff₀ hf,mul_comm z]
    · exact hl
  obtain ⟨l,hll,hlu⟩ := exists_between
    (max_lt (max_lt hz hl) (max_lt (sub_lt_self z hd) hg))
  obtain ⟨⟨hrl,hwl⟩,hdl,hgl⟩ := And.imp max_lt_iff.mp max_lt_iff.mp (max_lt_iff.mp hll)
  have h0 : 0 < swapScore R := div_pos (by norm_num) (floor_bounds _).1
  have hl0 := h0.trans hrl
  have hz0 := hl0.trans hlu
  obtain ⟨S,hs,hos,ss,ps,hlo,hhi,hb⟩ := first_crossing_squarefree
    (div_pos h0 hz0) (div_lt_div_of_pos_left h0 hl0 hlu) ((div_lt_one hl0).mpr hrl)
    hd (max (max B 11) R)
  have hps (q : ℕ) (h : q ∈ S.primeFactors) : max B 11 < q :=
    (le_max_left _ _).trans_lt (ps q h)
  have hqs (q : ℕ) (h : q ∈ S.primeFactors) : 11 < q :=
    (le_max_right _ _).trans_lt (hps q h)
  have hc : R.Coprime S := by
    apply (Nat.disjoint_primeFactors hr.ne' hs.ne').mp
    apply disjoint_left.mpr
    intro q hqr hq
    have hle := Nat.le_of_dvd hr (Nat.dvd_of_mem_primeFactors hqr)
    exact (ps q hq).not_ge (hle.trans (le_max_right _ _))
  obtain ⟨pt,hscore,hpre⟩ := block_score hr hs pr hqs hc
  have fs := (floor_bounds S).1
  have htlo : l < swapScore (R*S) := by
    rw [hscore,lt_div_iff₀ fs,mul_comm l]
    exact (lt_div_iff₀ hl0).mp hhi
  have hthi : swapScore (R*S) < z := by
    rw [hscore,div_lt_iff₀ fs,mul_comm z]
    exact (div_lt_iff₀ hz0).mp hlo
  have ht := Nat.mul_pos hr hs
  have st := (Nat.squarefree_mul hc).mpr ⟨sr,ss⟩
  have lt := hwl.trans htlo
  have ut := hthi.trans hu
  refine ⟨S,hs,hos,ss,hps,hb,hc,⟨ht,hor.mul hos,st,pt,lt,ut,swap_safe ht st pt lt ut⟩,
    ?_,hthi,hpre,?_⟩
  · rw [abs_lt]
    constructor <;> linarith only [hdl,htlo,hthi,hd]
  · intro hw
    have ls : 19/2 < swapScore S := by
      rw [hpre,mul_comm,← div_lt_iff₀ hf]
      rw [show g = 19/2 / floorDensity R by simp only [g, hw, ↓reduceIte]] at hgl
      exact hgl.trans htlo
    have huR : floorDensity R ≤ 1 := by
      have ha : 0 ≤ alpha R := sum_nonneg (fun _ _ => by positivity)
      exact (floor_bounds R).2.trans (Real.exp_le_one_iff.mpr (neg_nonpos.mpr ha))
    have us : swapScore S < 12 := by
      rw [hpre]
      exact (mul_le_of_le_one_left (hl0.trans htlo).le huR).trans_lt ut
    exact ⟨hs,hos,ss,hqs,ls,us,swap_safe hs ss hqs ls us⟩

end FareyProfile
#print axioms FareyProfile.block_score
#print axioms FareyProfile.block_approach
