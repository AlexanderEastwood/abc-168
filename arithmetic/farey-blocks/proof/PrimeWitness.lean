import ScoreApproach

noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

open Filter Topology

theorem prescribed_reversal {p : ℕ} (hp : p.Prime) (hl : 19 ≤ p) (B : ℕ) :
    ∃ S : ℕ, (∀ q ∈ S.primeFactors, max B p < q) ∧ regularSwap S ∧ regularSwap (p*S) ∧
      0 < swapGap S ∧ swapGap (p*S) < 0 := by
  obtain ⟨z,low,high,upper,neg⟩ := prime_target hp hl
  obtain ⟨ε,he,hneg⟩ := folded_negative hl upper neg
  let b := baseWeight (1/(p:ℝ))
  have hb : 0 < b := lt_of_lt_of_le (by norm_num) (power_bounds (show 2 < p by omega)).2.2.2
  have hb' : b ≤ 1 := by
    have hr := (power_bounds (show 2 < p by omega)).1
    have hr' := (power_bounds (show 2 < p by omega)).2.1
    unfold b baseWeight
    exact (mul_le_of_le_one_left (by linarith) (sub_le_self _ (sq_nonneg _))).trans
      (sub_le_self _ hr.le)
  have hz : 0 < z := pos_of_mul_pos_left (lt_trans (by norm_num) low) hb.le
  have hzl : 19/2 < z := low.trans_le (mul_le_of_le_one_right hz.le hb')
  have hm : Tendsto (fun y : ℝ => y/b) (𝓝 (z*b)) (𝓝 z) := by
    simpa only [id_eq,mul_div_cancel_right₀ _ hb.ne'] using
      ((tendsto_id (α:=ℝ) (x:=𝓝 (z*b))).div_const b)
  have hfull : ∀ᶠ y in 𝓝 (z*b), 19/2 < y/b ∧ y/b < 12 ∧
      ∀ T : ℕ, ∀ [NeZero T], Odd T → (∀ q ∈ T.primeFactors, 5 ≤ q) → beta T < ε →
        signAvg T (foldPrime p (swapKernel (y/b))) < 0 :=
    hm.eventually ((eventually_gt_nhds hzl).and ((eventually_lt_nhds upper).and hneg))
  obtain ⟨S,hs,hos,hss,ps,ls,us,bs,lg,ug,hg⟩ :=
    score_approach (max B p) low he hfull
  have hps (q : ℕ) (h : q ∈ S.primeFactors) : p < q := (le_max_right _ _).trans_lt (ps q h)
  have hS (q : ℕ) (h : q ∈ S.primeFactors) : 11 < q := lt_trans (by omega) (hps q h)
  obtain ⟨hc,htail,hscore⟩ := prime_shift hp (by omega) hs hps
  have hu : swapScore S < swapRoot := us.trans high
  have hu' : swapScore S < 12 := hu.trans (by norm_num [swapRoot])
  have ht : 0 < p*S := Nat.mul_pos hp.pos hs
  have hot := (hp.odd_of_ne_two (by omega)).mul hos
  have hst := (Nat.squarefree_mul hc).mpr ⟨hp.squarefree,hss⟩
  have hlt : 19/2 < swapScore (p*S) := hscore.symm ▸ lg
  have hut : swapScore (p*S) < 12 := hscore.symm ▸ ug
  let : NeZero S := ⟨hs.ne'⟩
  refine ⟨S,ps,⟨hs,hos,hss,hS,ls,hu',swap_safe hs hss hS ls hu'⟩,
    ⟨ht,hot,hst,htail,hlt,hut,swap_safe ht hst htail hlt hut⟩,before_sign hs hos hS ls hu,
    subsequent_sign hp (by omega) hos hps hut ?_⟩
  rw [hscore]
  exact hg S hos (fun q h => by have := hS q h; omega) bs

end FareyProfile
#print axioms FareyProfile.prescribed_reversal

