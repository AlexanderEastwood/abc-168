import GapKinds

/-!
The all-sizes construction gives positivity for every admissible tail.
The initial density floor puts the entire open interval in reach, so a
negative profile value there would contradict that positivity.
-/
noncomputable section
namespace FareyProfile.Seed

theorem large_sign
    (transfer : ∀ {R B : ℕ}, 1 < R → Squarefree R →
      (∀ p ∈ R.primeFactors, 11 < p) → blockReversal R B → ¬ SignBlock R)
    (n : ℕ) (hn : 6 ≤ n) :
    ∃ R : ℕ, R.primeFactors.card = n ∧ Strong R ∧ MinimalSign R := by
  obtain ⟨R,hcard,hr,ho,sr,_,_,pr,hf,hd⟩ := (all_sizes n hn).nonvacuous
  let : NeZero R := ⟨by omega⟩
  have hstart : blockStart R = 19/2 := by
    apply max_eq_right
    apply le_of_mul_le_mul_left _ (floor_bounds R).1
    rw [score_const pr]
    linarith only [hf]
  have hsign : SignBlock R := by
    intro z hl hu
    rw [H_eq]
    by_contra! hz
    obtain ⟨S,hs,hneg⟩ := (negative_block_iff ho sr pr 0).mpr
      ⟨z,hstart.trans_lt hl,hu,hz⟩
    exact hneg.not_ge ((hd 0).1 S hs).le
  refine ⟨R,hcard,⟨?_,?_⟩,hr,sr,pr,hsign,?_⟩
  · intro B
    refine ⟨hr,sr,pr,?_,(hd B).2.1⟩
    rintro ⟨S,hs,_,_,hneg⟩
    exact hneg.not_ge ((hd B).1 S hs).le
  · intro B
    obtain ⟨hpos,_,S,hs,hreg,h₁,h₂⟩ := hd B
    exact ⟨fun T ht => hpos T (allowed_iff.mp ht).1,
      S,allowed_iff.mpr ⟨hs,hreg⟩,h₁,h₂⟩
  intro D hD hv hne
  exact transfer hD (sr.squarefree_of_dvd hv)
    (fun p hp => pr p (Nat.primeFactors_mono hv (NeZero.ne R) hp))
    ((hd 0).2.1 D hD hv hne)

end FareyProfile.Seed
#print axioms FareyProfile.Seed.large_sign
