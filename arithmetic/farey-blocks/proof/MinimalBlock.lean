import BlockInheritance
import PairBarrier

/-! Certify minimality from the profile of the block and the right
endpoints of its single-prime deletions. No universal shape assumption. -/
noncomputable section
namespace FareyProfile

theorem divisor_floor {R M : ℕ} [NeZero R] (sr : Squarefree R) (hv : M ∣ R) :
    floorDensity R ≤ floorDensity M := by
  obtain ⟨K,rfl⟩ := hv
  have h : 0 < M*K := NeZero.pos _
  have hm := Nat.pos_of_dvd_of_pos (dvd_mul_right M K) h
  have hk := Nat.pos_of_dvd_of_pos (dvd_mul_left K M) h
  let : NeZero M := ⟨hm.ne'⟩
  let : NeZero K := ⟨hk.ne'⟩
  rw [block_floor (Nat.coprime_of_squarefree_mul sr)]
  apply mul_le_of_le_one_right (floor_bounds M).1.le
  by_cases he : K = 1
  · simp [he,floorDensity]
  exact (block_floor_lt (R:=K) (by omega)).le

theorem deletion_cover {D R : ℕ} [NeZero R] (hd : D ∣ R) (hne : D ≠ R) :
    ∃ p M : ℕ, p.Prime ∧ R = p*M ∧ D ∣ M := by
  obtain ⟨E,rfl⟩ := hd
  have he : E ≠ 1 := fun he => hne (by rw [he,mul_one])
  obtain ⟨p,hp,F,hf⟩ := Nat.exists_prime_and_dvd he
  refine ⟨p,D*F,hp,?_,dvd_mul_right _ _⟩
  rw [hf]
  ring

/-- For every nonempty proper subblock one can force a reversal,
while the full block forces the original strict order on every extension.
The auxiliary prime factors are allowed to depend on the subblock. -/
theorem minimal_by_deletions {R : ℕ} [NeZero R] (hr : 1 < R) (hor : Odd R)
    (sr : Squarefree R) (pr : ∀ p ∈ R.primeFactors, 11 < p)
    (hw : 19/24 < floorDensity R)
    (hpos : ∀ z : ℝ, 19/2 < z → z < 12 → 0 < blockKernel R z 1 1)
    (hdel : ∀ p M : ℕ, ∀ [NeZero M], p.Prime → R = p*M → blockKernel M 12 1 1 < 0)
    (B : ℕ) :
    1 < R ∧ (∀ S, admissibleTail R S B → 0 < swapGap (R*S)) ∧
      (∀ D : ℕ, 1 < D → D ∣ R → D ≠ R → blockReversal D B) := by
  refine ⟨hr,fun _ hs => positive_forced hor hs hpos,?_⟩
  intro D hd hv hne
  obtain ⟨p,M,hp,hm,hdm⟩ := deletion_cover hv hne
  have hmr : M ∣ R := hm.symm ▸ dvd_mul_left M p
  let : NeZero M := ⟨(Nat.pos_of_dvd_of_pos hmr (NeZero.pos R)).ne'⟩
  exact every_subblock (hor.of_dvd_nat hmr) (sr.squarefree_of_dvd hmr)
    (fun r h => pr r (Nat.primeFactors_mono hmr (NeZero.ne R) h)) hd hdm
    (hw.trans_le (divisor_floor sr hmr)) (hdel p M hp hm) B

end FareyProfile
#print axioms FareyProfile.divisor_floor
#print axioms FareyProfile.deletion_cover
#print axioms FareyProfile.minimal_by_deletions
