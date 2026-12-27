import SeedSlope
import SeedList

/-! The finite and extended seed certificates give actual arithmetic
obstructions. A separate existence statement ensures that each full
block admits a tail in the window, with both gaps strictly positive. -/
noncomputable section
namespace FareyProfile.Seed

def Obstruction (n : ℕ) : Prop :=
  ∃ R : ℕ, R.primeFactors.card = n ∧ 1 < R ∧ Odd R ∧ Squarefree R ∧ 23 ∣ R ∧ 29 ∣ R ∧
    (∀ q ∈ R.primeFactors, 11 < q) ∧ 19/24 < floorDensity R ∧
    ∀ B : ℕ, (∀ S, admissibleTail R S B → 0 < swapGap (R*S)) ∧
      ∀ D : ℕ, 1 < D → D ∣ R → D ≠ R → blockReversal D B

private theorem lower_positive {R : ℕ} [NeZero R] (ho : Odd R)
    (pr : ∀ q ∈ R.primeFactors, 11 < q) {z : ℝ}
    (hl : 19/2 < z) (hu : z < swapRoot) : 0 < blockKernel R z 1 1 := by
  simp only [blockKernel,mul_one]
  have h5 (p : ℕ) (hp : p ∈ R.primeFactors) : 5 ≤ p := by have := pr p hp; omega
  apply sign_strict ho h5 _ (kernel_zero (hu.le.trans (by norm_num [swapRoot])))
  · intro t ht
    rw [kernel_diag,sub_nonneg]
    exact swap_arm_nonneg ht (hu.le.trans (le_mul_of_one_le_right (by norm_num [swapRoot]) ht))
  rw [kernel_diag,sub_pos]
  exact swap_arm_before le_rfl (by simpa using hl) (by simpa using hu)

theorem from_ready {l : List ℕ}
    (h : Valid l ∧ 23 ∈ l ∧ 29 ∈ l ∧ 19/24 < floorDensity l.prod ∧
      (827:ℝ)/1000 ≤ (∏ p ∈ l.prod.primeFactors, (1-1/(p:ℝ))) ∧
      0 < H l.prod 12 ∧ ∀ p ∈ l, H (l.erase p).prod 12 < 0) :
    Obstruction l.length := by
  obtain ⟨hv,h23,h29,hf,hw,h12,hd⟩ := h
  let : NeZero l.prod := ⟨hv.ne⟩
  have hc := And.intro (List.dvd_prod h23) (List.dvd_prod h29)
  have hr : 1 < l.prod := lt_of_lt_of_le (by decide : 1 < 23)
    (Nat.le_of_dvd (NeZero.pos _) hc.1)
  have pr (q : ℕ) (hq : q ∈ l.prod.primeFactors) : 11 < q := by
    rw [hv.factors] at hq
    exact (hv.pr q (List.mem_toFinset.mp hq)).2
  have hpos (z : ℝ) (hl : 19/2 < z) (hu : z < 12) : 0 < blockKernel l.prod z 1 1 := by
    rcases lt_or_ge z swapRoot with hz|hz
    · exact lower_positive hv.odd pr hl hz
    rw [H_eq] at h12
    exact h12.trans_le (seed_slopes hv.odd hv.sq pr hc hw hz hu.le le_rfl)
  have hdel (p m : ℕ) [NeZero m] (hp : p.Prime) (he : l.prod = p*m) :
      blockKernel m 12 1 1 < 0 := by
    have hdv : p ∣ l.prod := ⟨m,he⟩
    have hmem := Nat.mem_primeFactors.mpr ⟨hp,hdv,hv.ne⟩
    rw [hv.factors] at hmem
    have hl := List.mem_toFinset.mp hmem
    have hm : (l.erase p).prod = m := Nat.eq_of_mul_eq_mul_left hp.pos
      ((List.prod_erase hl).trans he)
    have hneg := hd p hl
    rwa [hm,H_eq] at hneg
  refine ⟨l.prod,by rw [hv.factors,List.toFinset_card_of_nodup hv.nd],
    hr,hv.odd,hv.sq,hc.1,hc.2,pr,hf,?_⟩
  exact fun B => (minimal_by_deletions hr hv.odd hv.sq pr hf hpos hdel B).2

/-- For every cutoff, the same full block has an admissible extension
with both the initial and final pairs regular and strictly ordered. -/
theorem Obstruction.nonvacuous {n : ℕ} (h : Obstruction n) :
    ∃ R : ℕ, R.primeFactors.card = n ∧ 1 < R ∧ Odd R ∧ Squarefree R ∧ 23 ∣ R ∧ 29 ∣ R ∧
      (∀ q ∈ R.primeFactors, 11 < q) ∧ 19/24 < floorDensity R ∧
      ∀ B : ℕ, (∀ S, admissibleTail R S B → 0 < swapGap (R*S)) ∧
        (∀ D : ℕ, 1 < D → D ∣ R → D ≠ R → blockReversal D B) ∧
        ∃ S, admissibleTail R S B ∧ regularSwap S ∧ 0 < swapGap S ∧ 0 < swapGap (R*S) := by
  obtain ⟨R,hc,hr,ho,sr,h23,h29,pr,hf,hd⟩ := h
  let : NeZero R := ⟨by omega⟩
  refine ⟨R,hc,hr,ho,sr,h23,h29,pr,hf,?_⟩
  intro B
  refine ⟨(hd B).1,(hd B).2,?_⟩
  have hmid : 19/2 < min (12*floorDensity R) swapRoot :=
    lt_min (by linarith only [hf]) (by norm_num [swapRoot])
  obtain ⟨w,hw,hw'⟩ := exists_between hmid
  have f := (floor_bounds R).1
  have hpre : 19/2 < floorDensity R*(w/floorDensity R) := by
    rwa [mul_div_cancel₀ _ f.ne']
  have hhi := (div_lt_iff₀ f).mpr (lt_min_iff.mp hw').1
  obtain ⟨S,hs,_,_,_,haux⟩ := block_dense ho sr pr B
    (block_feasible pr hpre (block_floor_lt hr).le) hhi zero_lt_one
  obtain ⟨hreg,hgap⟩ := haux hpre
  refine ⟨S,hs,hreg,hgap ?_,(hd B).1 S hs⟩
  rw [mul_div_cancel₀ _ f.ne']
  exact (lt_min_iff.mp hw').2.le

end FareyProfile.Seed
#print axioms FareyProfile.Seed.from_ready
#print axioms FareyProfile.Seed.Obstruction.nonvacuous
