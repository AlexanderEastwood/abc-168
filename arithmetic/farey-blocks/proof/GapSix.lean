import BlockClassification

/-! The concrete six-prime witness, retaining the product in the
conclusion. Its proper divisors pass the five-divisor test. -/
noncomputable section
namespace FareyProfile.Seed

private theorem lower_six {R : ℕ} [NeZero R] (ho : Odd R)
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

private theorem strict_six {R : ℕ} [NeZero R] (hr : 1 < R) (ho : Odd R)
    (sr : Squarefree R) (pr : ∀ q ∈ R.primeFactors, 11 < q)
    (hf : 19/24 < floorDensity R)
    (hs : ∀ B S : ℕ, admissibleTail R S B → 0 < swapGap (R*S))
    (hd : ∀ B D : ℕ, 1 < D → D ∣ R → D ≠ R → blockReversal D B) : Strong R := by
  constructor
  · intro B
    refine ⟨hr,sr,pr,?_,hd B⟩
    rintro ⟨S,h,_,_,hn⟩
    exact hn.not_ge (hs B S h).le
  intro B
  refine ⟨fun S h => hs B S (allowed_iff.mp h).1,?_⟩
  have hmid : 19/2 < min (12*floorDensity R) swapRoot :=
    lt_min (by linarith only [hf]) (by norm_num [swapRoot])
  obtain ⟨w,hw,hw'⟩ := exists_between hmid
  have f := (floor_bounds R).1
  have hpre : 19/2 < floorDensity R*(w/floorDensity R) := by
    rwa [mul_div_cancel₀ _ f.ne']
  have hhi := (div_lt_iff₀ f).mpr (lt_min_iff.mp hw').1
  obtain ⟨S,hS,_,_,_,haux⟩ := block_dense ho sr pr B
    (block_feasible pr hpre (block_floor_lt hr).le) hhi zero_lt_one
  obtain ⟨hreg,hgap⟩ := haux hpre
  refine ⟨S,allowed_iff.mpr ⟨hS,hreg⟩,hgap ?_,hs B S hS⟩
  rw [mul_div_cancel₀ _ f.ne']
  exact (lt_min_iff.mp hw').2.le

private theorem six_positive {l : List ℕ} (hv : Valid l) (h23 : 23 ∈ l) (h29 : 29 ∈ l)
    (hw : (827:ℝ)/1000 ≤ (∏ p ∈ l.prod.primeFactors, (1-1/(p:ℝ))))
    (h12 : 0 < H l.prod 12) (hf : 19/24 < floorDensity l.prod)
    (hfree : Free l.prod) (hlen : l.length = 6) : Strong l.prod := by
  let : NeZero l.prod := ⟨hv.ne⟩
  have hc := And.intro (List.dvd_prod h23) (List.dvd_prod h29)
  have hr : 1 < l.prod := lt_of_lt_of_le (by decide : 1 < 23)
    (Nat.le_of_dvd (NeZero.pos _) hc.1)
  have pr (q : ℕ) (hq : q ∈ l.prod.primeFactors) : 11 < q := by
    rw [hv.factors] at hq
    exact (hv.pr q (List.mem_toFinset.mp hq)).2
  have hpos (z : ℝ) (hl : 19/2 < z) (hu : z < 12) : 0 < blockKernel l.prod z 1 1 := by
    rcases lt_or_ge z swapRoot with hz|hz
    · exact lower_six hv.odd pr hl hz
    rw [H_eq] at h12
    exact h12.trans_le (seed_slopes hv.odd hv.sq pr hc hw hz hu.le le_rfl)

  refine strict_six hr hv.odd hv.sq pr hf (fun _ _ h => positive_forced hv.odd h hpos) ?_
  intro B D hD hd hne
  have hsm := Nat.primeFactors_mono hd hv.ne
  have hlt : D.primeFactors ⊂ l.prod.primeFactors := by
    refine ⟨hsm,fun h => hne ?_⟩
    have he := Finset.Subset.antisymm hsm h
    have h' := Nat.prod_primeFactors_of_squarefree (hv.sq.squarefree_of_dvd hd)
    rw [he,Nat.prod_primeFactors_of_squarefree hv.sq] at h'
    exact h'.symm
  have hu := Finset.card_lt_card hlt
  rw [hv.factors,List.toFinset_card_of_nodup hv.nd,hlen] at hu
  apply (reversal_through_five hD (hv.sq.squarefree_of_dvd hd)
    (fun p hp => pr p (hsm hp)) (by omega) B).mpr
  obtain ⟨a,b,c,d,e⟩ := hfree
  exact ⟨fun h => a (dvd_trans h hd),fun h => b (dvd_trans h hd),
    fun h => c (dvd_trans h hd),fun h => d (dvd_trans h hd),fun h => e (dvd_trans h hd)⟩

private theorem six_list {l : List ℕ} (hv : Valid l)
    (hb : 23 ∈ l ∧ 29 ∈ l)
    (hw : (827:ℝ)/1000 ≤ (l.map fun p : ℕ => 1-1/(p:ℝ)).prod)
    (h12 : (let v := evaluate l 1 1; v.ok && decide (v.b+12*v.c < v.a+12*v.d)) = true)
    (hf : 19/24 < (l.map fun p : ℕ => baseWeight (1/(p:ℝ))).prod)
    (he : l.prod = 23*29*31*37*41*43) (hlen : l.length = 6) :
    Strong (23*29*31*37*41*43) := by
  rw [← he]
  refine six_positive hv hb.1 hb.2 ?_ (pos_pass _ hv h12) ?_ ?_ hlen
  · rwa [hv.factors,List.prod_toFinset _ hv.nd]
  · rwa [floorDensity,hv.factors,List.prod_toFinset _ hv.nd]
  rw [he]
  norm_num [Free]

theorem explicit_six : Strong (23*29*31*37*41*43) :=
  six_list (l:=[23,29,31,37,41,43]) ⟨by decide +kernel,by norm_num⟩
    (by decide +kernel) (by norm_num) (by decide +kernel)
    (by norm_num [baseWeight]) (by norm_num) rfl

theorem incompatible_starts (B : ℕ) :
    ¬ ∃ S : ℕ, Allowed 29 S B ∧ swapGap (29*S) < 0 ∧ Allowed (23*29) S B := by
  rintro ⟨S,h,hn,h'⟩
  have hh := band_iff.mp h'.2.1
  rw [mul_assoc] at hh
  exact hn.not_ge (nested_23 (band_iff.mp h.2.1) hh).le

end FareyProfile.Seed
#print axioms FareyProfile.Seed.explicit_six
#print axioms FareyProfile.Seed.incompatible_starts
