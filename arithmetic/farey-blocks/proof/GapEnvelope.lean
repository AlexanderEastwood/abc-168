import GapBase

/-! Running supremum on a multiplier interval. If every reachable multiplier
    after the first nontrivial shift lies on the increasing branch above
    the initial value, the envelope preserves the exact folded mean. -/
noncomputable section
namespace FareyProfile.Seed

def env (f : ℝ → ℝ) (v : ℝ) := sSup (f '' Set.Icc 1 v)

theorem to_env {f : ℝ → ℝ} (hf : ContinuousOn f (Set.Ici 1)) :
    ∀ u v : ℝ, 1 ≤ u → u ≤ v → f u ≤ env f v := by
  intro u v hu huv
  have hc : ContinuousOn f (Set.Icc 1 v) := hf.mono Set.Icc_subset_Ici_self
  exact le_csSup (isCompact_Icc.image_of_continuousOn hc).bddAbove ⟨u,⟨hu,huv⟩,rfl⟩

private theorem env_eq {f : ℝ → ℝ} {a b d t : ℝ}
    (ha : 1 ≤ a) (hab : a ≤ b) (hbd : b ≤ d)
    (hdec : AntitoneOn f (Set.Icc 1 a)) (hinc : MonotoneOn f (Set.Icc a d))
    (hval : f 1 ≤ f b) (ht : 1 ≤ t) (htd : t ≤ d) (hside : t = 1 ∨ b ≤ t) :
    env f t = f t := by
  apply IsGreatest.csSup_eq
  refine ⟨⟨t,⟨ht,le_rfl⟩,rfl⟩,?_⟩
  rintro _ ⟨s,⟨hs,hst⟩,rfl⟩
  rcases hside with rfl | hbt
  · rw [le_antisymm hst hs]
  rcases le_total s a with hsa | has
  · exact (hdec ⟨le_rfl,ha⟩ ⟨hs,hsa⟩ hs).trans
      (hval.trans (hinc ⟨hab,hbd⟩ ⟨hab.trans hbt,htd⟩ hbt))
  exact hinc ⟨has,hst.trans htd⟩ ⟨hab.trans hbt,htd⟩ hst

private theorem mean_env_aux {f : ℝ → ℝ} {l : List ℕ} (hv : Valid l)
    {a b d : ℝ} (ha : 1 ≤ a) (hab : a ≤ b) (hbd : b ≤ d)
    (hdec : AntitoneOn f (Set.Icc 1 a)) (hinc : MonotoneOn f (Set.Icc a d))
    (hval : f 1 ≤ f b) (hmin : ∀ p ∈ l, b ≤ flatRatio p)
    {t : ℝ} (ht : 1 ≤ t) (hside : t = 1 ∨ b ≤ t)
    (hmax : t * (l.map flatRatio).prod ≤ d) : mean (env f) l t = mean f l t := by
  induction l generalizing t with
  | nil =>
    exact env_eq ha hab hbd hdec hinc hval ht (by simpa using hmax) hside
  | cons p ps ih =>
    have h₁ := (hv.pr p List.mem_cons_self).2
    have hp := (sparse_weights (p := p) (by omega)).2.2
    have hb := hmin p List.mem_cons_self
    have hm (q : ℕ) (hq : q ∈ ps) := hmin q (List.mem_cons_of_mem _ hq)
    have hu : 1 ≤ t * flatRatio p := one_le_mul_of_one_le_of_one_le ht hp
    have hs : b ≤ t * flatRatio p := hb.trans (le_mul_of_one_le_left
      (zero_le_one.trans hp) ht)
    simp only [List.map_cons, List.prod_cons, ← mul_assoc] at hmax
    have htail : 0 ≤ (ps.map flatRatio).prod := by
      apply List.prod_nonneg
      intro r hr
      obtain ⟨q,hq,rfl⟩ := List.mem_map.mp hr
      exact zero_le_one.trans (ha.trans (hab.trans (hm q hq)))
    have hlo : t * (ps.map flatRatio).prod ≤ d :=
      (mul_le_mul_of_nonneg_right (le_mul_of_one_le_right (zero_le_one.trans ht) hp)
        htail).trans hmax
    rw [mean,mean,ih hv.tail hm ht hside hlo,ih hv.tail hm hu (Or.inr hs) hmax]

theorem mean_env {f : ℝ → ℝ} {l : List ℕ} (hv : Valid l)
    {a b d : ℝ} (ha : 1 ≤ a) (hab : a ≤ b) (hbd : b ≤ d)
    (hdec : AntitoneOn f (Set.Icc 1 a)) (hinc : MonotoneOn f (Set.Icc a d))
    (hval : f 1 ≤ f b) (hmin : ∀ p ∈ l, b ≤ flatRatio p)
    (hmax : (l.map flatRatio).prod ≤ d) : mean (env f) l 1 = mean f l 1 :=
  mean_env_aux hv ha hab hbd hdec hinc hval hmin le_rfl (Or.inl rfl) (by simpa using hmax)

end FareyProfile.Seed

#print axioms FareyProfile.Seed.to_env
#print axioms FareyProfile.Seed.mean_env
