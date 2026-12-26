import Fourth

/-!
# Chinese remaindering of Farey vertices

A global vertex has two canonical local vertices and one relative sign.
The inverse first glues the first vertex and the signed second vertex,
then chooses the canonical global sign. Determinants in the two components
must have the same sign after this correction.
-/
namespace FareyMoment
open scoped Fin.CommRing
variable {l m n : ℕ} [NeZero l] [NeZero m] [NeZero n]

def finCRT (c : l.Coprime m) : Fin (l*m) ≃+* Fin l × Fin m :=
  ((ZMod.finEquiv _).trans (ZMod.chineseRemainder c)).trans
    (RingEquiv.prodCongr (ZMod.finEquiv l).symm (ZMod.finEquiv m).symm)

def pairCRT (c : l.Coprime m) : Pair (l*m) ≃ Pair l × Pair m :=
  let e := (finCRT c).toEquiv
  (Equiv.prodCongr e e).trans (Equiv.prodProdProdComm _ _ _ _)

theorem pairCRT_neg (c : l.Coprime m) (v : Pair (l*m)) :
    pairCRT c (-v) = -pairCRT c v := by
  change (((finCRT c (-v.1)).1,(finCRT c (-v.2)).1),
    ((finCRT c (-v.1)).2,(finCRT c (-v.2)).2)) = _
  rw [map_neg,map_neg]
  rfl

theorem detCRT (c : l.Coprime m) (v w : Pair (l*m)) :
    finCRT c (det v w) =
      (det (pairCRT c v).1 (pairCRT c w).1,det (pairCRT c v).2 (pairCRT c w).2) := by
  unfold det
  rw [map_sub,map_mul,map_mul]
  rfl

theorem unimodCRT (c : l.Coprime m) (v : Pair (l*m)) :
    Unimod v ↔ Unimod (pairCRT c v).1 ∧ Unimod (pairCRT c v).2 := by
  constructor
  · rintro ⟨w,hw⟩
    have e := detCRT c v w
    rw [hw,map_one] at e
    exact ⟨⟨(pairCRT c w).1,congrArg Prod.fst e.symm⟩,
      ⟨(pairCRT c w).2,congrArg Prod.snd e.symm⟩⟩
  · rintro ⟨⟨w,hw⟩,⟨z,hz⟩⟩
    refine ⟨(pairCRT c).symm (w,z),(finCRT c).injective ?_⟩
    rw [detCRT,Equiv.apply_symm_apply,map_one]
    exact Prod.ext hw hz

theorem finCRT_sign_ne (hn : 2 < n) : (1 : Fin n) ≠ -1 := by
  intro e
  have h : ((2:ℕ):Fin n) = 0 := by
    rw [Nat.cast_ofNat,← one_add_one_eq_two]
    exact eq_neg_iff_add_eq_zero.mp e
  exact hn.not_ge (Nat.le_of_dvd (by decide) (Fin.natCast_eq_zero.mp h))

theorem vertex_sign_ne (hn : 2 < n) (x : Vertex n) : x.val ≠ -x.val := by
  intro e
  obtain ⟨y,hy⟩ := ((canon_iff _).mp x.property).1
  have hd : det (-x.val) y = -det x.val y := by
    simp only [det,Prod.fst_neg,Prod.snd_neg]
    ring
  have hk : det x.val y = -det x.val y :=
    (congrArg (fun t => det t y) e).trans hd
  rw [hy] at hk
  exact finCRT_sign_ne hn hk

namespace CRT

abbrev Label (l m : ℕ) [NeZero l] [NeZero m] := (Vertex l × Vertex m) × Bool

def twist (b : Bool) (x : Pair n) : Pair n := if b then x else -x

def labelPair (x : Label l m) : Pair l × Pair m :=
  (x.1.1.val,twist x.2 x.1.2.val)

theorem twist_inj (hn : 2 < n) {v w : Vertex n} {b d : Bool}
    (h : twist b v.val = twist d w.val) : v = w ∧ b = d := by
  cases b <;> cases d
  · exact ⟨Subtype.ext (neg_inj.mp h),rfl⟩
  · have he := unique_sign v w (Or.inr (neg_eq_iff_eq_neg.mp h))
    subst w
    exact (vertex_sign_ne hn v (neg_eq_iff_eq_neg.mp h)).elim
  · have he := unique_sign v w (Or.inr h)
    subst w
    exact (vertex_sign_ne hn v h).elim
  · exact ⟨Subtype.ext h,rfl⟩

theorem label_inj (hl : 2 < l) (hm : 2 < m) {x y : Label l m}
    (h : labelPair x = labelPair y ∨ labelPair x = -labelPair y) : x = y := by
  rcases x with ⟨⟨u,v⟩,b⟩
  rcases y with ⟨⟨w,z⟩,d⟩
  simp only [labelPair,Prod.neg_mk,Prod.mk.injEq] at h
  rcases h with ⟨hw,ht⟩|⟨hw,_⟩
  · obtain ⟨rfl,rfl⟩ := twist_inj hm ht
    exact Prod.ext (Prod.ext (Subtype.ext hw) rfl) rfl
  · have he := unique_sign u w (Or.inr hw)
    subst w
    exact (vertex_sign_ne hl u hw).elim

def glue (c : l.Coprime m) (x : Label l m) : Pair (l*m) :=
  (pairCRT c).symm (labelPair x)

theorem glue_unimod (c : l.Coprime m) (x : Label l m) : Unimod (glue c x) := by
  rw [unimodCRT c,glue,Equiv.apply_symm_apply]
  refine ⟨((canon_iff _).mp x.1.1.property).1,?_⟩
  have h := ((canon_iff _).mp x.1.2.property).1
  change Unimod (twist x.2 x.1.2.val)
  unfold twist
  split
  · exact h
  · exact unimod_neg h

def pack (c : l.Coprime m) (x : Label l m) : Vertex (l*m) :=
  ⟨rep (glue c x),rep_canon (glue_unimod c x)⟩

omit [NeZero n] in
theorem rep_same {u v : Pair n} (h : rep u = rep v) : u = v ∨ u = -v := by
  unfold rep at h
  split at h <;> split at h
  · exact Or.inl h
  · exact Or.inr h
  · exact Or.inr (neg_eq_iff_eq_neg.mp h)
  · exact Or.inl (neg_inj.mp h)

theorem pack_inj (hl : 2 < l) (hm : 2 < m) (c : l.Coprime m) :
    Function.Injective (pack c) := by
  intro x y h
  have he : rep (glue c x) = rep (glue c y) := congrArg Subtype.val h
  apply label_inj hl hm
  rcases rep_same he with e|e
  · left
    simpa only [glue,Equiv.apply_symm_apply] using congrArg (pairCRT c) e
  · right
    simpa only [glue,pairCRT_neg,Equiv.apply_symm_apply] using congrArg (pairCRT c) e

def relative (u : Pair l) (v : Pair m) : Bool :=
  if u = rep u then decide (v = rep v) else decide (-v = rep v)

def unpack (c : l.Coprime m) (z : Vertex (l*m)) : Label l m :=
  let h := (unimodCRT c z.val).mp ((canon_iff _).mp z.property).1
  let w := pairCRT c z.val
  ((⟨rep w.1,rep_canon h.1⟩,⟨rep w.2,rep_canon h.2⟩),relative w.1 w.2)

omit [NeZero n] in
theorem rep_or (u : Pair n) : u = rep u ∨ u = -rep u := by
  unfold rep
  split <;> simp

omit [NeZero l] [NeZero m] in
theorem relative_sign (u : Pair l) (v : Pair m) :
    (rep u,twist (relative u v) (rep v)) = (u,v) ∨
    (rep u,twist (relative u v) (rep v)) = -(u,v) := by
  by_cases h : u = rep u
  · left
    refine Prod.ext h.symm ?_
    change twist (relative u v) (rep v) = v
    rw [relative,ite_eq_left h,twist]
    by_cases e : v = rep v
    · rw [decide_eq_true e,ite_eq_left rfl,e.symm]
    · rw [decide_eq_false e,ite_eq_right (by decide)]
      exact ((rep_or v).resolve_left e).symm
  · right
    have hu := (rep_or u).resolve_left h
    refine Prod.ext (neg_eq_iff_eq_neg.mp hu.symm) ?_
    change twist (relative u v) (rep v) = -v
    rw [relative,ite_eq_right h,twist]
    by_cases e : -v = rep v
    · rw [decide_eq_true e,ite_eq_left rfl,e.symm]
    · rw [decide_eq_false e,ite_eq_right (by decide)]
      exact congrArg Neg.neg ((rep_or v).resolve_right (fun t =>
        e (neg_eq_iff_eq_neg.mpr t))).symm

theorem pack_unpack (c : l.Coprime m) (z : Vertex (l*m)) : pack c (unpack c z) = z := by
  have e : labelPair (unpack c z) = pairCRT c z.val ∨
      labelPair (unpack c z) = -pairCRT c z.val :=
    relative_sign (pairCRT c z.val).1 (pairCRT c z.val).2
  have hg : glue c (unpack c z) = z.val ∨ glue c (unpack c z) = -z.val := by
    rcases e with h|h
    · left
      apply (pairCRT c).injective
      rw [glue,Equiv.apply_symm_apply,h]
    · right
      apply (pairCRT c).injective
      rw [glue,Equiv.apply_symm_apply,h,pairCRT_neg]
  apply unique_sign
  change rep (glue c (unpack c z)) = z.val ∨ rep (glue c (unpack c z)) = -z.val
  unfold rep
  split
  · exact hg
  · rcases hg with h|h
    · exact Or.inr (congrArg Neg.neg h)
    · exact Or.inl (neg_eq_iff_eq_neg.mpr h)

end CRT

def vertexCRT (hl : 2 < l) (hm : 2 < m) (c : l.Coprime m) :
    Vertex (l*m) ≃ ((Vertex l × Vertex m) × Bool) where
  toFun := CRT.unpack c
  invFun := CRT.pack c
  left_inv := CRT.pack_unpack c
  right_inv x := CRT.pack_inj hl hm c (CRT.pack_unpack c (CRT.pack c x))

theorem vertex_card_mul (hl : 2 < l) (hm : 2 < m) (c : l.Coprime m) :
    Fintype.card (Vertex (l*m)) = Fintype.card (Vertex l) * Fintype.card (Vertex m) * 2 := by
  rw [Fintype.card_congr (vertexCRT hl hm c),Fintype.card_prod,Fintype.card_prod,Fintype.card_bool]

private theorem twist_det (b d : Bool) (v w : Pair n) :
    det (CRT.twist b v) (CRT.twist d w) = if b=d then det v w else -det v w := by
  cases b <;> cases d <;> simp [CRT.twist,det] <;> ring

/-- The local determinants agree in sign on the same sheet and disagree
on opposite sheets. -/
theorem adjacent_vertexCRT (hl : 2 < l) (hm : 2 < m) (c : l.Coprime m)
    (x y : (Vertex l × Vertex m) × Bool) :
    adjacent ((vertexCRT hl hm c).symm x).val ((vertexCRT hl hm c).symm y).val = true ↔
      (det x.1.1.val y.1.1.val = 1 ∧
        det x.1.2.val y.1.2.val = (if x.2 = y.2 then 1 else -1)) ∨
      (det x.1.1.val y.1.1.val = -1 ∧
        det x.1.2.val y.1.2.val = -(if x.2 = y.2 then 1 else -1)) := by
  change adjacent (rep (CRT.glue c x)) (rep (CRT.glue c y)) = true ↔ _
  rw [adj_rep,adj_symm,adj_rep,adj_symm,adjacent_iff]
  rw [← (finCRT c).injective.eq_iff,← (finCRT c).injective.eq_iff
    (a := det (CRT.glue c x) (CRT.glue c y)) (b := -1)]
  rw [detCRT,map_neg,map_one]
  simp only [CRT.glue,Equiv.apply_symm_apply,CRT.labelPair,twist_det,
    Prod.ext_iff,Prod.fst_neg,Prod.snd_neg,Prod.fst_one,Prod.snd_one]
  by_cases h : x.2 = y.2 <;> simp [h,neg_eq_iff_eq_neg]

end FareyMoment

#print axioms FareyMoment.adjacent_vertexCRT
#print axioms FareyMoment.vertex_card_mul
