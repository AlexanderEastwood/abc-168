import Bank

/-! CRT factorization by direct relabeling of points, primitive normals and units. -/

namespace CR
variable {m n : ℕ}

def gridEq (c : m.Coprime n) : Grid (m*n) ≃ Grid m × Grid n :=
  let e := (ZMod.chineseRemainder c).toEquiv
  (Equiv.prodCongr e e).trans (Equiv.prodProdProdComm _ _ _ _)

theorem dot_grid (c : m.Coprime n) (v z : Grid (m*n)) :
    ZMod.chineseRemainder c (dot v z) =
      (dot (gridEq c v).1 (gridEq c z).1, dot (gridEq c v).2 (gridEq c z).2) := by
  simp only [dot,map_add,map_mul]
  rfl

theorem primitive_grid (c : m.Coprime n) (v : Grid (m*n)) :
    Primitive v ↔ Primitive (gridEq c v).1 ∧ Primitive (gridEq c v).2 := by
  let e := ZMod.chineseRemainder c
  change IsCoprime v.1 v.2 ↔ IsCoprime (e v.1).1 (e v.2).1 ∧ IsCoprime (e v.1).2 (e v.2).2
  constructor
  · intro hv
    have h := hv.map e.toRingHom
    exact ⟨h.map (RingHom.fst _ _),h.map (RingHom.snd _ _)⟩
  · rintro ⟨⟨a,b,x⟩,⟨d,f,y⟩⟩
    refine ⟨e.symm (a,d), e.symm (b,f), e.injective ?_⟩
    rw [map_add,map_mul,map_mul,map_one,e.apply_symm_apply,e.apply_symm_apply]
    exact Prod.ext x y

def unitsEq (c : m.Coprime n) : (ZMod (m*n))ˣ ≃* (ZMod m)ˣ × (ZMod n)ˣ :=
  (Units.mapEquiv (ZMod.chineseRemainder c).toMulEquiv).trans MulEquiv.prodUnits

theorem units_val (c : m.Coprime n) (u : (ZMod (m*n))ˣ) :
    ZMod.chineseRemainder c u.val = ((unitsEq c u).1.val,(unitsEq c u).2.val) := rfl

theorem hit_grid (c : m.Coprime n) (h : ZMod (m*n)) (v z : Grid (m*n)) :
    hit h (dot v z) =
    hit (ZMod.chineseRemainder c h).1 (dot (gridEq c v).1 (gridEq c z).1) *
    hit (ZMod.chineseRemainder c h).2 (dot (gridEq c v).2 (gridEq c z).2) := by
  have e : dot v z = h ↔ dot (gridEq c v).1 (gridEq c z).1 = (ZMod.chineseRemainder c h).1 ∧
      dot (gridEq c v).2 (gridEq c z).2 = (ZMod.chineseRemainder c h).2 := by
    rw [← (ZMod.chineseRemainder c).injective.eq_iff, dot_grid, Prod.mk.injEq]
  simp only [hit,e,ite_mul,one_mul,zero_mul,ite_and]

theorem count_units [NeZero m] [NeZero n] (c : m.Coprime n) :
    Fintype.card (ZMod (m*n))ˣ = Fintype.card (ZMod m)ˣ * Fintype.card (ZMod n)ˣ := by
  rw [Fintype.card_congr (unitsEq c).toEquiv,Fintype.card_prod]

def normEq (c : m.Coprime n) : Normal (m*n) ≃ Normal m × Normal n :=
  (Equiv.subtypeEquiv (p := @Primitive (m*n))
    (q := fun z => Primitive z.1 ∧ Primitive z.2) (gridEq c) (primitive_grid c)).trans
      Equiv.subtypeProdEquivProd

theorem scale_grid (c : m.Coprime n) (u : (ZMod (m*n))ˣ) (v : Grid (m*n)) :
    gridEq c (scale u v) =
      (scale (unitsEq c u).1 (gridEq c v).1,scale (unitsEq c u).2 (gridEq c v).2) := by
  change (((ZMod.chineseRemainder c (u.val*v.1)).1,(ZMod.chineseRemainder c (u.val*v.2)).1),
          ((ZMod.chineseRemainder c (u.val*v.1)).2,(ZMod.chineseRemainder c (u.val*v.2)).2)) = _
  simp only [map_mul,units_val]
  rfl

theorem act_grid (c : m.Coprime n) (u : (ZMod (m*n))ˣ) (v : Normal (m*n)) :
    normEq c (act u v) =
      (act (unitsEq c u).1 (normEq c v).1,act (unitsEq c u).2 (normEq c v).2) := by
  have e := scale_grid c u v.val
  exact Prod.ext (Subtype.ext (congrArg Prod.fst e)) (Subtype.ext (congrArg Prod.snd e))

open Matrix
open scoped Kronecker

theorem split_B (c : m.Coprime n) (h : ZMod (m*n)) :
    Matrix.reindex (normEq c) (gridEq c) (B h) =
      B (ZMod.chineseRemainder c h).1 ⊗ₖ B (ZMod.chineseRemainder c h).2 := by
  ext v z
  obtain ⟨x,rfl⟩ := (normEq c).surjective v
  obtain ⟨y,rfl⟩ := (gridEq c).surjective z
  simp only [reindex_apply,submatrix_apply, Equiv.symm_apply_apply]
  exact hit_grid c h x.val y

theorem split_perm (c : m.Coprime n) (u : (ZMod (m*n))ˣ) :
    Matrix.reindex (normEq c) (normEq c) (perm u) =
      perm (unitsEq c u).1 ⊗ₖ perm (unitsEq c u).2 := by
  ext v z
  obtain ⟨x,rfl⟩ := (normEq c).surjective v
  obtain ⟨y,rfl⟩ := (normEq c).surjective z
  have e : act u x = y ↔ act (unitsEq c u).1 (normEq c x).1 = (normEq c y).1 ∧
      act (unitsEq c u).2 (normEq c x).2 = (normEq c y).2 := by
    rw [← (normEq c).injective.eq_iff,act_grid,Prod.mk.injEq]
  simp only [reindex_apply,submatrix_apply,Equiv.symm_apply_apply,perm,of_apply,
    kroneckerMap_apply,e,ite_mul,one_mul,zero_mul,ite_and]



theorem split_flip (c : m.Coprime n) :
    Matrix.reindex (normEq c) (normEq c) (flip (m*n)) = flip m ⊗ₖ flip n := by
  have e : unitsEq c (-1) = (-1,-1) := by
    have h := (units_val c (-1)).symm
    rw [Units.val_neg, Units.val_one, map_neg, map_one] at h
    exact Prod.ext (Units.ext (congrArg Prod.fst h)) (Units.ext (congrArg Prod.snd h))
  unfold flip
  rw [split_perm,e]

variable [NeZero m] [NeZero n]

theorem split_mean (c : m.Coprime n) :
    Matrix.reindex (normEq c) (normEq c) (mean (m*n)) = mean m ⊗ₖ mean n := by
  let e := Matrix.reindexLinearEquiv ℝ ℝ (normEq c) (normEq c)
  have h (u : (ZMod (m*n))ˣ) :
      e (perm u) = perm (unitsEq c u).1 ⊗ₖ perm (unitsEq c u).2 := split_perm c u
  change e (mean (m*n)) = _
  unfold mean
  rw [map_smul,map_sum, count_units c, Nat.cast_mul, mul_inv,smul_kronecker,kronecker_smul,smul_smul]
  simp_rw [h]
  congr 1
  rw [← Equiv.sum_comp (unitsEq c).symm.toEquiv]
  have inv (u : (ZMod m)ˣ × (ZMod n)ˣ) : unitsEq c ((unitsEq c).symm.toEquiv u) = u :=
    (unitsEq c).apply_symm_apply _
  simp only [inv, Fintype.sum_prod_type]
  ext x y
  simp only [Matrix.sum_apply,kroneckerMap_apply,Finset.sum_mul,Finset.mul_sum]
  rw [Finset.sum_comm]

theorem split_center (c : m.Coprime n) (h : ZMod (m*n)) :
    Matrix.reindex (normEq c) (gridEq c) (center h) =
      center (ZMod.chineseRemainder c h).1 ⊗ₖ center (ZMod.chineseRemainder c h).2 := by
  unfold center
  rw [mul_kronecker_mul,← split_mean c,← split_B c h]
  exact (Matrix.submatrix_mul_equiv _ _ _ (normEq c).symm _).symm

end CR

#print axioms CR.split_B
#print axioms CR.split_perm
#print axioms CR.split_mean
#print axioms CR.split_flip
#print axioms CR.split_center
