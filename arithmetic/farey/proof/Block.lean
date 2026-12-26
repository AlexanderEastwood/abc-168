import Spectrum

/-!
The two real sectors of a simultaneous sign quotient. The first sector
consists of functions invariant on the two sheets. The second changes
sign between them. Roots are counted with algebraic multiplicity.
-/

noncomputable section
namespace FareyMoment
open Matrix Unitary
open scoped Kronecker

variable {X : Type*}

def liftBlock (P S : Matrix X X ℝ) : Matrix (X × Bool) (X × Bool) ℝ :=
  Matrix.of fun i j => if i.2 = j.2 then (P i.1 j.1 + S i.1 j.1)/2
    else (P i.1 j.1 - S i.1 j.1)/2

private def sheets (X : Type*) : (X × Bool) ≃ X ⊕ X where
  toFun z := if z.2 then .inr z.1 else .inl z.1
  invFun z := z.elim (fun x => (x,false)) (fun x => (x,true))
  left_inv z := by rcases z with ⟨x,_|_⟩ <;> rfl
  right_inv z := by cases z <;> rfl

variable [Fintype X] [DecidableEq X]

private def mix (X : Type*) [DecidableEq X] : Matrix (X ⊕ X) (X ⊕ X) ℝ :=
  fromBlocks 1 1 1 (-1)

private theorem inverse_mix :
    ((1/2:ℝ) • mix X) * mix X = 1 := by
  rw [Matrix.smul_mul,mix,fromBlocks_multiply]
  simp only [Matrix.one_mul,Matrix.neg_mul,neg_neg,add_neg_cancel,fromBlocks_smul,smul_zero,
    ← two_smul ℝ,smul_smul]
  norm_num [fromBlocks_one]

private theorem conjugate (P S : Matrix X X ℝ) :
    Matrix.reindex (sheets X) (sheets X) (liftBlock P S) =
      mix X * fromBlocks P 0 0 S * ((1/2:ℝ) • mix X) := by
  rw [Matrix.mul_smul,mix,fromBlocks_multiply,fromBlocks_multiply]
  simp only [Matrix.one_mul,Matrix.mul_zero,Matrix.neg_mul,Matrix.mul_neg,
    Matrix.mul_one,zero_add,add_zero,neg_neg,fromBlocks_smul]
  ext i j
  cases i <;> cases j <;>
    simp [Matrix.reindex_apply, liftBlock,sheets] <;> ring

theorem block_charpoly (P S : Matrix X X ℝ) :
    (liftBlock P S).charpoly = P.charpoly * S.charpoly := by
  rw [← Matrix.charpoly_reindex (sheets X),conjugate,Matrix.charpoly_mul_comm,
    ← Matrix.mul_assoc,inverse_mix,Matrix.one_mul,Matrix.charpoly_fromBlocks_zero₂₁]

theorem block_roots (P S : Matrix X X ℝ) :
    (liftBlock P S).charpoly.roots = P.charpoly.roots + S.charpoly.roots := by
  rw [block_charpoly, Polynomial.roots_mul (mul_ne_zero P.charpoly_monic.ne_zero
    S.charpoly_monic.ne_zero)]

variable {I J : Type*}

private theorem products_map (s : Multiset I) (t : Multiset J) (a : I → ℝ) (b : J → ℝ) :
    products (s.map a) (t.map b) = (s ×ˢ t).map (fun z => a z.1 * b z.2) := by
  induction s using Multiset.induction_on with
  | empty => simp [products]
  | cons x s ih =>
    unfold products at *
    simp only [Multiset.map_cons, Multiset.cons_product, Multiset.map_add, ih,
      Multiset.map_map,Function.comp_def]

private theorem diagonal_roots (x : X → ℝ) :
    (Matrix.diagonal x).charpoly.roots = Finset.univ.val.map x := by
  rw [Matrix.charpoly_diagonal,Polynomial.roots_prod]
  · simp
  · simp [Finset.prod_ne_zero_iff,Polynomial.X_sub_C_ne_zero]

variable [Fintype I] [Fintype J] [DecidableEq I] [DecidableEq J]
variable {A C : Matrix I I ℝ} {B D : Matrix J J ℝ}

/-- Products retain multiplicities, including all repeated and zero roots. -/
theorem product_roots (ha : A.IsHermitian) (hb : B.IsHermitian) :
    (A ⊗ₖ B).charpoly.roots = products A.charpoly.roots B.charpoly.roots := by
  conv_lhs =>
    rw [ha.spectral_theorem,hb.spectral_theorem,conjStarAlgAut_apply,conjStarAlgAut_apply,
      mul_kronecker_mul,mul_kronecker_mul,Matrix.charpoly_mul_comm,← Matrix.mul_assoc,
      ← mul_kronecker_mul,coe_star_mul_self,coe_star_mul_self,one_kronecker_one,Matrix.one_mul,
      diagonal_kronecker_diagonal,diagonal_roots]
  rw [ha.roots_charpoly_eq_eigenvalues,hb.roots_charpoly_eq_eigenvalues,products_map,
    ← Finset.product_val,Finset.univ_product_univ]

omit [Fintype I] [Fintype J] [DecidableEq I] [DecidableEq J] in
theorem skew_tensor_hermitian (hc : Cᵀ = -C) (hd : Dᵀ = -D) :
    (C ⊗ₖ D).IsHermitian := by
  ext i j
  have hi : C j.1 i.1 = -C i.1 j.1 := congrFun (congrFun hc i.1) j.1
  have hj : D j.2 i.2 = -D i.2 j.2 := congrFun (congrFun hd i.2) j.2
  simp only [conjTranspose_apply,star_trivial,kroneckerMap_apply,hi,hj,neg_mul_neg]

/-- The odd sector supplies its own real spectrum. -/
theorem corrected_roots (ha : A.IsHermitian) (hb : B.IsHermitian)
    (_hc : Cᵀ = -C) (_hd : Dᵀ = -D) :
    (liftBlock (A ⊗ₖ B) (C ⊗ₖ D)).charpoly.roots =
      products A.charpoly.roots B.charpoly.roots + (C ⊗ₖ D).charpoly.roots := by
  rw [block_roots,product_roots ha hb]

theorem corrected_card (ha : A.IsHermitian) (hb : B.IsHermitian)
    (hc : Cᵀ = -C) (hd : Dᵀ = -D) :
    (liftBlock (A ⊗ₖ B) (C ⊗ₖ D)).charpoly.roots.card =
      Fintype.card ((I × J) × Bool) := by
  rw [corrected_roots ha hb hc hd,ha.roots_charpoly_eq_eigenvalues,
    hb.roots_charpoly_eq_eigenvalues,(skew_tensor_hermitian hc hd).roots_charpoly_eq_eigenvalues]
  simp [products,Fintype.card_prod,mul_two]

end FareyMoment

#print axioms FareyMoment.block_charpoly
#print axioms FareyMoment.corrected_roots
#print axioms FareyMoment.corrected_card
