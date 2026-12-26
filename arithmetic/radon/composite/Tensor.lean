import Mathlib

/-!
# Invariant ranks for signed Kronecker products

For a real matrix B, a support Q projects onto the column range of B.
Averaging a support with its conjugate produces an equivariant support.
In the product only the simultaneous involution is imposed.
-/
namespace CR
open Matrix
open scoped Kronecker
noncomputable section
variable {X Y X' Y' : Type*} [Fintype X] [Fintype Y] [Fintype X'] [Fintype Y']
variable {B : Matrix X Y ℝ} {Q S : Matrix X X ℝ} {T : Matrix Y Y ℝ}
variable {B' : Matrix X' Y' ℝ} {Q' S' : Matrix X' X' ℝ} {T' : Matrix Y' Y' ℝ}

structure Support (B : Matrix X Y ℝ) (Q : Matrix X X ℝ) : Prop where
  fixes : Q * B = B
  factor : ∃ W : Matrix Y X ℝ, B * W = Q

/-- Choose a linear section on the range and extend it to the ambient space. -/
theorem exists_innerInverse (B : Matrix X Y ℝ) :
    ∃ W : Matrix Y X ℝ, B * W * B = B := by
  classical
  let f := Matrix.toLin' B
  obtain ⟨g,hg⟩ := f.rangeRestrict.exists_rightInverse_of_surjective f.range_rangeRestrict
  obtain ⟨w,hw⟩ := g.exists_extend
  refine ⟨LinearMap.toMatrix' w, ?_⟩
  apply Matrix.toLin'.injective
  rw [Matrix.toLin'_mul,Matrix.toLin'_mul,Matrix.toLin'_toMatrix']
  apply LinearMap.ext
  intro x
  change f (w (f x)) = f x
  have e : w (f x) = g (f.rangeRestrict x) :=
    LinearMap.congr_fun hw (f.rangeRestrict x)
  rw [e]
  exact congrArg Subtype.val (LinearMap.congr_fun hg (f.rangeRestrict x))

namespace Support

theorem idem (h : Support B Q) : Q * Q = Q := by
  obtain ⟨W,hW⟩ := h.factor
  calc
    Q * Q = Q * (B * W) := by rw [hW]
    _ = Q := by rw [← Matrix.mul_assoc,h.fixes,hW]

theorem kernel (h : Support B Q) (x : X → ℝ) :
    Bᵀ *ᵥ x = 0 ↔ Qᵀ *ᵥ x = 0 := by
  constructor
  · intro hx
    obtain ⟨W,hW⟩ := h.factor
    rw [← hW,Matrix.transpose_mul,← Matrix.mulVec_mulVec,hx,Matrix.mulVec_zero]
  · intro hx
    rw [← h.fixes,Matrix.transpose_mul,← Matrix.mulVec_mulVec,hx,Matrix.mulVec_zero]

theorem of_kernel (hf : Q * B = B)
    (hk : ∀ x : X → ℝ, Bᵀ *ᵥ x = 0 ↔ Qᵀ *ᵥ x = 0) : Support B Q := by
  classical
  obtain ⟨W,hW⟩ := exists_innerInverse B
  refine ⟨hf,W * Q,?_⟩
  let A : Matrix X X ℝ := B * W - 1
  have hA : A * B = 0 := by
    rw [show A = B * W - 1 by rfl,Matrix.sub_mul,hW,Matrix.one_mul,sub_self]
  have hQ : A * Q = 0 := by
    ext i j
    have hx : Bᵀ *ᵥ A i = 0 := by
      rw [Matrix.mulVec_transpose]
      exact congrArg (fun M : Matrix X Y ℝ => M i) hA
    have hy := (hk (A i)).mp hx
    rw [Matrix.mulVec_transpose] at hy
    exact congrFun hy j
  dsimp [A] at hQ
  rw [Matrix.sub_mul,Matrix.one_mul,sub_eq_zero,Matrix.mul_assoc] at hQ
  exact hQ

theorem rank_eq (h : Support B Q) : B.rank = Q.rank := by
  obtain ⟨W,hW⟩ := h.factor
  have hl := Matrix.rank_mul_le_left Q B
  have hr := Matrix.rank_mul_le_left B W
  rw [h.fixes] at hl
  rw [hW] at hr
  exact le_antisymm hl hr

theorem rank_trace (h : Support B Q) : (B.rank : ℝ) = Q.trace := by
  classical
  have idp : IsIdempotentElem Q.mulVecLin := by
    change Q.mulVecLin.comp Q.mulVecLin = Q.mulVecLin
    rw [← Matrix.mulVecLin_mul,h.idem]
  have ht := (LinearMap.isProj_range_iff_isIdempotentElem Q.mulVecLin).mpr idp
  rw [h.rank_eq,← Q.trace_toLin'_eq]
  exact ht.trace.symm

theorem kron (h : Support B Q) (h' : Support B' Q') :
    Support (B ⊗ₖ B') (Q ⊗ₖ Q') := by
  constructor
  · rw [← Matrix.mul_kronecker_mul,h.fixes,h'.fixes]
  · obtain ⟨W,hW⟩ := h.factor
    obtain ⟨W',hW'⟩ := h'.factor
    exact ⟨W ⊗ₖ W',by rw [← Matrix.mul_kronecker_mul,hW,hW']⟩

end Support

theorem exists_support (B : Matrix X Y ℝ) : ∃ Q, Support B Q := by
  obtain ⟨W,hW⟩ := exists_innerInverse B
  exact ⟨B * W,hW,W,rfl⟩

theorem rank_kron (A : Matrix X Y ℝ) (B : Matrix X' Y' ℝ) :
    (A ⊗ₖ B).rank = A.rank * B.rank := by
  obtain ⟨Q,h⟩ := exists_support A
  obtain ⟨Q',h'⟩ := exists_support B
  have e := (h.kron h').rank_trace
  rw [Matrix.trace_kronecker,← h.rank_trace,← h'.rank_trace] at e
  exact_mod_cast e

variable [DecidableEq X] [DecidableEq X']

structure SignedSupport (B : Matrix X Y ℝ) (Q S : Matrix X X ℝ) : Prop
    extends Support B Q where
  invol : S * S = 1
  comm : Q * S = S * Q

/-- Involution on the rows. Columns only need an intertwiner. -/
theorem exists_signedSupport (hs : S * S = 1) (he : S * B = B * T) :
    ∃ Q, SignedSupport B Q S := by
  obtain ⟨W,hW⟩ := exists_innerInverse B
  let P := B * W
  have hf : P * B = B := hW
  have hf' : S * P * S * B = B := by
    rw [Matrix.mul_assoc,he,← Matrix.mul_assoc,Matrix.mul_assoc S P B,hf,
      Matrix.mul_assoc,← he,← Matrix.mul_assoc,hs,Matrix.one_mul]
  refine ⟨(1/2:ℝ) • (P + S * P * S),⟨⟨?_,?_⟩,hs,?_⟩⟩
  · rw [Matrix.smul_mul,Matrix.add_mul,hf,hf',← two_smul ℝ,smul_smul]
    norm_num
  · refine ⟨(1/2:ℝ) • (W + T * W * S),?_⟩
    dsimp [P]
    rw [Matrix.mul_smul,Matrix.mul_add,← Matrix.mul_assoc B _ S,
      ← Matrix.mul_assoc B T W,← he,Matrix.mul_assoc S B W]
  · rw [Matrix.smul_mul,Matrix.add_mul,Matrix.mul_assoc (S*P),hs,Matrix.mul_one,
      Matrix.mul_smul,Matrix.mul_add,← Matrix.mul_assoc S (S*P),
      ← Matrix.mul_assoc S S P,hs,Matrix.one_mul,add_comm]

def evenPart (S : Matrix X X ℝ) (B : Matrix X Y ℝ) : Matrix X Y ℝ :=
  ((1/2:ℝ) • (1 + S)) * B

omit [Fintype Y] in
theorem evenPart_eq (S : Matrix X X ℝ) (B : Matrix X Y ℝ) :
    evenPart S B = (1/2:ℝ) • (B + S * B) := by
  rw [evenPart,Matrix.smul_mul,Matrix.add_mul,Matrix.one_mul]

namespace SignedSupport

theorem kron (h : SignedSupport B Q S) (h' : SignedSupport B' Q' S') :
    SignedSupport (B ⊗ₖ B') (Q ⊗ₖ Q') (S ⊗ₖ S') := by
  refine ⟨h.toSupport.kron h'.toSupport,?_,?_⟩
  · rw [← Matrix.mul_kronecker_mul,h.invol,h'.invol,Matrix.one_kronecker_one]
  · rw [← Matrix.mul_kronecker_mul,h.comm,h'.comm,Matrix.mul_kronecker_mul]

theorem even (h : SignedSupport B Q S) :
    Support (evenPart S B) (evenPart S Q) := by
  constructor
  · have e : Q * evenPart S B = evenPart S B := by
      rw [evenPart_eq,Matrix.mul_smul,Matrix.mul_add,h.fixes,
        ← Matrix.mul_assoc,h.comm,Matrix.mul_assoc,h.fixes]
    have f : S * evenPart S B = evenPart S B := by
      rw [evenPart_eq,Matrix.mul_smul,Matrix.mul_add,
        ← Matrix.mul_assoc,h.invol,Matrix.one_mul,add_comm]
    rw [evenPart_eq S Q,Matrix.smul_mul,Matrix.add_mul,e,Matrix.mul_assoc,e,f,
      ← two_smul ℝ,smul_smul]
    norm_num
  · obtain ⟨W,hW⟩ := h.factor
    exact ⟨W,by rw [evenPart,Matrix.mul_assoc,hW,evenPart]⟩

theorem even_rank (h : SignedSupport B Q S) :
    ((evenPart S B).rank : ℝ) = (Q.trace + (S * Q).trace) / 2 := by
  rw [h.even.rank_trace,evenPart_eq,Matrix.trace_smul,Matrix.trace_add,smul_eq_mul]
  ring

theorem signed_trace (h : SignedSupport B Q S) :
    (S * Q).trace = 2 * ((evenPart S B).rank : ℝ) - B.rank := by
  rw [h.even_rank,h.toSupport.rank_trace]
  ring

end SignedSupport

/-- One simultaneous sign quotient. Multiplying local even ranks would
discard the odd-odd term. The signed local ranks recover it. -/
theorem even_rank_kron (hs : S * S = 1) (he : S * B = B * T)
    (hs' : S' * S' = 1) (he' : S' * B' = B' * T') :
    2 * ((evenPart (S ⊗ₖ S') (B ⊗ₖ B')).rank : ℝ) =
      (B.rank : ℝ) * B'.rank +
      (2 * ((evenPart S B).rank : ℝ) - B.rank) *
      (2 * ((evenPart S' B').rank : ℝ) - B'.rank) := by
  obtain ⟨Q,h⟩ := exists_signedSupport hs he
  obtain ⟨Q',h'⟩ := exists_signedSupport hs' he'
  rw [(h.kron h').even_rank,← Matrix.mul_kronecker_mul,Matrix.trace_kronecker,
    Matrix.trace_kronecker,← h.signed_trace,← h'.signed_trace,
    h.toSupport.rank_trace,h'.toSupport.rank_trace]
  ring

end
end CR
