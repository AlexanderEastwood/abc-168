import Block

/-!
For trace-zero real symmetric matrices, the single scalar-square test
determines exactly when the spectrum consists of two opposite roots
with equal multiplicity.
-/

noncomputable section
namespace FareyMoment
open Matrix Unitary

variable {X : Type*} [Fintype X] [DecidableEq X] {M : Matrix X X ℝ}

theorem scalar_square (hm : M.IsHermitian) (t : ℝ) :
    M ^ 2 = t • (1 : Matrix X X ℝ) ↔ ∀ a ∈ M.charpoly.roots, a^2 = t := by
  let e := conjStarAlgAut ℝ _ (star hm.eigenvectorUnitary)
  have hd : e M = Matrix.diagonal (RCLike.ofReal ∘ hm.eigenvalues) :=
    hm.conjStarAlgAut_star_eigenvectorUnitary
  have he (a b : Matrix X X ℝ) : a = b ↔ e a = e b := e.injective.eq_iff.symm
  rw [he, map_pow, hd, map_smul, map_one, Matrix.diagonal_pow,
    hm.roots_charpoly_eq_eigenvalues]
  constructor
  · intro h a ha
    obtain ⟨i,_,rfl⟩ := Multiset.mem_map.mp ha
    simpa using congrFun (congrFun h i) i
  · intro h
    ext i j
    by_cases hij : i=j
    · subst j
      have hi := h _ (Multiset.mem_map.mpr ⟨i,by simp,rfl⟩)
      simpa using hi
    simp [hij]


private theorem two_values (s : Multiset ℝ) {a : ℝ}
    (h : ∀ b ∈ s, b = a ∨ b = -a) :
    ∃ k l : ℕ, s = Multiset.replicate k a + Multiset.replicate l (-a) := by
  induction s using Multiset.induction_on with
  | empty => exact ⟨0,0,by simp⟩
  | cons b s ih =>
    obtain ⟨k,l,r⟩ := ih (fun x hx => h x (Multiset.mem_cons.mpr (Or.inr hx)))
    rcases h b (Multiset.mem_cons.mpr (Or.inl rfl)) with rfl|e
    · exact ⟨k+1,l,by rw [r,Multiset.replicate_succ,Multiset.cons_add]⟩
    · exact ⟨k,l+1,by rw [e,r,Multiset.replicate_succ,Multiset.add_cons]⟩

theorem scalar_criterion (hm : M.IsHermitian) (hz : M.trace = 0) {t : ℝ} (ht : 0 < t) :
    M.charpoly.roots = Multiset.replicate (Fintype.card X / 2) (Real.sqrt t) +
      Multiset.replicate (Fintype.card X / 2) (-Real.sqrt t) ↔
      M^2 = t • (1 : Matrix X X ℝ) := by
  rw [scalar_square hm]
  constructor
  · intro h x hx
    rw [h,Multiset.mem_add,Multiset.mem_replicate,Multiset.mem_replicate] at hx
    rcases hx with ⟨_,rfl⟩|⟨_,rfl⟩ <;> simp [Real.sq_sqrt ht.le]
  · intro h
    obtain ⟨k,l,rep⟩ := two_values M.charpoly.roots (a:=Real.sqrt t)
      (fun x hx => sq_eq_sq_iff_eq_or_eq_neg.mp ((h x hx).trans (Real.sq_sqrt ht.le).symm))
    have hcard : M.charpoly.roots.card = Fintype.card X := by
      rw [hm.roots_charpoly_eq_eigenvalues]
      simp
    rw [rep,Multiset.card_add,Multiset.card_replicate,Multiset.card_replicate] at hcard
    rw [Matrix.trace_eq_sum_roots_charpoly_of_splits hm.splits_charpoly,rep,
      Multiset.sum_add,Multiset.sum_replicate,Multiset.sum_replicate,nsmul_eq_mul,nsmul_eq_mul,
      mul_neg,←sub_eq_add_neg,←sub_mul] at hz
    have e : (k:ℝ) = l := sub_eq_zero.mp ((mul_eq_zero.mp hz).resolve_right
      (Real.sqrt_pos_of_pos ht).ne')
    have kl : k = l := by exact_mod_cast e
    rw [rep, show Fintype.card X / 2 = k by omega, kl]

end FareyMoment

#print axioms FareyMoment.scalar_criterion
