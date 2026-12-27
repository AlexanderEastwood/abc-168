import Fourth

/-! Comparison of real adjacency spectra at levels 3, 8 and 24. We use
characteristic-polynomial roots over ℝ with their algebraic multiplicities.
Symmetry gives the full multiset, and the spectral theorem identifies its
fourth moment with the trace computed by counting walks. -/

noncomputable section
namespace FareyMoment
open Matrix Unitary

theorem realA_hermitian (n : ℕ) [NeZero n] : (realA n).IsHermitian := by
  ext i j
  simp only [conjTranspose_apply,star_trivial,realA,of_apply,adj_symm j.val i.val]

def roots (n : ℕ) [NeZero n] : Multiset ℝ := (realA n).charpoly.roots

def moment (m : Multiset ℝ) : ℝ := (m.map fun x => x ^ 4).sum

theorem moment_roots (n : ℕ) [NeZero n] : moment (roots n) = Matrix.trace (realA n ^ 4) := by
  have h := realA_hermitian n
  conv_rhs => rw [h.spectral_theorem,← map_pow,conjStarAlgAut_apply,trace_mul_cycle,
    coe_star_mul_self,Matrix.one_mul]
  rw [moment,roots,h.roots_charpoly_eq_eigenvalues,Matrix.diagonal_pow]
  simp [Matrix.trace]


theorem realA_symmetric (n : ℕ) [NeZero n] : (realA n).IsSymm :=
  (realA_hermitian n).isSymm

theorem roots_card (n : ℕ) [NeZero n] : (roots n).card = (verts n).length := by
  rw [roots,(realA_hermitian n).roots_charpoly_eq_eigenvalues]
  simp [vertex_card]

def products (s t : Multiset ℝ) : Multiset ℝ :=
  (s ×ˢ t).map fun x => x.1 * x.2

theorem moment_add (s t : Multiset ℝ) : moment (s+t) = moment s + moment t := by
  simp [moment]

theorem moment_products (s t : Multiset ℝ) : moment (products s t) = moment s * moment t := by
  induction s using Multiset.induction_on with
  | empty => simp [moment,products]
  | cons a s ih =>
    have e : products (a ::ₘ s) t = t.map (fun x => a*x) + products s t := by
      simp [products,Multiset.cons_product]
    have f : moment (t.map (fun x => a*x)) = a^4 * moment t := by
      simp only [moment,Multiset.map_map,Function.comp_def,mul_pow]
      exact Multiset.sum_map_mul_left
    rw [e,moment_add,ih,f]
    simp [moment,add_mul]

/-- All pairwise products with multiplicities, plus 48 copies of each
of the positive and negative square roots of 24. -/
def proposed : Multiset ℝ :=
  products (roots 8) (roots 3) + Multiset.replicate 48 (Real.sqrt 24) +
    Multiset.replicate 48 (-Real.sqrt 24)

theorem proposed_card : proposed.card = (roots 24).card := by
  simp [proposed,products,roots_card,count_eight,count_three,count_full]

theorem proposed_moment : moment proposed =
    Matrix.trace (realA 8 ^ 4) * Matrix.trace (realA 3 ^ 4) +
      ((Fintype.card (Vertex 24) : ℝ) / 2) * (24:ℝ)^2 := by
  rw [proposed,moment_add,moment_add,moment_products,moment_roots,moment_roots,
    vertex_card,count_full]
  have h : Real.sqrt 24 ^ 4 = (24:ℝ)^2 := by
    rw [show 4 = 2 * 2 by rfl,pow_mul, Real.sq_sqrt (by norm_num)]
  simp only [moment,Multiset.map_replicate,Multiset.sum_replicate,nsmul_eq_mul,
    show (-Real.sqrt 24)^4 = Real.sqrt 24 ^ 4 by ring,h]
  ring

/-- The proposed spectral multiset is incompatible with the real
determinant adjacency at level 24. -/
theorem spectrum_discrepancy : roots 24 ≠ proposed := by
  intro e
  exact fourth_discrepancy ((moment_roots 24).symm.trans
    ((congrArg moment e).trans proposed_moment))

end FareyMoment

#print axioms FareyMoment.realA_symmetric
#print axioms FareyMoment.proposed_card
#print axioms FareyMoment.spectrum_discrepancy
