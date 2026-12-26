import Correction

/-!
At 15 and 21 the product rule is correct, yet its ordinary sector
supplies an eigenvalue strictly between n/3 and n. At p = 5,7 take
the difference u of two point masses on one line and v = A u.
Integer arithmetic certifies A v = p u.
-/

noncomputable section
namespace FareyMoment
open Matrix
variable {n : ℕ} [NeZero n]

private def realize (u : Pair n → ℤ) : Vertex n → ℝ := fun x => u x.val

private def actionCheck (u v : Pair n → ℤ) : Bool :=
  (verts n).all fun x =>
    ((verts n).map fun y => if adjacent x y then u y else 0).sum == v x

private theorem action_sound {u v : Pair n → ℤ} (h : actionCheck u v = true) :
    realA n *ᵥ realize u = realize v := by
  funext x
  have h' := beq_iff_eq.mp (List.all_eq_true.mp h x.val ((in_verts _).mpr x.property))
  have nd : (verts n).Nodup :=
    List.Nodup.filter canon ((List.nodup_finRange n).product (List.nodup_finRange n))
  rw [← List.sum_toFinset _ nd, Finset.sum_subtype (p:=fun y : Pair n => canon y = true) _ (fun y => by simp [in_verts])] at h'
  have cast := congrArg (fun z : ℤ => (z : ℝ)) h'
  simpa [mulVec_apply,dotProduct,realA,realize,ite_mul] using cast

private theorem root_of_vector (t : ℝ) (f : Vertex n → ℝ)
    (h : realA n *ᵥ f = t • f) (hf : f ≠ 0) : t ∈ roots n := by
  rw [roots,Polynomial.mem_roots (charpoly_monic _).ne_zero,← charpoly_toLin',
    ← Module.End.hasEigenvalue_iff_isRoot_charpoly]
  apply Module.End.hasEigenvalue_of_hasEigenvector (x:=f)
  exact ⟨Module.End.mem_eigenspace_iff.mpr (by rw [Matrix.toLin'_apply,h]),hf⟩

private theorem three_root : (3:ℝ) ∈ roots 3 := by
  have h := action_sound (n:=3) (u:=fun _ => 1) (v:=fun _ => 3) (by decide)
  apply root_of_vector _ (realize (fun _ => 1))
  · rw [h]
    ext
    norm_num [realize]
  · intro he
    have hm := congrFun he ⟨(0,1),by decide⟩
    norm_num [realize] at hm

private def u (x : Pair n) : ℤ :=
  (if x = (0,1) then 1 else 0) - (if x = (0,2) then 1 else 0)

private def v (x : Pair n) : ℤ :=
  (if adjacent x (0,1) then 1 else 0) - (if adjacent x (0,2) then 1 else 0)

private def localTest (n : ℕ) [NeZero n] : Bool :=
  actionCheck (n:=n) u v && actionCheck v (fun x : Pair n => (n:ℤ) * u x) &&
  canon ((0,1) : Pair n) && (u ((0,1) : Pair n) == 1) && (v ((0,1) : Pair n) == 0)

private theorem local_root (h : localTest n = true) : Real.sqrt n ∈ roots n := by
  simp only [localTest,Bool.and_eq_true,beq_iff_eq] at h
  obtain ⟨⟨⟨⟨hu,hv⟩,hc⟩,h1⟩,h0⟩ := h
  apply root_of_vector _ (realize v + Real.sqrt (n:ℝ) • realize u)
  · rw [mulVec_add,mulVec_smul,action_sound hv,action_sound hu,smul_add,smul_smul,
      Real.mul_self_sqrt (by positivity),add_comm]
    congr 1
    ext
    simp [realize]
  · intro he
    have hm := congrFun he ⟨(0,1),hc⟩
    simp [realize,h1,h0] at hm
    exact NeZero.ne n hm

private theorem product_root (hn : 2 < n) (c : Nat.Coprime 3 n) (h : localTest n = true) :
    3 * Real.sqrt n ∈ roots (3*n) := by
  rw [corrected_spectrum (by decide) hn c]
  exact Multiset.mem_add.mpr (.inl (Multiset.mem_map.mpr
    ⟨(3,Real.sqrt n),Multiset.mem_product.mpr ⟨three_root,local_root h⟩,rfl⟩))

set_option maxRecDepth 50000
set_option maxHeartbeats 8000000

theorem level15_bound_fails : roots 15 = prescription 3 5 ∧
    3 * Real.sqrt 5 ∈ roots 15 ∧ 5 < 3 * Real.sqrt 5 ∧ 3 * Real.sqrt 5 < 15 := by
  refine ⟨(prescription_iff (l:=3) (m:=5) (by decide) (by decide) (by decide)).mpr (by decide),
    product_root (n:=5) (by decide) (by decide) (by decide),?_⟩
  constructor <;> nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 5),Real.sqrt_nonneg 5]

theorem level21_bound_fails : roots 21 = prescription 3 7 ∧
    3 * Real.sqrt 7 ∈ roots 21 ∧ 7 < 3 * Real.sqrt 7 ∧ 3 * Real.sqrt 7 < 21 := by
  refine ⟨(prescription_iff (l:=3) (m:=7) (by decide) (by decide) (by decide)).mpr (by decide),
    product_root (n:=7) (by decide) (by decide) (by decide),?_⟩
  constructor <;> nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 7),Real.sqrt_nonneg 7]

theorem level20_holds : roots 20 = prescription 4 5 :=
  (prescription_iff (l:=4) (m:=5) (by decide) (by decide) (by decide)).mpr (by decide)

theorem level36_fails : roots 36 ≠ prescription 4 9 :=
  mt (prescription_iff (l:=4) (m:=9) (by decide) (by decide) (by decide)).mp (by decide)

end FareyMoment
#print axioms FareyMoment.level15_bound_fails
#print axioms FareyMoment.level21_bound_fails
#print axioms FareyMoment.level20_holds
#print axioms FareyMoment.level36_fails

/-!
A consequence for the simple random walk at level 15. One nontrivial
eigenvalue suffices. We work with the diagonal of A^16 divided by 15^16
to avoid any convention concerning row versus column transition matrices.
-/
noncomputable section
namespace FareyMoment
open Matrix Unitary

private theorem top15 : (15 : ℝ) ∈ roots 15 := by
  have b : (5 : ℝ) ∈ roots 5 := by
    have m := action_sound (n:=5) (u:=fun _ => 1) (v:=fun _ => 5) (by decide)
    apply root_of_vector _ (realize (fun _ => 1))
    · rw [m]
      ext
      norm_num [realize]
    · intro he
      have hm := congrFun he ⟨(0,1),by decide⟩
      norm_num [realize] at hm
  rw [level15_bound_fails.1,prescription]
  exact Multiset.mem_add.mpr (.inl (Multiset.mem_map.mpr
    ⟨(3,5), Multiset.mem_product.mpr ⟨three_root,b⟩, by norm_num⟩))

private theorem walk_trace :
    ((roots 15).map fun x => x ^ 16).sum = Matrix.trace (realA 15 ^ 16) := by
  have h := realA_hermitian 15
  conv_rhs => rw [h.spectral_theorem,← map_pow,conjStarAlgAut_apply,trace_mul_cycle,
    coe_star_mul_self,Matrix.one_mul]
  rw [roots,h.roots_charpoly_eq_eigenvalues,Matrix.diagonal_pow]
  simp [Matrix.trace]

set_option maxRecDepth 50000 in
set_option maxHeartbeats 8000000 in
theorem return_rate_fails :
    ∃ i : Vertex 15, 1 / (96:ℝ) + (1 / (3:ℝ)) ^ 16 <
      (realA 15 ^ 16) i i / 15 ^ 16 := by
  obtain ⟨s,hs⟩ := Multiset.exists_cons_of_mem top15
  have lt := level15_bound_fails.2.2.2
  have mem := level15_bound_fails.2.1
  rw [hs,Multiset.mem_cons] at mem
  obtain ⟨t,ht⟩ := Multiset.exists_cons_of_mem (mem.resolve_left lt.ne)
  have pos : 0 ≤ (t.map fun x => x ^ 16).sum := by
    apply Multiset.sum_nonneg
    intro x hx
    obtain ⟨y,_,rfl⟩ := Multiset.mem_map.mp hx
    positivity
  have q : (3 * Real.sqrt 5) ^ 16 = (45:ℝ)^8 := by
    rw [show 16 = 2 * 8 by rfl,pow_mul,mul_pow,Real.sq_sqrt (by norm_num)]
    norm_num
  have lower : (15:ℝ)^16 + 45^8 ≤ Matrix.trace (realA 15 ^ 16) := by
    rw [← walk_trace,hs,ht,Multiset.map_cons,Multiset.map_cons,Multiset.sum_cons,
      Multiset.sum_cons,q]
    linarith
  have card : Fintype.card (Vertex 15) = 96 := by rw [vertex_card]; decide
  by_contra! h
  have h' : Matrix.trace (realA 15 ^ 16) ≤
      ∑ _ : Vertex 15, (1 / (96:ℝ) + (1 / (3:ℝ)) ^ 16) * 15 ^ 16 := by
    apply Finset.sum_le_sum
    intro i _
    exact (div_le_iff₀ (by norm_num : (0:ℝ) < 15 ^ 16)).mp (h i)
  simp only [Finset.sum_const,Finset.card_univ,card,nsmul_eq_mul] at h'
  linarith

end FareyMoment
#print axioms FareyMoment.return_rate_fails
