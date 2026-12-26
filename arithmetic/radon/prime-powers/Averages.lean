import Types

/-! Equal-size residue classes and their averaging matrices. -/
namespace PPR
open Matrix Finset
open scoped Kronecker
variable {A : Type} {p s : ℕ}

theorem agree_refl (k : ℕ) (x : Branch A p s) : agree k x x :=
  Or.inr ⟨rfl, Nat.ModEq.refl _⟩

theorem agree_sym {x y : Branch A p s} {k : ℕ} (h : agree k x y) :
    agree k y x := by
  rcases h with h|⟨h,d⟩
  · exact Or.inl h
  exact Or.inr ⟨h.symm, d.symm⟩

theorem agree_trans {x y z : Branch A p s} {k : ℕ} (h : agree k x y) (g : agree k y z) :
    agree k x z := by
  rcases h with h|⟨h,d⟩
  · exact Or.inl h
  rcases g with g|⟨g,e⟩
  · exact Or.inl g
  exact Or.inr ⟨h.trans g,d.trans e⟩

theorem agree_le {x y : Branch A p s} {i j : ℕ} (h : i ≤ j) (a : agree j x y) :
    agree i x y := by
  rcases a with a|⟨a,d⟩
  · exact Or.inl (by omega)
  exact Or.inr ⟨a,d.of_dvd (pow_dvd_pow _ (Nat.sub_le_sub_right h _))⟩

theorem agree_top (hs : 1 ≤ s) (x y : Branch A p s) :
    agree s x y ↔ x = y := by
  constructor
  · rintro (e|⟨h,d⟩)
    · omega
    exact Prod.ext h (Fin.ext (d.eq_of_lt_of_lt x.2.isLt y.2.isLt))
  rintro rfl
  exact agree_refl _ _

def width (A : Type) [Fintype A] (p s k : ℕ) : ℝ :=
  if k = 0 then (Fintype.card A : ℝ)*p^(s-1) else (p:ℝ)^(s-k)

noncomputable def avg (A : Type) [Fintype A] [DecidableEq A] (p s k : ℕ) :
    Matrix (Branch A p s) (Branch A p s) ℝ :=
  Matrix.of fun x y => if agree k x y then (width A p s k)⁻¹ else 0

private theorem residues (m n : ℕ) (x : Fin (m*n)) :
    ∑ y : Fin (m*n), (if x.val ≡ y.val [MOD n] then (1:ℝ) else 0) = m := by
  have hn : 0 < n := Nat.pos_of_ne_zero (by
    rintro rfl
    simpa using x.isLt)
  let a : Fin n := ⟨x.val % n, Nat.mod_lt _ hn⟩
  rw [← Equiv.sum_comp finProdFinEquiv, Fintype.sum_prod_type]
  have h (i : Fin m) (j : Fin n) :
      x.val ≡ (finProdFinEquiv (i,j)).val [MOD n] ↔ a = j := by
    rw [finProdFinEquiv_apply_val,Nat.ModEq, Fin.ext_iff]
    simp [a, Nat.mod_eq_of_lt j.isLt]
  simp_rw [h]
  simp

private theorem residues' (m n a : ℕ) (ha : a = m*n) (x : Fin a) :
    ∑ y : Fin a, (if x.val ≡ y.val [MOD n] then (1:ℝ) else 0) = m := by
  subst a; exact residues m n x

variable [DecidableEq A] [Fintype A]

theorem avg_sum (hp : 0 < p) (k : ℕ) (hk : k ≤ s) (x : Branch A p s) :
    ∑ y, avg A p s k x y = 1 := by
  have : Nonempty A := ⟨x.1⟩
  have wc : 0 < width A p s k := by unfold width; split <;> positivity
  have h : ∑ y : Branch A p s, (if agree k x y then (1:ℝ) else 0) = width A p s k := by
    by_cases he : k = 0
    · simp [he,agree,width,Branch,Fintype.card_prod]
    rw [Fintype.sum_prod_type]
    simp only [agree,he,false_or, ite_and, ← ite_sum_zero, sum_ite_eq, mem_univ, ite_true,
      width]
    exact residues' (p^(s-k)) (p^(k-1)) _ (by rw [← pow_add]; congr 1; omega) x.2 |>.trans (by push_cast; rfl)
  calc
    _ = (∑ y : Branch A p s, (if agree k x y then (1:ℝ) else 0)) * (width A p s k)⁻¹ := by
      simp only [avg,of_apply,Finset.sum_mul,ite_mul,one_mul,zero_mul]
    _ = 1 := by rw [h,mul_inv_cancel₀ wc.ne']

theorem avg_sym (k : ℕ) (x y : Branch A p s) : avg A p s k x y = avg A p s k y x := by
  have h : agree k x y ↔ agree k y x := ⟨agree_sym, agree_sym⟩
  simp only [avg,of_apply,h]

theorem avg_left (hp : 0 < p) {i j : ℕ} (h : i ≤ j) (hj : j ≤ s) :
    avg A p s i * avg A p s j = avg A p s i := by
  ext x y
  rw [mul_apply]
  conv => rhs; rw [← mul_one (avg A p s i x y), ← avg_sum hp j hj y, mul_sum]
  apply sum_congr rfl
  intro z _
  rw [avg_sym j z y]
  by_cases hz : agree j y z
  · have hy := agree_le h hz
    have ht : agree i x z ↔ agree i x y :=
      ⟨fun hx => agree_trans hx (agree_sym hy), fun hx => agree_trans hx hy⟩
    simp only [avg,of_apply,ht]
  simp [avg,hz]

theorem avg_mul (hp : 0 < p) {i j : ℕ} (hi : i ≤ s) (hj : j ≤ s) :
    avg A p s i * avg A p s j = avg A p s (min i j) := by
  rcases le_total i j with h|h
  · rw [min_eq_left h, avg_left hp h hj]
  have t (k : ℕ) : (avg A p s k)ᵀ = avg A p s k := by
    ext x y
    exact avg_sym _ _ _
  rw [min_eq_right h]
  simpa only [transpose_mul,t] using congrArg Matrix.transpose (avg_left (A:=A) hp h hi)

theorem avg_top (hs : 1 ≤ s) : avg A p s s = 1 := by
  ext x y
  simp [avg, width, agree_top hs,show s ≠ 0 by omega, Matrix.one_apply]

theorem avg_trace (k : ℕ) : (avg A p s k).trace =
    (Fintype.card A : ℝ)*p^(s-1) * (width A p s k)⁻¹ := by
  simp [trace,avg, agree_refl, Branch,Fintype.card_prod]

end PPR
