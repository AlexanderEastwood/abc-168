import Averages
/-! Commuting direction and lag averages, and positive level coefficients. -/
noncomputable section
namespace PPR
open Matrix Finset
open scoped Kronecker

abbrev Dig (p : ℕ) := Fin ((p-1)/2)
abbrev Square (p r s : ℕ) := Matrix (Key p r s) (Key p r s) ℝ
def D (p r s k : ℕ) : Square p r s :=
  avg (Base p r) p s k ⊗ₖ (1 : Matrix (Lag p s) (Lag p s) ℝ)
def L (p r s k : ℕ) : Square p r s :=
  (1 : Matrix (Dir p r s) (Dir p r s) ℝ) ⊗ₖ avg (Dig p) p s k

variable {p r s : ℕ}

theorem D_mul (hp : 0 < p) {i j : ℕ} (hi : i ≤ s) (hj : j ≤ s) :
    D p r s i * D p r s j = D p r s (min i j) := by
  unfold D
  rw [← mul_kronecker_mul,avg_mul hp hi hj,one_mul]

theorem L_mul (hp : 0 < p) {i j : ℕ} (hi : i ≤ s) (hj : j ≤ s) :
    L p r s i * L p r s j = L p r s (min i j) := by
  unfold L
  rw [← mul_kronecker_mul,avg_mul hp hi hj,one_mul]

theorem DL (p r s i j : ℕ) : D p r s i * L p r s j =
    avg (Base p r) p s i ⊗ₖ avg (Dig p) p s j := by
  unfold D L
  rw [← mul_kronecker_mul,one_mul,mul_one]

theorem commute_DL (p r s i j : ℕ) : D p r s i * L p r s j = L p r s j * D p r s i := by
  rw [DL]
  unfold D L
  rw [← mul_kronecker_mul,one_mul,mul_one]

theorem D_top (hs : 1 ≤ s) : D p r s s = 1 := by
  unfold D
  rw [avg_top hs,one_kronecker_one]

def H (p s : ℕ) : ℝ := (↑((p-1)/2 : ℕ) : ℝ) * (p:ℝ)^(s-1)
def W (p s k : ℕ) : ℝ := (p:ℝ)^(s-k)
def C (p r k : ℕ) : ℝ := (p:ℝ)^(r+k)
def beta (p r s k : ℕ) : ℝ := 2 * C p r k * W p s k ^ 2
def alpha (p r s k : ℕ) : ℝ :=
  if k = 1 then
    4 * C p r k * W p s k * H p s + beta p r s k
  else
    4 * (C p r k - C p r (k-1)) * W p s k * H p s

theorem H_pos (hp : 2 < p) (s : ℕ) : 0 < H p s := by
  have : 0 < (p-1)/2 := by omega
  unfold H
  positivity

theorem W_pos (hp : 0 < p) (s k : ℕ) : 0 < W p s k := by unfold W; positivity

theorem beta_pos (hp : 0 < p) (r s k : ℕ) : 0 < beta p r s k := by
  unfold beta C W
  positivity

theorem alpha_pos (hp : 2 < p) (r s : ℕ) {k : ℕ} (hk : 1 ≤ k) :
    0 < alpha p r s k := by
  have h := H_pos hp s
  have w := W_pos (by omega : 0 < p) s k
  have b := beta_pos (by omega : 0 < p) r s k
  have c : 0 < C p r k := by unfold C; positivity
  have c' : 0 < C p r k - C p r (k-1) := by
    exact sub_pos.mpr (pow_lt_pow_right₀ (by exact_mod_cast (by omega : 1 < p) : 1 < (p:ℝ))
      (by omega : r+(k-1) < r+k))
  unfold alpha
  split <;> positivity

def part (p r s k : ℕ) :=
  D p r s k * (alpha p r s k • L p r s 0 + beta p r s k • (L p r s k - L p r s (k-1)))

theorem part_apply (i j : Key p r s) (k : ℕ) :
    part p r s k i j =
      avg (Base p r) p s k i.1 j.1 *
       (alpha p r s k * avg (Dig p) p s 0 i.2 j.2 +
        beta p r s k * (avg (Dig p) p s k i.2 j.2 - avg (Dig p) p s (k-1) i.2 j.2)) := by
  unfold part
  rw [mul_add,Matrix.mul_smul,Matrix.mul_smul,mul_sub,DL,DL,DL]
  simp only [Matrix.add_apply, Matrix.sub_apply,Matrix.smul_apply, smul_eq_mul,kroneckerMap_apply]
  ring

theorem lag_mean (a b : Lag p s) : avg (Dig p) p s 0 a b = (H p s)⁻¹ := by
  simp [avg,width,agree,Dig,H]

theorem avg_pos {A : Type} [Fintype A] [DecidableEq A] (a b : Branch A p s)
    {k : ℕ} (h : 1 ≤ k) :
    avg A p s k a b = (if agree k a b then (1:ℝ) else 0) / W p s k := by
  simp [avg,width,W,show k ≠ 0 by omega, ite_div]
private theorem contrast_calc (c d h w v x y : ℝ) (hh : h ≠ 0) (hw : w ≠ 0) (hv : v ≠ 0)
    (eq : c*w=d*v) :
    1/w * (4*(c-d)*w*h*h⁻¹ + 2*c*w^2*(x/w-y/v)) = c*(4+2*x)-d*(4+2*y) := by
  rw [mul_assoc _ h, mul_inv_cancel₀ hh,mul_one]
  have e : c * w / v = d := (div_eq_iff hv).mpr eq
  calc
    _ = c*(4+2*x)-d*4-2*y*(c*w/v) := by field_simp; ring
    _ = _ := by rw [e]; ring

theorem part_increment (hp : 2 < p) (i j : Key p r s) {k : ℕ} (hk : k ∈ Icc 1 s) :
    part p r s k i j = if agree k i.1 j.1 then
      level r k i.2 j.2 - level r (k-1) i.2 j.2 else 0 := by
  have h := mem_Icc.mp hk
  rw [part_apply,avg_pos _ _ h.1,lag_mean,avg_pos _ _ h.1]
  by_cases ha : agree k i.1 j.1
  · rw [ite_eq_left ha, ite_eq_left ha]
    have hH := (H_pos hp s).ne'
    have hW := (W_pos (by omega : 0 < p) s k).ne'
    by_cases he : k = 1
    · subst k
      rw [show 1-1=0 by rfl,lag_mean]
      simp only [alpha,ite_true,beta, level, show (1:ℕ) ≠ 0 by decide, ite_false]
      change _ = C p r 1 * _ - 0
      field_simp
      ring
    · have hK : 1 ≤ k-1 := by omega
      rw [avg_pos _ _ hK]
      have hW' := (W_pos (by omega : 0 < p) s (k-1)).ne'
      have eq : C p r k * W p s k = C p r (k-1) * W p s (k-1) := by
        unfold C W
        rw [← pow_add,← pow_add]
        congr 1; omega
      simp only [alpha,he,ite_false,beta,level,show k ≠ 0 by omega,show k-1 ≠ 0 by omega]
      exact contrast_calc _ _ _ _ _ _ _ hH hW hW' eq
  simp [ha]

private theorem increments (f : ℕ → ℝ) (e : ℕ) :
    (∑ k ∈ Icc 1 e, (f k - f (k-1))) = f e - f 0 := by
  induction e with
  | zero => simp
  | succ e ih =>
    rw [show Icc 1 (e+1) = insert (e+1) (Icc 1 e) from by
      ext i; simp only [mem_Icc, mem_insert]; omega, sum_insert (by simp),ih]
    simp
theorem telescope (hp : 2 < p) (i j : Key p r s) {e : ℕ} (he : e ≤ s)
    (hc : ∀ k ∈ Icc 1 s, agree k i.1 j.1 ↔ k ≤ e) :
    (∑ k ∈ Icc 1 s, part p r s k) i j = level r e i.2 j.2 := by
  rw [Matrix.sum_apply, ← sum_subset (show Icc 1 e ⊆ Icc 1 s by
      intro k hk; simp only [mem_Icc] at *; omega) (by
        intro k hk hke
        rw [part_increment hp i j hk, ite_eq_right ((hc k hk).not.mpr
          (fun h => hke (mem_Icc.mpr ⟨(mem_Icc.mp hk).1,h⟩)))])]
  calc
    _ = ∑ k ∈ Icc 1 e, (level r k i.2 j.2 - level r (k-1) i.2 j.2) := by
      apply sum_congr rfl
      intro k hk
      have h := mem_Icc.mp hk
      have hm := mem_Icc.mpr (And.intro h.1 (h.2.trans he))
      rw [part_increment hp i j hm,ite_eq_left ((hc k hm).mpr h.2)]
    _ = _ := by
      rw [increments (fun k => level r k i.2 j.2) e]
      simp [level]
end PPR
