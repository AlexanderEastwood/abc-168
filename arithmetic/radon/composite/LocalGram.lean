import LocalDefs

/-! Exact local Gram expansion. Supports repeated factors and p = 2. -/
noncomputable section
namespace CR
open Matrix Finset
variable {p n r e : ℕ}

private theorem factor_out (hp : p.Prime) (he : e ≤ n) {a : ℕ}
    (hg : (p^n).gcd a = p^r) (x : ℕ) :
    p^e ∣ a*x ↔ p^(e-r) ∣ x := by
  have eq : p^e ∣ a*x ↔ p^e ∣ p^r*x := by
    rw [← hg, ← Nat.gcd_mul_right]
    exact ⟨fun h => Nat.dvd_gcd (dvd_mul_of_dvd_left (pow_dvd_pow _ he) _) h,
      fun h => h.trans (Nat.gcd_dvd_right _ _)⟩
  rw [eq]
  by_cases l : e ≤ r
  · exact iff_of_true (dvd_mul_of_dvd_left (pow_dvd_pow _ l) _) (by simp [Nat.sub_eq_zero_of_le l])
  calc
    _ ↔ p^(e-r)*p^r ∣ x*p^r := by rw [Nat.pow_sub_mul_pow p (by omega : r ≤ e),mul_comm x]
    _ ↔ _ := Nat.mul_dvd_mul_iff_right (Nat.pow_pos hp.pos)

def scalar (r k : ℕ) (v w : Normal (p^n)) : ℝ :=
  if p^(k-r) ∣ (v.val.1-w.val.1).val ∧ p^(k-r) ∣ (v.val.2-w.val.2).val then
    (p:ℝ)^k else 0

def step (p n r k : ℕ) : Operator (p^n) :=
  Matrix.of fun v w =>
    if p^k ∣ (det v.val w.val).val then
      scalar r k v w - (if k=0 then 0 else scalar r (k-1) v w)
    else 0

private theorem telescope (f : ℕ → ℝ) (e : ℕ) :
    ∑ i ∈ Icc 0 e, (f i - (if i=0 then 0 else f (i-1))) = f e := by
  induction e with
  | zero => simp
  | succ e ih =>
    rw [show Icc 0 (e+1) = insert (e+1) (Icc 0 e) from by
      ext i; simp only [mem_Icc, mem_insert]; omega, sum_insert (by simp),ih]
    simp

private theorem step_sum (hp : p.Prime) (r : ℕ) (v w : Normal (p^n)) (he : e ≤ n)
    (heq : (p^n).gcd (det v.val w.val).val = p^e) :
    (∑ i ∈ Icc 0 n, step p n r i) v w = scalar r e v w := by
  have he' (i : ℕ) (hi : i ∈ Icc 0 n) :
      p^i ∣ (det v.val w.val).val ↔ i ≤ e := by
    rw [← Nat.pow_dvd_pow_iff_le_right hp.one_lt, ← heq]
    exact ⟨Nat.dvd_gcd (pow_dvd_pow _ (mem_Icc.mp hi).2), fun h => h.trans (Nat.gcd_dvd_right _ _)⟩
  rw [Matrix.sum_apply,← Finset.sum_subset (show Icc 0 e ⊆ Icc 0 n by
    intro i h; exact mem_Icc.mpr ⟨Nat.zero_le _, (mem_Icc.mp h).2.trans he⟩)
    (by intro i hi h; simp [step,he' i hi,show ¬i≤e by simpa using h])]
  refine Eq.trans ?_ (telescope (fun i => scalar r i v w) e)
  apply Finset.sum_congr rfl
  intro i hi
  have hi' := mem_Icc.mpr (And.intro (Nat.zero_le i) ((mem_Icc.mp hi).2.trans he))
  simp only [step,of_apply,ite_eq_left ((he' i hi').mpr (mem_Icc.mp hi).2)]

theorem gram_steps [NeZero p] (hp : p.Prime) (h : ZMod (p^n))
    (hg : (p^n).gcd h.val = p^r) :
    B h * (B h)ᵀ = ∑ k ∈ Icc 0 n, step p n r k := by
  ext v w
  obtain ⟨e,he,hg'⟩ := gcd_power hp (n:=p^n) (m:=n) rfl (det v.val w.val).val
  rw [step_sum hp r v w he hg',mul_apply]
  simp only [transpose_apply,B,of_apply]
  rw [CR.intersect v.property w.val h h,hg',← mul_sub,← mul_sub,ZMod.val_mul,ZMod.val_mul]
  simp only [Nat.dvd_mod_iff (pow_dvd_pow p he),factor_out hp he hg,Nat.cast_pow,scalar]
end CR
