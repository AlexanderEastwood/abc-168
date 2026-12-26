import LocalChain

/-!
Traces with and without the simultaneous sign change. A class is fixed
by negation exactly when its scalar modulus divides two. This also covers
the first binary digit.
-/

noncomputable section
namespace CR
open Matrix Finset
variable {p n k j : ℕ} [NeZero p]

def count (p n k j : ℕ) := size p n 0 0 / size p n k j
def signed (p n k j : ℕ) : ℝ := if p^j ∣ 2 then count p n k j else 0

theorem normal_card (hp : p.Prime) (hn : 1 ≤ n) :
    (Fintype.card (Normal (p^n)):ℝ) = size p n 0 0 := by
  simpa [size] using normal_total hp hn

private theorem trace_const (hp : p.Prime) (hn : 1 ≤ n) (A : Operator (p^n)) (a : ℝ)
    (h : ∀ v, A v v = a) : Matrix.trace A = size p n 0 0 * a := by
  simp [Matrix.trace,Matrix.diag_apply,h,normal_card hp hn]

theorem avg_trace (hp : p.Prime) (hn : 1 ≤ n) (hjk : j ≤ k) (hkn : k ≤ n) :
    Matrix.trace (avg p n k j) = count p n k j := by
  rw [count,div_eq_mul_inv]
  apply trace_const hp hn
  intro v
  have h : closeAt p k j v v := Layer.agree (hk:=hkn) hjk rfl
  simp [avg,h]

theorem flip_close (hjk : j ≤ k) (hkn : k ≤ n) (v : Normal (p^n)) :
    closeAt p k j (act (-1) v) v ↔ p^j ∣ 2 := by
  rw [Layer.rel hkn hjk]
  have hu : ∃ u : (ZMod (p^n))ˣ, Layer.drop p hkn v =
      Layer.drop p hkn (act u (act (-1) v)) := by
    exact ⟨-1,by rw [act_mul,neg_mul_neg,one_mul,act_one]⟩
  rw [and_iff_right hu, Layer.drop_act]
  have free (w : Normal (p^j)) (u : (ZMod (p^j))ˣ) : act u w = w ↔ u = 1 := by
    constructor
    · intro h
      exact free_action w (h.trans (act_one w).symm)
    · rintro rfl
      exact act_one w
  rw [free,← Units.val_inj,← ZMod.natCast_eq_zero_iff]
  change Layer.reduce p (hjk.trans hkn) ((-1 : (ZMod (p^n))ˣ).val) = _ ↔ _
  rw [Units.val_neg,Units.val_one,map_neg,map_one,Units.val_one,Nat.cast_ofNat]
  constructor <;> intro h <;> linear_combination -h

theorem flip_trace (hp : p.Prime) (hn : 1 ≤ n) (hjk : j ≤ k) (hkn : k ≤ n) :
    Matrix.trace (flip (p^n) * avg p n k j) = signed p n k j := by
  let a : ℝ := if p^j ∣ 2 then (size p n k j)⁻¹ else 0
  have hd (v : Normal (p^n)) : (flip (p^n) * avg p n k j) v v = a := by
    rw [flip,perm_apply]
    simp only [avg,of_apply,flip_close hjk hkn,a]
  rw [trace_const hp hn _ a hd]
  simp [a,signed,count,div_eq_mul_inv,mul_ite]

end CR
#print axioms CR.avg_trace
#print axioms CR.flip_trace
