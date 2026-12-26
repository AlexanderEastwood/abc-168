import Tensor

/-!
# Local support for a nested Gram decomposition

The lower layers E are cumulative. Their successive differences are
eigenspaces with strictly positive tail weights. The upper contrasts Q-P
have disjoint ranges and carry their individual weights. No orthogonality
or symmetry hypothesis is needed for this algebraic support calculation.
-/
namespace CR
open Matrix Finset
noncomputable section

variable {X Y : Type*} [Fintype X] [Fintype Y]

/-- The coarser operator is unchanged after multiplying in either order. -/
def Coarse (A B : Matrix X X ℝ) := A * B = A ∧ B * A = A

theorem Coarse.trans {A B C : Matrix X X ℝ} (h : Coarse A B) (g : Coarse B C) :
    Coarse A C := by
  constructor
  · calc
      A * C = (A * B) * C := by rw [h.1]
      _ = A := by rw [Matrix.mul_assoc,g.1,h.1]
  · calc
      C * A = C * (B * A) := by rw [h.2]
      _ = A := by rw [← Matrix.mul_assoc,g.2,h.2]

structure LocalChain (a n : ℕ) (E P Q : ℕ → Matrix X X ℝ) : Prop where
  base : E a = P a
  nested : ∀ i j, i ≤ j → j ≤ a → Coarse (E i) (E j)
  lower : ∀ i ∈ Icc a n, Coarse (P i) (P i)
  upper : ∀ i ∈ Icc a n, Coarse (Q i) (Q i)
  within : ∀ i ∈ Icc a n, Coarse (P i) (Q i)
  across : ∀ i ∈ Icc a n, ∀ j ∈ Icc a n, i < j → Coarse (Q i) (P j)

def localProj (a n : ℕ) (E P Q : ℕ → Matrix X X ℝ) :=
  E a + ∑ k ∈ Icc a n, (Q k - P k)

variable {a n : ℕ} {E P Q : ℕ → Matrix X X ℝ}

namespace LocalChain

theorem coarseP (h : LocalChain a n E P Q) {i k : ℕ} (hi : i ≤ a) (hk : k ∈ Icc a n) :
    Coarse (E i) (P k) := by
  refine (h.nested i a hi le_rfl).trans ?_
  rw [h.base]
  obtain ⟨hak,hkn⟩ := mem_Icc.mp hk
  rcases hak.eq_or_lt with rfl | ht
  · exact h.lower _ hk
  · have ha := mem_Icc.mpr ⟨le_refl a,hak.trans hkn⟩
    exact (h.within a ha).trans (h.across a ha k hk ht)

theorem orth (h : LocalChain a n E P Q) {i k : ℕ} (hi : i ≤ a) (hk : k ∈ Icc a n) :
    E i * (Q k - P k) = 0 ∧ (Q k - P k) * E i = 0 := by
  have p := h.coarseP hi hk
  have q := p.trans (h.within k hk)
  rw [Matrix.mul_sub,Matrix.sub_mul,p.1,p.2,q.1,q.2,sub_self]
  exact ⟨rfl,rfl⟩

theorem disjoint (h : LocalChain a n E P Q)
    {i j : ℕ} (hi : i ∈ Icc a n) (hj : j ∈ Icc a n) (ht : i < j) :
    (Q i - P i) * (Q j - P j) = 0 ∧ (Q j - P j) * (Q i - P i) = 0 := by
  have qp := h.across i hi j hj ht
  have pp := (h.within i hi).trans qp
  have qq := qp.trans (h.within j hj)
  have pq := pp.trans (h.within j hj)
  simp only [Matrix.mul_sub,Matrix.sub_mul,qp.1,qp.2,pp.1,pp.2,qq.1,qq.2,pq.1,pq.2,sub_self]
  trivial

theorem contrast (h : LocalChain a n E P Q)
    {i j : ℕ} (hi : i ∈ Icc a n) (hj : j ∈ Icc a n) :
    (Q i - P i) * (Q j - P j) = if i = j then Q j - P j else 0 := by
  rcases lt_trichotomy i j with ht | rfl | ht
  · rw [ite_eq_right ht.ne]
    exact (h.disjoint hi hj ht).1
  · have p := h.within i hi
    simp only [ite_true, Matrix.mul_sub, Matrix.sub_mul,(h.lower i hi).1,(h.upper i hi).1,
      p.1,p.2,sub_self,sub_zero]
  · rw [ite_eq_right ht.ne']
    exact (h.disjoint hj hi ht).2

theorem fixes (h : LocalChain a n E P Q) (α β : ℕ → ℝ) {G : Matrix X X ℝ}
    (hG : G = (∑ i ∈ Icc 0 a, α i • E i) + ∑ i ∈ Icc a n, β i • (Q i - P i)) :
    localProj a n E P Q * G = G := by
  rw [hG,Matrix.mul_add,Matrix.mul_sum,Matrix.mul_sum]
  congr 1
  · apply Finset.sum_congr rfl
    intro j hj
    have hja := (mem_Icc.mp hj).2
    rw [Matrix.mul_smul,localProj,Matrix.add_mul,(h.nested j a hja le_rfl).2,
      Matrix.sum_mul,Finset.sum_eq_zero (fun k hk => (h.orth hja hk).2),add_zero]
  · apply Finset.sum_congr rfl
    intro j hj
    rw [Matrix.mul_smul,localProj,Matrix.add_mul,(h.orth le_rfl hj).1,zero_add,
      Matrix.sum_mul,Finset.sum_eq_single_of_mem j hj,h.contrast hj hj,ite_eq_left rfl]
    intro k hk hkj
    rw [h.contrast hk hj,ite_eq_right hkj]

private theorem factor_layer (_h : LocalChain a n E P Q) (α β : ℕ → ℝ)
    {G : Matrix X X ℝ} (hα : ∀ i ∈ Icc 0 a, 0 < α i)
    (hG : G = (∑ i ∈ Icc 0 a, α i • E i) + ∑ i ∈ Icc a n, β i • (Q i - P i))
    {k : ℕ} (hk : k ≤ a) (F : Matrix X X ℝ)
    (low : ∀ i ≤ a, E i * F = if k ≤ i then F else 0)
    (high : ∀ i ∈ Icc a n, (Q i - P i) * F = 0) :
    ∃ W : Matrix X X ℝ, G * W = F := by
  let w := fun i => if k ≤ i then α i else 0
  have hw : 0 < ∑ i ∈ Icc 0 a, w i := by
    have hm : k ∈ Icc 0 a := mem_Icc.mpr ⟨Nat.zero_le k,hk⟩
    refine Finset.sum_pos' (fun i hi => ?_) ⟨k,hm,?_⟩
    · dsimp [w]
      split
      · exact (hα i hi).le
      · exact le_rfl
    · simpa [w] using hα k hm
  have hf : G * F = (∑ i ∈ Icc 0 a, w i) • F := by
    rw [hG,Matrix.add_mul,Matrix.sum_mul,Matrix.sum_mul,Finset.sum_smul]
    have hz : ∀ i ∈ Icc a n, β i • (Q i - P i) * F = 0 := by
      intro i hi
      rw [Matrix.smul_mul,high i hi,smul_zero]
    rw [Finset.sum_eq_zero hz,add_zero]
    apply Finset.sum_congr rfl
    intro i hi
    rw [Matrix.smul_mul,low i (mem_Icc.mp hi).2]
    by_cases e : k ≤ i <;> simp [w,e]
  exact ⟨(∑ i ∈ Icc 0 a, w i)⁻¹ • F, by
    rw [Matrix.mul_smul,hf,smul_smul,inv_mul_cancel₀ hw.ne',one_smul]⟩

private theorem factor_base (h : LocalChain a n E P Q) (α β : ℕ → ℝ)
    {G : Matrix X X ℝ} (hα : ∀ i ∈ Icc 0 a, 0 < α i)
    (hG : G = (∑ i ∈ Icc 0 a, α i • E i) + ∑ i ∈ Icc a n, β i • (Q i - P i))
    {k : ℕ} (hk : k ≤ a) :
    ∃ W : Matrix X X ℝ, G * W = E k := by
  induction k with
  | zero =>
    apply h.factor_layer α β hα hG hk
    · intro i hi
      rw [(h.nested 0 i (Nat.zero_le i) hi).2,ite_eq_left (Nat.zero_le i)]
    · exact fun i hi => (h.orth hk hi).2
  | succ k ih =>
    have hka : k ≤ a := by omega
    obtain ⟨U,hu⟩ := ih hka
    have diff : ∃ V : Matrix X X ℝ, G * V = E (k+1) - E k := by
      apply h.factor_layer α β hα hG hk
      · intro i hi
        rw [Matrix.mul_sub]
        by_cases e : k+1 ≤ i
        · rw [ite_eq_left e,(h.nested (k+1) i e hi).2,(h.nested k i (by omega) hi).2]
        · rw [ite_eq_right e,(h.nested i (k+1) (by omega) hk).1,
            (h.nested i k (by omega) hka).1,sub_self]
      · intro i hi
        rw [Matrix.mul_sub,(h.orth hk hi).2,(h.orth hka hi).2,sub_self]
    obtain ⟨V,hv⟩ := diff
    exact ⟨V + U,by rw [Matrix.mul_add,hv,hu,sub_add_cancel]⟩

theorem support (h : LocalChain a n E P Q) (α β : ℕ → ℝ)
    {G : Matrix X X ℝ} (hα : ∀ i ∈ Icc 0 a, 0 < α i) (hβ : ∀ i ∈ Icc a n, 0 < β i)
    (hG : G = (∑ i ∈ Icc 0 a, α i • E i) + ∑ i ∈ Icc a n, β i • (Q i - P i)) :
    Support G (localProj a n E P Q) := by
  have hd (k : ℕ) (hk : k ∈ Icc a n) :
      G * (Q k - P k) = β k • (Q k - P k) := by
    have hz : ∀ i ∈ Icc 0 a, α i • E i * (Q k - P k) = 0 := by
      intro i hi
      rw [Matrix.smul_mul,(h.orth (mem_Icc.mp hi).2 hk).1,smul_zero]
    rw [hG,Matrix.add_mul,Matrix.sum_mul,Finset.sum_eq_zero hz,zero_add,Matrix.sum_mul,
        Finset.sum_eq_single_of_mem k hk,Matrix.smul_mul,h.contrast hk hk,ite_eq_left rfl]
    intro i hi hik
    rw [Matrix.smul_mul,h.contrast hi hk,ite_eq_right hik,smul_zero]
  obtain ⟨W,hW⟩ := h.factor_base α β hα hG (le_refl a)
  refine ⟨h.fixes α β hG, W + ∑ k ∈ Icc a n, (β k)⁻¹ • (Q k - P k), ?_⟩
  rw [Matrix.mul_add,hW,Matrix.mul_sum,localProj]
  congr 1
  apply Finset.sum_congr rfl
  intro k hk
  rw [Matrix.mul_smul,hd k hk,smul_smul,inv_mul_cancel₀ (hβ k hk).ne',one_smul]

end LocalChain

namespace Support

variable {B : Matrix X Y ℝ} {M U S : Matrix X X ℝ} {T : Matrix Y Y ℝ}

theorem of_gram (h : Support (B * Bᵀ) U) : Support B U := by
  classical
  obtain ⟨W,hW⟩ := h.factor
  refine ⟨?_,Bᵀ * W,by rw [← Matrix.mul_assoc,hW]⟩
  have e : (U - 1) * B = 0 := by
    apply (Matrix.mul_self_mul_conjTranspose_eq_zero B (U-1)).mp
    rw [Matrix.conjTranspose_eq_transpose_of_trivial,Matrix.sub_mul,h.fixes,
      Matrix.one_mul,sub_self]
  rw [Matrix.sub_mul,Matrix.one_mul,sub_eq_zero] at e
  exact e

theorem mean_local (h : Support B (localProj a n E P Q))
    (hc : LocalChain a n E P Q) (he : M * E a = E a)
    (hd : ∀ k ∈ Icc a n, M * P k = M * Q k) :
    Support (M * B) (E a) := by
  have hz : M * localProj a n E P Q = E a := by
    rw [localProj,Matrix.mul_add,he,Matrix.mul_sum,
      Finset.sum_eq_zero (fun k hk => by rw [Matrix.mul_sub,hd k hk,sub_self]),add_zero]
  have hb : M * B = E a * B := by
    calc
      M * B = M * (localProj a n E P Q * B) := by rw [h.fixes]
      _ = E a * B := by rw [← Matrix.mul_assoc,hz]
  obtain ⟨W,hW⟩ := h.factor
  refine ⟨?_,W,by rw [Matrix.mul_assoc,hW,hz]⟩
  rw [hb,← Matrix.mul_assoc,(hc.nested a a le_rfl le_rfl).1]

theorem rank_local (h : Support B (localProj a n E P Q)) :
    (B.rank : ℝ) = (E a).trace + ∑ k ∈ Icc a n, ((Q k).trace - (P k).trace) := by
  simp only [h.rank_trace,localProj,Matrix.trace_add,Matrix.trace_sum,Matrix.trace_sub]

variable [DecidableEq X]

/-- Equivariance of B suffices. In particular U need not commute with S. -/
theorem even_of_action (h : Support B U) (hs : S * S = 1) (ht : S * B = B * T) :
    Support (evenPart S B) (evenPart S U) := by
  have e : U * evenPart S B = evenPart S B := by
    rw [evenPart_eq,Matrix.mul_smul,Matrix.mul_add,h.fixes,
      ht,← Matrix.mul_assoc,h.fixes]
  have f : S * evenPart S B = evenPart S B := by
    rw [evenPart_eq,Matrix.mul_smul,Matrix.mul_add,
      ← Matrix.mul_assoc,hs,Matrix.one_mul,add_comm]
  obtain ⟨W,hW⟩ := h.factor
  refine ⟨?_,W,by rw [evenPart,Matrix.mul_assoc,hW,evenPart]⟩
  rw [evenPart_eq S U,Matrix.smul_mul,Matrix.add_mul,e,Matrix.mul_assoc,e,f,
    ← two_smul ℝ,smul_smul]
  norm_num

theorem signed_of_action (h : Support B U) (hs : S * S = 1) (ht : S * B = B * T) :
    2 * ((evenPart S B).rank : ℝ) - B.rank = (S * U).trace := by
  rw [(h.even_of_action hs ht).rank_trace,h.rank_trace,evenPart_eq,
    Matrix.trace_smul,Matrix.trace_add,smul_eq_mul]
  ring

theorem signed_local (h : Support B (localProj a n E P Q))
    (hs : S * S = 1) (ht : S * B = B * T) (he : S * E a = E a) :
    2 * ((evenPart S B).rank : ℝ) - B.rank =
      (E a).trace + ∑ k ∈ Icc a n, ((S * Q k).trace - (S * P k).trace) := by
  simp only [h.signed_of_action hs ht,localProj,Matrix.mul_add,he,Matrix.mul_sum,
    Matrix.mul_sub,Matrix.trace_add,Matrix.trace_sum,Matrix.trace_sub]

end Support
end
end CR
