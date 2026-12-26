import Layers
import Projectors
/-! Counting independent modes through the trace of their projectors. -/
namespace PPR
open Matrix Finset
open scoped Kronecker
variable {p r s k : ℕ}

theorem count_dir (p r : ℕ) (hs : 1 ≤ s) : Fintype.card (Dir p r s) = directions p (r+s) := by
  simp only [Dir,Branch,Base,Fintype.card_prod,Fintype.card_sum,Fintype.card_fin,directions]
  rw [show r+s-1 = r+(s-1) by omega, pow_add,pow_succ]
  ring

theorem count_lag (p : ℕ) (hs : 1 ≤ s) : Fintype.card (Lag p s) = lags p s := by
  simp [Lag,Branch,lags,show s ≠ 0 by omega]

theorem count_key (p r : ℕ) (hs : 1 ≤ s) : Fintype.card (Key p r s) =
    directions p (r+s) * lags p s :=
  (Fintype.card_prod _ _).trans (congrArg₂ Nat.mul (count_dir p r hs) (count_lag p hs))

theorem trace_positive_level (A : Type) [Fintype A] [DecidableEq A]
    (hp : 0 < p) (hk : 1 ≤ k) (hks : k ≤ s) :
    (avg A p s k).trace = (Fintype.card A:ℝ) * (p:ℝ)^(k-1) := by
  rw [avg_trace,width,ite_eq_right (show k ≠ 0 by omega)]
  have he : (p:ℝ)^(s-1) = p^(k-1)*(p:ℝ)^(s-k) := by
    rw [← pow_add]
    congr 1
    omega
  rw [he]
  field_simp

theorem trace_dir (hp : 0 < p) (r : ℕ) (hk : 1 ≤ k) (hks : k ≤ s) :
    (avg (Base p r) p s k).trace = (directions p (r+k):ℝ) := by
  rw [trace_positive_level _ hp hk hks, ← count_dir p r hk]
  simp only [Dir,Branch,Fintype.card_prod,Fintype.card_fin,Nat.cast_mul,Nat.cast_pow]

theorem trace_lag (hp : 2 < p) (hks : k ≤ s) :
    (avg (Dig p) p s k).trace = (lags p k:ℝ) := by
  by_cases hk : k = 0
  · subst k
    have h := (H_pos hp s).ne'
    rw [avg_trace,width]
    simp only [ite_true,lags,Dig,Fintype.card_fin,Nat.cast_one]
    exact mul_inv_cancel₀ h
  rw [trace_positive_level _ (by omega : 0 < p) (by omega) hks]
  simp [Dig,lags,hk]

theorem lags_grow (hp : 2 < p) (hk : 1 ≤ k) :
    lags p (k-1) ≤ lags p k := by
  by_cases he : k = 1
  · subst k
    simp [lags]
    omega
  simp only [lags, show k-1 ≠ 0 by omega,show k ≠ 0 by omega,ite_false]
  exact Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by omega) (by omega))
theorem layer_rank (hp : 2 < p) (hs : 1 ≤ s) (G : Square p r s)
    (he : ∀ i j : Key p r s, ∃ e ≤ s, (∀ t ∈ Icc 1 s, agree t i.1 j.1 ↔ t ≤ e) ∧
      G i j = level r e i.2 j.2) : G.rank = target p r s := by
  have h : 0 < p := by omega
  have hg : G = ∑ t ∈ Icc 1 s, part p r s t := by
    ext i j
    obtain ⟨e,he',hc,eq⟩ := he i j
    exact eq.trans (telescope hp i j he' hc).symm
  have hr := rank_projectors s (D p r s) (L p r s) (alpha p r s) (beta p r s) G hs
    (fun _ hi _ hj => D_mul h (mem_Icc.mp hi).2 (mem_Icc.mp hj).2)
    (fun _ hi _ hj => L_mul h hi hj)
    (fun i _ j _ => commute_DL p r s i j) (D_top hs)
    (fun _ hk => alpha_pos hp _ _ (mem_Icc.mp hk).1)
    (fun k _ => beta_pos h r s k) hg
  apply Nat.cast_injective (R:=ℝ)
  rw [hr,target,Nat.cast_add,Nat.cast_sum]
  congr 1
  · rw [← one_mul (L p r s 0),← D_top (p:=p) (r:=r) hs, DL,trace_kronecker,
        trace_dir h r hs le_rfl,trace_lag hp (Nat.zero_le _)]
    simp [lags]
  apply sum_congr rfl
  intro k hk
  obtain ⟨hk,hks⟩ := mem_Icc.mp hk
  rw [mul_sub,DL,DL,trace_sub,trace_kronecker,trace_kronecker,trace_dir h r hk hks,
      trace_lag hp hks,trace_lag hp (show k-1 ≤ s by omega),Nat.cast_mul,
      Nat.cast_sub (lags_grow hp hk),mul_sub]
end PPR
