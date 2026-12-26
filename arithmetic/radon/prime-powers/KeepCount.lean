import Keep
import Counts
import Closed

/-!
Count the retained raw scores by their omitted positions. Every nonzero
direction lift removes one representative of each non-reference lag group
at its first level. Grouping the lift indices by powers of p gives the
same recurrence as full count minus rank.
-/
namespace PPR
open Finset

namespace KeepCount
variable {p r s : ℕ}

def missing (p l : ℕ) :=
  if l = 0 then 0 else ((p-1)/2) * p^(Nat.log p l) - 1

private theorem small_entries (q k : ℕ) (hk : k ≤ q) :
    (∑ j : Fin q, if j.val < k then 1 else 0 : ℕ) = k := by
  rw [Fin.sum_univ_eq_sum_range (fun i => if i < k then (1:ℕ) else 0) q,
      ← Finset.card_filter]
  have h : (range q).filter (fun i => i < k) = range k := by
    ext i
    simp only [mem_filter, mem_range]
    omega
  rw [h,card_range]

theorem missing_at_lift (ho : 2 < p) (b : Base p r) (l : Fin (p^(s-1))) :
    (∑ t : Lag p s, if ¬ keep ((b,l),t) then 1 else 0 : ℕ) = missing p l.val := by
  by_cases hl : l.val = 0
  · simp [keep, hl, missing]
  let K := p^(Nat.log p l.val)
  have hk : 0 < K := Nat.pow_pos (by omega)
  have hkl : K ≤ p^(s-1) := (Nat.pow_log_le_self p hl).trans l.isLt.le
  let ref : Lag p s := (⟨0,by omega⟩,⟨0,Nat.pow_pos (by omega)⟩)
  have hr : (∑ t : Lag p s, if t = ref then 1 else 0 : ℕ) = 1 := by simp
  have h : (∑ t : Lag p s, if ¬ keep ((b,l),t) then 1 else 0 : ℕ) + 1 =
      ((p-1)/2) * K := by
    calc
      _ = (∑ t : Lag p s, if ¬ keep ((b,l),t) then 1 else 0 : ℕ)
          + (∑ t : Lag p s, if t = ref then 1 else 0 : ℕ) := by rw [hr]
      _ = ∑ t : Lag p s, if t.2.val < K then (1:ℕ) else 0 := by
        rw [← sum_add_distrib]
        apply Finset.sum_congr rfl
        intro t _
        have ke : keep ((b,l),t) ↔ t = ref ∨ K ≤ t.2.val := by
          simp only [keep,hl,false_or,ref,Prod.ext_iff,Fin.ext_iff,K]
        by_cases ht : t = ref
        · subst t
          have hlt : ref.2.val < K := hk
          simp only [ke, true_or, not_true_eq_false, ite_false, ite_true, hlt, zero_add]
        · simp only [ke,ht,false_or,not_le,ite_false,add_zero]
      _ = _ := by
        rw [Fintype.sum_prod_type]
        simp only [small_entries _ _ hkl, Finset.sum_const, Finset.card_univ,
          Fintype.card_fin, smul_eq_mul]
  rw [missing,ite_eq_right hl,← h,Nat.add_sub_cancel]

theorem missing_total (ho : 2 < p) :
    Fintype.card {i : Key p r s // ¬keep i} =
      Fintype.card (Base p r) * ∑ l ∈ range (p^(s-1)), missing p l := by
  rw [Fintype.card_subtype,Finset.card_filter,Fintype.sum_prod_type,
      Fintype.sum_prod_type]
  calc
    _ = ∑ _b : Base p r, ∑ l : Fin (p^(s-1)), missing p l.val := by
      apply Finset.sum_congr rfl
      intro b _
      apply Finset.sum_congr rfl
      intro l _
      exact missing_at_lift ho b l
    _ = _ := by
      rw [Fin.sum_univ_eq_sum_range (missing p),Finset.sum_const,Finset.card_univ,smul_eq_mul]

theorem band (ho : 2 < p) (s : ℕ) :
    (∑ l ∈ Ico (p^s) (p^(s+1)), missing p l) =
      (p^(s+1)-p^s)*(((p-1)/2)*p^s-1) := by
  calc
    _ = ∑ _l ∈ Ico (p^s) (p^(s+1)), (((p-1)/2)*p^s-1) := by
      apply Finset.sum_congr rfl
      intro l hl
      obtain ⟨hlo,hhi⟩ := mem_Ico.mp hl
      have hpos : 0 < l := lt_of_lt_of_le (Nat.pow_pos (by omega)) hlo
      rw [missing,ite_eq_right hpos.ne',Nat.log_eq_of_pow_le_of_lt_pow hlo hhi]
    _ = _ := by rw [sum_const,Nat.card_Ico,smul_eq_mul]

theorem missing_gap (ho : 2 < p) (hs : 1 ≤ s) (r : ℕ) :
    (↑(Fintype.card (Base p r) * ∑ l ∈ range (p^(s-1)), missing p l) : ℤ) =
      (↑(directions p (r+s) * lags p s):ℤ) - target p r s := by
  induction s, hs using Nat.le_induction with
  | base => simp [Closed.first ho, missing]
  | succ s hs ih =>
    have mono : p^(s-1) ≤ p^s := Nat.pow_le_pow_right (by omega) (by omega)
    have one : 1 ≤ ((p-1)/2)*p^(s-1) :=
      Nat.mul_pos (show 0 < (p-1)/2 by omega) (Nat.pow_pos (by omega))
    rw [Nat.add_sub_cancel, ← Finset.sum_range_add_sum_Ico (missing p) mono,
        Nat.mul_add, Nat.cast_add, ih, Closed.increment ho hs]
    congr 1
    have e : (∑ l ∈ Ico (p^(s-1)) (p^s), missing p l) =
        (p^s-p^(s-1))*(((p-1)/2)*p^(s-1)-1) := by
      simpa only [Nat.sub_add_cancel hs] using band ho (s-1)
    have dir (t : ℕ) (ht : 1 ≤ t) :
        directions p (r+t) = Fintype.card (Base p r) * p^(t-1) := by
      rw [← count_dir p r ht]
      simp [Dir,Branch]
    rw [e,dir (s+1) (by omega),dir s hs,Nat.add_sub_cancel,
      lags,ite_eq_right (by omega : s ≠ 0)]
    push_cast [Nat.cast_sub mono,Nat.cast_sub one]
    ring
end KeepCount

theorem count_retained {p r s : ℕ} (_hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s) :
    Fintype.card (Retained p r s) = target p r s := by
  have gap := KeepCount.missing_gap ho hs r
  rw [← KeepCount.missing_total ho, Fintype.card_subtype_compl, count_key p r hs] at gap
  have le : Fintype.card (Retained p r s) ≤ directions p (r+s)*lags p s := by
    rw [← count_key p r hs]
    exact Fintype.card_subtype_le _
  unfold Retained at le ⊢
  omega

end PPR
