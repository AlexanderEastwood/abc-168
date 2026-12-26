import LocalDefs
import LocalCount
import LocalProject

/-!
# Congruences on primitive pairs

The determinant test is exactly equality up to a unit after reduction.
A second, possibly coarser test asks for full coordinate equality.
The resulting partitions are nested when both depths increase.
-/

namespace CR
noncomputable section
open Matrix Finset
variable {p n k j : ℕ} [NeZero p]

namespace Layer

def reduce (p : ℕ) {n k : ℕ} (hk : k ≤ n) : ZMod (p^n) →+* ZMod (p^k) :=
  ZMod.castHom (Nat.pow_dvd_pow p hk) _

def drop (p : ℕ) {n k : ℕ} (hk : k ≤ n) (v : Normal (p^n)) : Normal (p^k) :=
  ⟨(reduce p hk v.val.1, reduce p hk v.val.2), IsCoprime.map v.property (reduce p hk)⟩

omit [NeZero p] in
theorem drop_act (hk : k ≤ n) (u : (ZMod (p^n))ˣ) (v : Normal (p^n)) :
    drop p hk (act u v) = act (ZMod.unitsMap (Nat.pow_dvd_pow p hk) u) (drop p hk v) := by
  apply Subtype.ext
  apply Prod.ext <;> simp only [drop,act,scale,map_mul] <;> rfl

theorem zero (hk : k ≤ n) (t : ZMod (p^n)) :
    p^k ∣ t.val ↔ reduce p hk t = 0 := by
  rw [← ZMod.natCast_eq_zero_iff,← map_natCast (reduce p hk),ZMod.natCast_zmod_val]

theorem coords (hk : k ≤ n) (v w : Normal (p^n)) :
    (p^k ∣ (v.val.1-w.val.1).val ∧ p^k ∣ (v.val.2-w.val.2).val) ↔
      drop p hk v = drop p hk w := by
  rw [zero hk, zero hk, map_sub,map_sub,sub_eq_zero,sub_eq_zero,Subtype.ext_iff]
  simp only [drop,Prod.mk.injEq]

theorem direction (hk : k ≤ n) (v w : Normal (p^n)) :
    p^k ∣ (det v.val w.val).val ↔
      ∃ u : (ZMod (p^n))ˣ, drop p hk w = drop p hk (act u v) := by
  rw [zero hk]
  have h : reduce p hk (det v.val w.val) = det (drop p hk v).val (drop p hk w).val := by
    simp only [det,drop,map_mul,map_sub]
  rw [h,det_iff (drop p hk v).property (drop p hk w).property]
  constructor
  · rintro ⟨u,hu⟩
    obtain ⟨a,ha⟩ := ZMod.unitsMap_surjective (Nat.pow_dvd_pow p hk) u
    exact ⟨a,by rw [drop_act,ha]; exact Subtype.ext hu⟩
  · rintro ⟨u,hu⟩
    rw [drop_act] at hu
    exact ⟨_,congrArg Subtype.val hu⟩

theorem rel (hk : k ≤ n) (hj : j ≤ k) (v w : Normal (p^n)) :
    closeAt p k j v w ↔
      (∃ u : (ZMod (p^n))ˣ, drop p hk w = drop p hk (act u v)) ∧
        drop p (hj.trans hk) v = drop p (hj.trans hk) w := by
  rw [closeAt,coords (hj.trans hk),direction hk]

omit [NeZero p] in
theorem act_eq {hk : k ≤ n} {v w : Normal (p^n)}
    (h : drop p hk v = drop p hk w) (u : (ZMod (p^n))ˣ) :
    drop p hk (act u v) = drop p hk (act u w) := by
  rw [drop_act,drop_act,h]

theorem agree {hk : k ≤ n} (hj : j ≤ k) {v w : Normal (p^n)}
    (h : drop p hk v = drop p hk w) : closeAt p k j v w := by
  have e := (coords hk v w).mpr h
  rw [closeAt,direction hk]
  exact ⟨⟨1,by rw [act_one,h]⟩,dvd_trans (Nat.pow_dvd_pow p hj) e.1,
    dvd_trans (Nat.pow_dvd_pow p hj) e.2⟩

theorem symm (hk : k ≤ n) (hj : j ≤ k) {v w : Normal (p^n)}
    (h : closeAt p k j v w) : closeAt p k j w v := by
  obtain ⟨⟨u,h₁⟩,h₂⟩ := (rel hk hj v w).mp h
  refine (rel hk hj w v).mpr ⟨⟨u⁻¹,?_⟩,h₂.symm⟩
  simpa only [act_mul,inv_mul_cancel,act_one] using (act_eq h₁ u⁻¹).symm

theorem trans (hk : k ≤ n) (hj : j ≤ k) {v w z : Normal (p^n)}
    (h : closeAt p k j v w) (g : closeAt p k j w z) : closeAt p k j v z := by
  obtain ⟨⟨u,h₁⟩,h₂⟩ := (rel hk hj v w).mp h
  obtain ⟨⟨a,g₁⟩,g₂⟩ := (rel hk hj w z).mp g
  refine (rel hk hj v z).mpr ⟨⟨a*u,?_⟩,h₂.trans g₂⟩
  rw [g₁,act_eq h₁ a,act_mul]

theorem row_eq (hk : k ≤ n) (hj : j ≤ k) {v w : Normal (p^n)}
    (h : closeAt p k j v w) (z : Normal (p^n)) : avg p n k j v z = avg p n k j w z := by
  have e : closeAt p k j v z ↔ closeAt p k j w z :=
    ⟨trans hk hj (symm hk hj h), trans hk hj h⟩
  simp only [avg,of_apply,e]

theorem transpose_avg (p : ℕ) [NeZero p] (hk : k ≤ n) (hj : j ≤ k) :
    (avg p n k j)ᵀ = avg p n k j := by
  ext i l
  have e : closeAt p k j l i ↔ closeAt p k j i l := ⟨symm hk hj, symm hk hj⟩
  simp only [avg,transpose_apply,of_apply,e]

omit [NeZero p] in
theorem weaken {a b : ℕ} (ha : a ≤ k) (hb : b ≤ j) {v w : Normal (p^n)}
    (h : closeAt p k j v w) : closeAt p a b v w :=
  ⟨dvd_trans (Nat.pow_dvd_pow p ha) h.1,dvd_trans (Nat.pow_dvd_pow p hb) h.2.1,
    dvd_trans (Nat.pow_dvd_pow p hb) h.2.2⟩

end Layer


theorem avg_fix (hp : p.Prime) (hn : 1 ≤ n) (hjk : j ≤ k) (hkn : k ≤ n)
    (A : Operator (p^n)) (fix : ∀ v w, closeAt p k j v w → ∀ z, A v z = A w z) :
    avg p n k j * A = A := by
  ext v z
  have c : (∑ w, if closeAt p k j v w then (1:ℝ) else 0) = size p n k j :=
    local_count hp hn hjk hkn v
  rw [Matrix.mul_apply]
  calc
    _ = ∑ w, (if closeAt p k j v w then (1:ℝ) else 0) * ((size p n k j)⁻¹ * A v z) := by
      apply sum_congr rfl
      intro w _
      by_cases h : closeAt p k j v w <;> simp [avg,h,fix v w]
    _ = A v z := by
      rw [← Finset.sum_mul,c,← mul_assoc,mul_inv_cancel₀ (sz_pos hp.one_lt n k j).ne',one_mul]

theorem avg_coarse (hp : p.Prime) (hn : 1 ≤ n) (hjk : j ≤ k) (hkn : k ≤ n)
    {a b : ℕ} (hba : b ≤ a) (ha : a ≤ k) (hb : b ≤ j) :
    Coarse (avg p n a b) (avg p n k j) := by
  have h : avg p n k j * avg p n a b = avg p n a b :=
    avg_fix hp hn hjk hkn _ (fun _ _ e =>
      Layer.row_eq (ha.trans hkn) hba (Layer.weaken ha hb e))
  refine ⟨?_,h⟩
  have g := congrArg Matrix.transpose h
  rwa [transpose_mul,Layer.transpose_avg p hkn hjk,Layer.transpose_avg p (ha.trans hkn) hba] at g

/-- The six nesting laws for the directional and lag partitions. -/
theorem chain {r : ℕ} (hp : p.Prime) (hn : 1 ≤ n) (hr : r < n) :
    LocalChain (r+1) n (E p n) (P p n r) (Q p n r) where
  base := by simp [P,E]
  nested i j hij hj :=
    avg_coarse hp hn (Nat.zero_le j) (by omega) (Nat.zero_le i) hij le_rfl
  lower i hi := by
    have h := (mem_Icc.mp hi).2
    exact avg_coarse hp hn (Nat.sub_le i _) h (Nat.sub_le i _) le_rfl le_rfl
  upper i hi := by
    have h := (mem_Icc.mp hi).2
    exact avg_coarse hp hn (Nat.sub_le i _) h (Nat.sub_le i _) le_rfl le_rfl
  within i hi := by
    have h := (mem_Icc.mp hi).2
    unfold P Q
    exact avg_coarse hp hn (Nat.sub_le i _) h (Nat.sub_le i _) le_rfl (by omega)
  across i _ j hj lt := by
    have h := (mem_Icc.mp hj).2
    unfold P Q
    exact avg_coarse hp hn (Nat.sub_le j _) h (Nat.sub_le i _) lt.le (by omega)

end
end CR
#print axioms CR.chain
