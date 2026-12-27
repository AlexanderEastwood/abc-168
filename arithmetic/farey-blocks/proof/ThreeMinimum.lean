import LayerPair

/-! The exact lower support of a weighted pair at the exceptional prime 3.
The column with bottom entry 4 hits the first negative layer only. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits Finset
open scoped Fin.CommRing

def threeOther (k : ℕ) : ℝ := if k = 1 then 40/27 else 32/27

variable {k : ℕ}

private theorem three_density (hk : 0 < k) (z : Primitive (3^k)) :
    countDensity z = if 3 ∣ z.val.2.val then 8/9
      else layer 3 (z.val.2.val+1) k (16/27) (8/9) := by
  rw [layer_density Nat.prime_three hk]
  norm_num [baseWeight]

private theorem marked_other (hk : 0 < k) {d : ℕ} (hd : 3 ∣ d) :
    threeOther k ≤ layer 3 d k (16/27) (8/9) ∧
      (¬ 9 ∣ d → layer 3 d k (16/27) (8/9) = threeOther k) := by
  by_cases h : k = 1
  · subst k
    norm_num [threeOther,layer,hd]
  have hk2 : 2 ≤ k := by omega
  let f (j : ℕ) : ℝ := if 3^j ∣ d then 16/27 else 0
  have h2 : (∑ j ∈ range 2, f j) = 32/27 := by
    norm_num [sum_range_succ,f,hd]
  rw [threeOther,ite_eq_right h,layer,← h2]
  change (∑ j ∈ range 2, f j) ≤ (∑ j ∈ range k, f j) + _ ∧ _
  constructor
  · apply le_add_of_le_of_nonneg
    · exact sum_le_sum_of_subset_of_nonneg (range_mono hk2)
        (fun j _ _ => by unfold f; split <;> norm_num)
    · split <;> norm_num
  · intro h9
    have hn (j : ℕ) (hj : 2 ≤ j) : ¬ 3^j ∣ d :=
      fun hdiv => h9 ((Nat.pow_dvd_pow 3 hj).trans hdiv)
    rw [ite_eq_right (hn k hk2),add_zero]
    symm
    apply sum_subset (range_mono hk2)
    intro j _ hj
    exact ite_eq_right (hn j (le_of_not_gt (mt mem_range.mpr hj)))

theorem three_attain (hk : 0 < k) :
    ∃ z : Primitive (3^k), countDensity z = 16/27 ∧
      countDensity (primitiveNeg z) = threeOther k := by
  let z : Primitive (3^k) := ⟨(1,((4:ℕ) : Fin (3^k))),(0,1),by simp [det]⟩
  have hv : z.val.2.val = 4 % 3^k := by
    exact Fin.val_natCast 4 (3^k)
  have hval : z.val.2.val = 1 ∧ (primitiveNeg z).val.2.val = 2 ∨
      z.val.2.val = 4 ∧ (primitiveNeg z).val.2.val + 4 = 3^k ∧ 9 ∣ 3^k := by
    change _ ∧ (-z.val.2).val = 2 ∨ _ ∧ (-z.val.2).val + 4 = 3^k ∧ _
    rw [Fin.val_neg]
    by_cases h : k = 1
    · subst k
      left
      decide
    · have h2 : 2 ≤ k := by omega
      have h9 : 9 ≤ 3^k := Nat.pow_le_pow_right (by decide : 0 < 3) h2
      rw [Nat.mod_eq_of_lt (by omega : 4 < 3^k)] at hv
      have hne : z.val.2 ≠ 0 := by
        intro he
        rw [he,Fin.val_zero] at hv
        omega
      rw [ite_eq_right hne,hv]
      exact Or.inr ⟨rfl,by omega,Nat.pow_dvd_pow 3 h2⟩
  refine ⟨z,?_,?_⟩
  · rw [three_density hk,ite_eq_right (by omega : ¬ 3 ∣ z.val.2.val)]
    exact layer_ordinary hk (by omega) _ _
  · rw [three_density hk,ite_eq_right (by omega : ¬ 3 ∣ (primitiveNeg z).val.2.val)]
    exact (marked_other hk (by omega : 3 ∣ (primitiveNeg z).val.2.val+1)).2 (by omega)

private theorem three_bounds (hk : 0 < k) (z : Primitive (3^k)) :
    16/27 ≤ countDensity z ∧ (3 ∣ z.val.2.val+1 → threeOther k ≤ countDensity z) := by
  rw [three_density hk]
  by_cases hd : 3 ∣ z.val.2.val
  · rw [ite_eq_left hd]
    exact ⟨by norm_num,fun hf => by omega⟩
  rw [ite_eq_right hd]
  by_cases ht : 3 ∣ z.val.2.val+1
  · have hh := (marked_other hk ht).1
    exact ⟨le_trans (by unfold threeOther; split <;> norm_num) hh, fun _ => hh⟩
  rw [layer_ordinary hk ht]
  exact ⟨le_rfl, fun h => (ht h).elim⟩

theorem three_minimum {e : ℕ} (hk : 0 < k) (he : 0 < e) (z : Primitive (3^k)) :
    ((e:ℝ)+1)*(16/27)+threeOther k ≤
      ((e:ℝ)+1)*countDensity z + countDensity (primitiveNeg z) := by
  have hp : 3 ∣ 3^k := dvd_pow_self _ hk.ne'
  have hcases : (3 ∣ z.val.2.val ∧ 3 ∣ (primitiveNeg z).val.2.val) ∨
      3 ∣ z.val.2.val + 1 ∨ 3 ∣ (primitiveNeg z).val.2.val + 1 := by
    change (_ ∧ 3 ∣ (-z.val.2).val) ∨ _ ∨ 3 ∣ (-z.val.2).val + 1
    rw [Fin.val_neg]
    split
    · rename_i hz
      rw [hz,Fin.val_zero]
      omega
    · omega
  have he1 : (1:ℝ) ≤ e := by exact_mod_cast he
  obtain ⟨hx,hx'⟩ := three_bounds hk z
  obtain ⟨hy,hy'⟩ := three_bounds hk (primitiveNeg z)
  rcases hcases with ⟨hx0,hy0⟩ | hx1 | hy1
  · rw [three_density hk,three_density hk,ite_eq_left hx0,ite_eq_left hy0]
    unfold threeOther
    split <;> linarith
  · nlinarith [hx' hx1]
  · nlinarith [hy' hy1]

end FareyProfile
#print axioms FareyProfile.three_attain
#print axioms FareyProfile.three_minimum
