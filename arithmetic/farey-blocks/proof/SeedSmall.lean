import SeedExtend
import SeedInt

/-! Five finite seed blocks. Each line test is reduced by the Lean kernel,
including every single-prime deletion. The two interpretation hypotheses
convert the tests to strict signs of the folded kernel. -/
noncomputable section
namespace FareyProfile.Seed

def SmallClaim (n : ℕ) : Prop := ∃ l : List ℕ, l.length = n ∧ Ready l

private theorem small_from_list
    (pos : ∀ l : List ℕ, Valid l → (let v := evaluate l 1 1;
      v.ok && decide (v.b + 12*v.c < v.a + 12*v.d)) = true → 0 < H l.prod 12)
    (neg : ∀ l : List ℕ, Valid l → negTest l = true → H l.prod 12 < 0)
    {n : ℕ} (l : List ℕ) (hn : l.length = n)
    (hl : l.Nodup ∧ 23 ∈ l ∧ 29 ∈ l)
    (hp : ∀ p ∈ l, Nat.Prime p ∧ 11 < p)
    (hf : 19/24 < (l.map fun p : ℕ => baseWeight (1/(p:ℝ))).prod)
    (hw : (827:ℝ)/1000 ≤ (l.map fun p : ℕ => 1-1/(p:ℝ)).prod)
    (hy : (let v := evaluate l 1 1; v.ok && decide (v.b + 12*v.c < v.a + 12*v.d)) = true)
    (hd : (l.all fun p => negTest (l.erase p)) = true) : SmallClaim n := by
  have hv : Valid l := ⟨hl.1,hp⟩
  refine ⟨l,hn,hv,hl.2.1,hl.2.2,?_,?_,pos l hv hy,fun p h =>
    neg _ (hv.erase p) (List.all_eq_true.mp hd p h)⟩
  · rw [floorDensity,hv.factors,List.prod_toFinset _ hv.nd]
    exact hf
  · rw [hv.factors,List.prod_toFinset _ hv.nd]
    exact hw

set_option maxHeartbeats 15000000 in
set_option maxRecDepth 10000 in
theorem small_ready
    (pos : ∀ l : List ℕ, Valid l → (let v := evaluate l 1 1;
      v.ok && decide (v.b + 12*v.c < v.a + 12*v.d)) = true → 0 < H l.prod 12)
    (neg : ∀ l : List ℕ, Valid l → negTest l = true → H l.prod 12 < 0)
    {n : ℕ} (h : 6 ≤ n) (hu : n ≤ 10) : SmallClaim n := by
  interval_cases n
  case «6» =>
    exact small_from_list pos neg [23,29,31,37,41,43] rfl
      (by decide +kernel) (by norm_num) (by norm_num [baseWeight]) (by norm_num)
      (by decide +kernel) (by decide +kernel)
  case «7» =>
    exact small_from_list pos neg [23,29,31,37,41,127,131] rfl
      (by decide +kernel) (by norm_num) (by norm_num [baseWeight]) (by norm_num)
      (by decide +kernel) (by decide +kernel)
  case «8» =>
    exact small_from_list pos neg [23,29,31,37,41,127,263,269] rfl
      (by decide +kernel) (by norm_num) (by norm_num [baseWeight]) (by norm_num)
      (by decide +kernel) (by decide +kernel)
  case «9» =>
    exact small_from_list pos neg [23,29,31,37,41,127,263,1319,1321] rfl
      (by decide +kernel) (by norm_num) (by norm_num [baseWeight]) (by norm_num)
      (by decide +kernel) (by decide +kernel)
  case «10» =>
    exact small_from_list pos neg [23,29,31,37,41,127,263,1319,12239,12241] rfl
      (by decide +kernel) (by norm_num) (by norm_num [baseWeight]) (by norm_num)
      (by decide +kernel) (by decide +kernel)

end FareyProfile.Seed
#print axioms FareyProfile.Seed.small_ready
