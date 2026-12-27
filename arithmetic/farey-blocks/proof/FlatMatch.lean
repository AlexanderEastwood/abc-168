import SubsetMatch

/-!
The flat density is simultaneously attainable in both orientations also
at the prime 3. Separate the optional factors 3 and 5 before bounding
the product over the remaining odd prime divisors by a telescoping sum.
-/
noncomputable section
namespace FareyProfile
open Finset

theorem matched_flat_all (N : ℕ) (hn : 0 < N) (ho : Odd N) [NeZero N] :
    matched N (flatDensity N) := by
  refine odd_induction (P := fun m => ∀ [NeZero m], matched m (flatDensity m))
    ?_ ?_ N hn ho
  · intro _
    simpa [flatDensity] using matched_one
  intro p e m hp _ he hm _ hc ih _
  let : NeZero p := ⟨hp.ne_zero⟩
  let : NeZero m := ⟨hm.ne'⟩
  have hnot : p ∉ m.primeFactors := fun h =>
    hp.coprime_iff_not_dvd.mp ((Nat.coprime_pow_left_iff he p m).mp hc)
      (Nat.mem_primeFactors.mp h).2.1
  rw [flatDensity,Nat.primeFactors_mul (pow_ne_zero e hp.ne_zero) hm.ne',
    Nat.primeFactors_pow p he.ne',hp.primeFactors,singleton_union,prod_insert hnot]
  exact matched_mul hc (matched_flat hp he) (@ih ‹NeZero m›)

private def tailFlat (S : Finset ℕ) := ∏ q ∈ S, (1-(1/(q:ℝ))^2)

private theorem tail_bound (S : Finset ℕ) (hq : ∀ q ∈ S, Odd q ∧ 7 ≤ q) :
    11/12 ≤ tailFlat S := by
  let f : ℕ → ℝ := fun i => 1/(4*((i:ℝ)+3))
  let g : ℕ → ℕ := fun q => q/2 - 3
  have repr (q : ℕ) (h : q ∈ S) : q = 2*g q + 7 := by
    obtain ⟨⟨j,hj⟩,hl⟩ := hq q h
    unfold g
    omega
  have inj : Set.InjOn g ↑S := fun p hp q hq' e =>
    (repr p hp).trans ((congrArg (fun i => 2*i+7) e).trans (repr q hq').symm)
  have sub : S.image g ⊆ range (S.sup g + 1) := by
    intro i hi
    obtain ⟨q,h,rfl⟩ := mem_image.mp hi
    exact mem_range.mpr (Nat.lt_succ_of_le (le_sup h))
  have term (i : ℕ) : (1/((2:ℝ)*i+7))^2 ≤ f i - f (i+1) := by
    unfold f
    rw [Nat.cast_add,Nat.cast_one]
    field_simp
    nlinarith
  have hs : (∑ q ∈ S, (1/(q:ℝ))^2) ≤ 1/12 := by
    calc
      _ ≤ ∑ i ∈ S.image g, (f i - f (i+1)) := by
        rw [sum_image inj]
        refine sum_le_sum fun q h => ?_
        rw [show (q:ℝ) = 2*(g q:ℝ)+7 by exact_mod_cast repr q h]
        exact term _
      _ ≤ ∑ i ∈ range (S.sup g + 1), (f i - f (i+1)) :=
        sum_le_sum_of_subset_of_nonneg sub (fun i _ _ => (sq_nonneg _).trans (term i))
      _ = f 0 - f (S.sup g + 1) := sum_range_sub' f _
      _ ≤ 1/12 := by
        rw [show f 0 = 1/12 by norm_num [f]]
        exact sub_le_self _ (by unfold f; positivity)
  refine le_trans (show 11/12 ≤ 1 - ∑ q ∈ S, (1/(q:ℝ))^2 by linarith) ?_
  clear hs sub inj repr
  induction S using Finset.induction_on with
  | empty => simp [tailFlat]
  | @insert q T h ih =>
    have hr : (1/(q:ℝ))^2 ≤ 1 := by
      have hl : (1:ℝ) ≤ q := by exact_mod_cast (show 1 ≤ q from
        (show 1 ≤ 7 by decide).trans (hq q (mem_insert_self _ _)).2)
      have hu := one_div_le_one_div_of_le (by norm_num : (0:ℝ) < 1) hl
      nlinarith [show 0 ≤ 1/(q:ℝ) by positivity]
    rw [sum_insert h,tailFlat,prod_insert h]
    have ht := ih fun p hp => hq p (mem_insert_of_mem hp)
    refine le_trans ?_ (mul_le_mul_of_nonneg_left ht (sub_nonneg.mpr hr))
    have hsum : 0 ≤ ∑ p ∈ T, (1/(p:ℝ))^2 := sum_nonneg fun _ _ => sq_nonneg _
    nlinarith [mul_nonneg (sq_nonneg (1/(q:ℝ))) hsum]

private theorem tail_split (S : Finset ℕ) (p : ℕ) :
    tailFlat S = (if p ∈ S then 1-(1/(p:ℝ))^2 else 1) * tailFlat (S.erase p) := by
  by_cases h : p ∈ S
  · rw [ite_eq_left h]
    exact (mul_prod_erase S (fun q => 1-(1/(q:ℝ))^2) h).symm
  · rw [ite_eq_right h,one_mul,erase_eq_of_notMem h]

theorem flat_seven_refined (N : ℕ) (ho : Odd N) :
    176/225 ≤ flatDensity N ∧ (¬ 5 ∣ N → 22/27 ≤ flatDensity N) := by
  let S := N.primeFactors
  have hs : 11/12 ≤ tailFlat ((S.erase 3).erase 5) := by
    apply tail_bound
    intro q h
    obtain ⟨h5,h'⟩ := mem_erase.mp h
    obtain ⟨h3,hq⟩ := mem_erase.mp h'
    obtain ⟨hp,hd,_⟩ := Nat.mem_primeFactors.mp hq
    have h2 := hp.two_le
    have hodd := ho.of_dvd_nat hd
    refine ⟨hodd,?_⟩
    obtain ⟨i,hi⟩ := hodd
    omega
  change 176/225 ≤ tailFlat S ∧ (¬ 5 ∣ N → 22/27 ≤ tailFlat S)
  rw [tail_split S 3,tail_split (S.erase 3) 5]
  constructor
  · split_ifs <;> norm_num <;> linarith
  · intro hf
    have h5 : 5 ∉ S.erase 3 :=
      fun h => hf (Nat.mem_primeFactors.mp (mem_erase.mp h).2).2.1
    rw [ite_eq_right h5]
    split <;> norm_num <;> linarith

theorem flat_seven (N : ℕ) (ho : Odd N) : 7/9 ≤ flatDensity N :=
  le_trans (by norm_num) (flat_seven_refined N ho).1

theorem flat_no_five (N : ℕ) (ho : Odd N) (hf : ¬ 5 ∣ N) : 22/27 ≤ flatDensity N :=
  (flat_seven_refined N ho).2 hf

end FareyProfile
#print axioms FareyProfile.matched_flat_all
#print axioms FareyProfile.flat_seven_refined
#print axioms FareyProfile.flat_seven
#print axioms FareyProfile.flat_no_five
