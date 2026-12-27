import SubsetMatch

/-! Starting from all factors low, raise the largest remaining prime first.
A product bound prevents this greedy chain from skipping the target interval. -/
noncomputable section
namespace FareyProfile
open Finset

private theorem erase_prod {S : Finset ℕ} {q : ℕ} (h : q ∈ S) :
    lowProd S = (1-1/(q:ℝ))*lowProd (S.erase q) :=
  (mul_prod_erase S (fun i => 1-1/(i:ℝ)) h).symm

theorem low_lower {S : Finset ℕ} {k B : ℕ} (hk : 1 ≤ k) (hb : k ≤ B)
    (hs : ∀ q ∈ S, k < q ∧ q ≤ B) : (k:ℝ) ≤ (B:ℝ)*lowProd S := by
  induction B generalizing S with
  | zero => omega
  | succ n ih =>
    by_cases hm : n+1 ∈ S
    · have hn := (hs _ hm).1
      have h := ih (S := S.erase (n+1)) (by omega) (by
        intro q hq
        obtain ⟨hne,hq'⟩ := mem_erase.mp hq
        have := hs q hq'
        omega)
      rw [erase_prod hm,← mul_assoc]
      have he : ((n+1:ℕ):ℝ)*(1-1/((n+1:ℕ):ℝ)) = n := by
        push_cast
        field_simp
        ring
      rwa [he]
    · by_cases hn : k ≤ n
      · have h := ih (S := S) hn (by
          intro q hq
          have := hs q hq
          have hne : q ≠ n+1 := by rintro rfl; contradiction
          omega)
        have hpos : 0 ≤ lowProd S := by
          refine prod_nonneg fun q hq => sub_nonneg.mpr ?_
          have hq' : (1:ℝ) ≤ q := by exact_mod_cast (hk.trans (hs q hq).1.le)
          exact one_div_le_one_div_of_le zero_lt_one hq' |>.trans (by norm_num)
        push_cast
        linarith
      have h : S = ∅ := eq_empty_of_forall_notMem fun q hq => by
        have := hs q hq
        omega
      simp only [h,lowProd,prod_empty,mul_one]
      exact_mod_cast hb

theorem low_chain {k : ℕ} (hk : 1 ≤ k) (S : Finset ℕ) (hs : ∀ q ∈ S, k < q)
    (A D : ℝ) (hd : 2 < D) (hw : 2 < (D-A)*k) (ha : A*lowProd S < 2) :
    ∃ T ⊆ S, A*lowProd T < 2 ∧ 2 < D*lowProd T := by
  induction S using Finset.strongInductionOn with
  | _ S ih =>
    by_cases hx : 2 < D*lowProd S
    · exact ⟨S,Subset.rfl,ha,hx⟩
    have hn : S.Nonempty := by
      by_contra h
      rw [not_nonempty_iff_eq_empty.mp h] at hx
      exact hx (by simpa [lowProd] using hd)
    let q := S.max' hn
    have hm : q ∈ S := max'_mem S hn
    have hq : (1:ℝ) < q := by exact_mod_cast lt_of_le_of_lt hk (hs q hm)
    have hlow : (k:ℝ) ≤ q*lowProd S :=
      low_lower hk (hs q hm).le fun i hi => ⟨hs i hi,le_max' S i hi⟩
    have hpos : 0 < D-A := pos_of_mul_pos_left (by linarith : 0 < (D-A)*k) (by positivity)
    have h1 : 2 < (D-A)*(q*lowProd S) :=
      hw.trans_le (mul_le_mul_of_nonneg_left hlow hpos.le)
    have h2 : 2/(q:ℝ) < (D-A)*lowProd S := by
      rw [div_lt_iff₀ (by linarith : 0 < (q:ℝ))]
      linarith
    rw [show (2:ℝ)/q = 2*(1/q) by ring] at h2
    have h3 : A*lowProd S < 2*(1-1/(q:ℝ)) := by linarith
    have h4 : A*lowProd (S.erase q) < 2 := by
      rw [erase_prod hm,mul_left_comm, mul_comm (2:ℝ)] at h3
      exact lt_of_mul_lt_mul_left h3 (by
        rw [sub_nonneg,div_le_iff₀ (by linarith : 0 < (q:ℝ))]
        linarith)
    obtain ⟨T,hT,hT₁,hT₂⟩ := ih (S.erase q) (erase_ssubset hm)
      (fun i hi => hs i (mem_erase.mp hi).2) h4
    exact ⟨T,hT.trans (erase_subset _ _),hT₁,hT₂⟩

end FareyProfile
#print axioms FareyProfile.low_lower
#print axioms FareyProfile.low_chain
