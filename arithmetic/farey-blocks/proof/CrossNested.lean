import CrossFloor

/-!
Hit two disjoint density windows with nested squarefree supports.
Choose the first support in the higher window. A fresh block above
every prime already used then takes the product into the lower window.
-/
noncomputable section
namespace FareyProfile
open Finset

theorem nested_crossing {L₁ U₁ L₂ U₂ ε : ℝ} (hL : 0 < L₂) (h₂ : L₂ < U₂)
    (hgap : U₂ ≤ L₁) (h₁ : L₁ < U₁) (hU : U₁ < 1) (hε : 0 < ε) (B : ℕ) :
    ∃ S T : ℕ, S ∣ T ∧ S < T ∧
      (0 < S ∧ Odd S ∧ Squarefree S ∧ (∀ p ∈ S.primeFactors, B < p) ∧
        L₁ < floorDensity S ∧ floorDensity S < U₁ ∧ beta S < ε) ∧
      (0 < T ∧ Odd T ∧ Squarefree T ∧ (∀ p ∈ T.primeFactors, B < p) ∧
        L₂ < floorDensity T ∧ floorDensity T < U₂ ∧ beta T < ε) := by
  obtain ⟨S,hs,hos,hss,hbs,hls,hus,hes⟩ :=
    first_crossing_squarefree ((hL.trans h₂).trans_le hgap) h₁ hU hε B
  have fs := (floor_bounds S).1
  obtain ⟨R,hr,hor,hsr,hbr,hlr,hur,her⟩ :=
    first_crossing_squarefree (div_pos hL fs) ((div_lt_div_iff_of_pos_right fs).mpr h₂)
      ((div_lt_one fs).mpr (hgap.trans_lt hls)) (sub_pos.mpr hes) (max B S)
  have hd : Disjoint S.primeFactors R.primeFactors := by
    apply disjoint_left.mpr
    intro p hp hpr
    have hle := Nat.le_of_dvd hs (Nat.mem_primeFactors.mp hp).2.1
    exact (hbr p hpr).not_ge (hle.trans (le_max_right _ _))
  have hc := (Nat.disjoint_primeFactors hs.ne' hr.ne').mp hd
  have hprod : floorDensity (S*R) = floorDensity R * floorDensity S := by
    rw [floorDensity,Nat.primeFactors_mul hs.ne' hr.ne',prod_union hd,mul_comm]
    rfl
  have hlt : L₂ < floorDensity (S*R) := hprod.symm ▸ (div_lt_iff₀ fs).mp hlr
  have hut : floorDensity (S*R) < U₂ := hprod.symm ▸ (lt_div_iff₀ fs).mp hur
  have ht := mul_pos hs hr
  have hdvd : S ∣ S*R := dvd_mul_right S R
  have hne : S ≠ S*R :=
    fun h => (hut.trans_le hgap).not_ge (hls.le.trans (congrArg floorDensity h).le)
  refine ⟨S,S*R,hdvd,lt_of_le_of_ne (Nat.le_of_dvd ht hdvd) hne,
    ⟨hs,hos,hss,hbs,hls,hus,hes⟩,ht,hos.mul hor,(Nat.squarefree_mul hc).mpr ⟨hss,hsr⟩,
    ?_,hlt,hut,?_⟩
  · intro p hp
    rw [Nat.primeFactors_mul hs.ne' hr.ne'] at hp
    exact (mem_union.mp hp).elim (hbs p) (fun h => (le_max_left _ _).trans_lt (hbr p h))
  · rw [beta,Nat.primeFactors_mul hs.ne' hr.ne',sum_union hd]
    change beta S + beta R < ε
    linarith only [her]

end FareyProfile
#print axioms FareyProfile.nested_crossing
