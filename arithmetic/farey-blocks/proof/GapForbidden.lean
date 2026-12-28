import GapKinds
import GapSmall

/-! Every forbidden divisor forces a positive arithmetic comparison.
Nonnegativity of the whole profile propagates by a separate fold argument,
including scores which no extension of the larger block can realize. -/
noncomputable section
namespace FareyProfile.Seed

private def Basic (D : ℕ) : Prop :=
  (D = 13 ∨ D = 17) ∨ ∃ q : ℕ, (q = 23 ∨ q = 29 ∨ q = 31) ∧ D = 19*q

private theorem basic_divisor {R : ℕ} (hf : ¬ Free R) : ∃ D, D ∣ R ∧ Basic D := by
  by_cases h₁ : 13 ∣ R
  · exact ⟨13,h₁,Or.inl (Or.inl rfl)⟩
  by_cases h₂ : 17 ∣ R
  · exact ⟨17,h₂,Or.inl (Or.inr rfl)⟩
  by_cases h₃ : 19*23 ∣ R
  · exact ⟨19*23,h₃,Or.inr ⟨23,Or.inl rfl,rfl⟩⟩
  by_cases h₄ : 19*29 ∣ R
  · exact ⟨19*29,h₄,Or.inr ⟨29,Or.inr (Or.inl rfl),rfl⟩⟩
  by_cases h₅ : 19*31 ∣ R
  · exact ⟨19*31,h₅,Or.inr ⟨31,Or.inr (Or.inr rfl),rfl⟩⟩
  exact (hf ⟨h₁,h₂,h₃,h₄,h₅⟩).elim

private theorem high_odd {R : ℕ} (hr : 1 < R) (hp : ∀ p ∈ R.primeFactors, 11 < p) :
    Odd R := by
  rw [← Nat.not_even_iff_odd,even_iff_two_dvd]
  intro hd
  exact (by decide : ¬ 11 < 2) (hp 2 (Nat.mem_primeFactors.mpr ⟨Nat.prime_two,hd,by omega⟩))

private theorem regular_tail {D T : ℕ} (h : regularSwap (D*T)) : admissibleTail D T 0 := by
  have hv : T ∣ D*T := dvd_mul_left _ _
  have cop := Nat.coprime_of_squarefree_mul h.2.2.1
  refine ⟨Nat.pos_of_dvd_of_pos hv h.1,h.2.1.of_dvd_nat hv,h.2.2.1.squarefree_of_dvd hv,
    ?_,cop,h⟩
  intro p hp
  exact h.2.2.2.1 p (Nat.primeFactors_mono hv h.1.ne' hp)

private theorem basic_positive {D T : ℕ} (hb : Basic D) (h : regularSwap (D*T)) :
    0 < swapGap (D*T) := by
  rcases hb with hq|⟨q,hq,rfl⟩
  · have hp : D.Prime := by rcases hq with rfl|rfl <;> decide
    exact blocker hp (by omega) (by omega) h (dvd_mul_right _ _)
  have hq' : q.Prime := by rcases hq with rfl|rfl|rfl <;> decide
  exact pair_strict_block (by decide : Nat.Prime 19) hq' (by decide)
    (by omega) (by omega) (regular_tail h)

theorem strict_forbidden {R S : ℕ} (hf : ¬ Free R) (h : regularSwap (R*S)) :
    0 < swapGap (R*S) := by
  obtain ⟨D,⟨m,rfl⟩,hb⟩ := basic_divisor hf
  rw [mul_assoc] at h ⊢
  exact basic_positive hb h

theorem reversal_not_sign {R B : ℕ} (hr : 1 < R) (hs : Squarefree R)
    (hp : ∀ p ∈ R.primeFactors, 11 < p) (h : blockReversal R B) : ¬ SignBlock R := by
  let : NeZero R := ⟨by omega⟩
  obtain ⟨S,hS,_,_,hn⟩ := h
  obtain ⟨z,hlo,hhi,hneg⟩ := (negative_block_iff (high_odd hr hp) hs hp B).mp ⟨S,hS,hn⟩
  intro hb
  have h0 := hb z ((le_max_right _ _).trans_lt hlo) hhi
  rw [H_eq] at h0
  exact hneg.not_ge h0

private theorem basic_sign {D : ℕ} (hb : Basic D) : SignBlock D := by
  have ht : Strong D := by
    rcases hb with hq|⟨q,hq,rfl⟩
    · exact small_singleton hq
    exact small_pair hq
  obtain ⟨hr,hs,hp,_,_⟩ := ht.1 0
  let : NeZero D := ⟨by omega⟩
  obtain ⟨S,hS,_,_⟩ := (ht.2 0).2
  have hrev := (allowed_iff.mp hS).2
  have hfull := hS.2.1
  have he := (block_score (NeZero.pos D) hrev.1 hp hrev.2.2.2.1 hS.2.2.1).2.2
  have hw : 19/24 < floorDensity D := by
    have hi := mul_lt_mul_of_pos_left hfull.2.2.2.2.2 (floor_bounds D).1
    linarith only [he,hi,hrev.2.2.2.2.1]
  have hstart : swapScore D < 19/2 := by
    apply lt_of_mul_lt_mul_left _ (floor_bounds D).1.le
    rw [score_const hp]
    linarith only [hw]
  intro z hl hu
  rw [H_eq]
  by_contra! hn
  obtain ⟨T,hT,hneg⟩ := (negative_block_iff (high_odd hr hp) hs hp 0).mpr
    ⟨z,max_lt (hstart.trans hl) hl,hu,hn⟩
  exact hneg.not_ge (basic_positive hb hT.2.2.2.2.2).le

theorem sign_inherits {D R : ℕ} (hr : 1 < R) (hs : Squarefree R)
    (hp : ∀ p ∈ R.primeFactors, 11 < p) (hd : D ∣ R) (hb : SignBlock D) :
    SignBlock R := by
  obtain ⟨m,rfl⟩ := hd
  have hc := Nat.coprime_of_squarefree_mul hs
  have ho := Nat.odd_mul.mp (high_odd hr hp)
  have h0 : 0 < D*m := by omega
  let : NeZero D := ⟨(Nat.pos_of_dvd_of_pos (dvd_mul_right _ _) h0).ne'⟩
  let : NeZero m := ⟨(Nat.pos_of_dvd_of_pos (dvd_mul_left _ _) h0).ne'⟩
  have h5 (p : ℕ) (hm : p ∈ m.primeFactors) : 5 ≤ p := by
    have := hp p (Nat.primeFactors_mono (dvd_mul_left _ _) h0.ne' hm)
    omega
  intro z hlo hhi
  rw [H_eq]
  simp only [blockKernel,mul_one]
  rw [block_crt hc]
  apply sign_nonneg ho.2 h5 _ (block_no_marks ho.1 hhi.le)
  intro t ht
  rw [block_scale D z ht]
  apply mul_nonneg (zero_le_one.trans ht)
  rcases le_or_gt (z/t) (19/2) with h|h
  · exact (block_zero ho.1 h).ge
  have h' := hb _ h ((div_le_self (by linarith : 0 ≤ z) ht).trans_lt hhi)
  rwa [H_eq] at h'

theorem sign_forbidden {R : ℕ} (hr : 1 < R) (hs : Squarefree R)
    (hp : ∀ p ∈ R.primeFactors, 11 < p) (hf : ¬ Free R) : SignBlock R := by
  obtain ⟨D,hd,hb⟩ := basic_divisor hf
  exact sign_inherits hr hs hp hd (basic_sign hb)

end FareyProfile.Seed
#print axioms FareyProfile.Seed.strict_forbidden
#print axioms FareyProfile.Seed.reversal_not_sign
#print axioms FareyProfile.Seed.sign_inherits
#print axioms FareyProfile.Seed.sign_forbidden
