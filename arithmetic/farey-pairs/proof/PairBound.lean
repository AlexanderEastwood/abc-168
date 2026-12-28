import BlockKernel

/-! The score uses the density of the current pair, including the factor at 3. -/
noncomputable section

namespace FareyProfile.Vary
open Finset

theorem base_formula {p q : ℕ} (hp : p.Prime) (hq : q.Prime) (hp5 : 5 ≤ p) (hpq : p < q) :
    floorDensity (3*p^6*q^6) = 16/27 * baseWeight (1/(p:ℝ)) * baseWeight (1/(q:ℝ)) := by
  have h3 : 3 ∉ insert p ({q} : Finset ℕ) := by simp; omega
  have hp' : p ∉ ({q} : Finset ℕ) := by simp [hpq.ne]
  have hp0 := hp.pos
  have hq0 := hq.pos
  rw [mul_assoc 3, floorDensity, Nat.primeFactors_mul (by decide) (by positivity),
    Nat.primeFactors_mul (by positivity) (by positivity),
    Nat.primeFactors_pow p (by decide), Nat.primeFactors_pow q (by decide),
    Nat.prime_three.primeFactors, hp.primeFactors, hq.primeFactors,
    singleton_union,singleton_union,prod_insert h3,prod_insert hp',prod_singleton]
  norm_num [baseWeight]
  ring

theorem base_bound {p q : ℕ} (hp : p.Prime) (hq : q.Prime) (hp5 : 5 ≤ p) (hpq : p < q) :
    2 / floorDensity (3*p^6*q^6) < 19/2 := by
  have bound (n : ℕ) (hn : 5 ≤ n) : 96/125 ≤ baseWeight (1/(n:ℝ)) := by
    have hn' : (5:ℝ) ≤ n := by exact_mod_cast hn
    have h₁ : 1/(n:ℝ) ≤ 1/5 := one_div_le_one_div_of_le (by norm_num) hn'
    have h₂ := pow_le_pow_left₀ (by positivity) h₁ 2
    unfold baseWeight
    rw [show (96:ℝ)/125 = (1-(1/5)^2)*(1-1/5) by norm_num]
    exact mul_le_mul (sub_le_sub_left h₂ _) (sub_le_sub_left h₁ _) (by norm_num) (by linarith)
  have hs := bound p hp5
  have ht := bound q (hp5.trans hpq.le)
  rw [base_formula hp hq hp5 hpq]
  apply (div_lt_iff₀ (by have : 0 < baseWeight (1/(p:ℝ)) := by linarith
                         have : 0 < baseWeight (1/(q:ℝ)) := by linarith
                         positivity)).mpr
  nlinarith [mul_le_mul hs ht (by norm_num) (by linarith)]

theorem base_split {p q T : ℕ} [NeZero T] (hp : p.Prime) (hq : q.Prime)
    (hp5 : 5 ≤ p) (hpq : p < q) (htail : ∀ r ∈ T.primeFactors, q < r) :
    floorDensity (3*p^6*q^6*T) = floorDensity (3*p^6*q^6) * floorDensity T := by
  have hcop (r : ℕ) (hr : r.Prime) (h : r ≤ q) : r.Coprime T :=
    hr.coprime_iff_not_dvd.mpr fun hd =>
      h.not_gt (htail r (Nat.mem_primeFactors.mpr ⟨hr,hd,NeZero.ne T⟩))
  have h3 := hcop 3 Nat.prime_three (by omega)
  have hp' := (hcop p hp hpq.le).pow_left 6
  have hq' := (hcop q hq le_rfl).pow_left 6
  have hp0 := hp.pos
  have hq0 := hq.pos
  have : NeZero (3*p^6*q^6) := ⟨by positivity⟩
  exact block_floor ((h3.mul_left hp').mul_left hq')

end FareyProfile.Vary

#print axioms FareyProfile.Vary.base_formula
#print axioms FareyProfile.Vary.base_bound
#print axioms FareyProfile.Vary.base_split
