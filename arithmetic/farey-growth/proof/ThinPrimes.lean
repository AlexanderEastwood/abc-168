import SupplyBounds

/-! A finite estimate for reciprocal sums of distinct primes above a threshold.
We obtain the needed weak form of Mertens' first theorem directly by bounding
the rounding error in the von Mangoldt expansion of a log factorial. -/
noncomputable section
namespace FareyProfile.Growth
open Finset Real Chebyshev
open ArithmeticFunction hiding log id

private def mass (n : ℕ) : ℝ := ∑ d ∈ Ioc 0 n, Λ d / d

private theorem rounded {n d : ℕ} (hd : 0 < d) :
    ((n/d:ℕ):ℝ) ≤ (n:ℝ)/d ∧ (n:ℝ)/d ≤ ((n/d:ℕ):ℝ)+1 := by
  have hp : 0 < (d:ℝ) := by exact_mod_cast hd
  rw [le_div_iff₀ hp,div_le_iff₀ hp]
  constructor
  · exact_mod_cast Nat.div_mul_le_self n d
  exact_mod_cast (Nat.div_lt_iff_lt_mul hd).mp (Nat.lt_succ_self (n/d)) |>.le

private theorem compare_factorial (n : ℕ) :
    Supply.L n ≤ (n:ℝ) * mass n ∧
    (n:ℝ) * mass n ≤ Supply.L n + ψ n := by
  rw [Supply.log_expand (le_of_eq (Nat.floor_natCast n)), psi, Nat.floor_natCast,
    mass, Finset.mul_sum, ← sum_add_distrib]
  constructor
  · refine sum_le_sum (fun d hd => ?_)
    have ht := mul_le_mul_of_nonneg_left (rounded (n:=n) (mem_Ioc.mp hd).1).1
      (vonMangoldt_nonneg (n:=d))
    exact ht.trans_eq (by ring)
  refine sum_le_sum (fun d hd => ?_)
  have ht := mul_le_mul_of_nonneg_left (rounded (n:=n) (mem_Ioc.mp hd).1).2
    (vonMangoldt_nonneg (n:=d))
  rw [show (n:ℝ) * (Λ d / d) = Λ d * (n/d) by ring]
  exact ht.trans_eq (by ring)

private theorem mass_bounds {n : ℕ} (hn : 1 ≤ n) :
    log n - 2 ≤ mass n ∧ mass n ≤ log n + 6 := by
  have hr : (1:ℝ) ≤ n := by exact_mod_cast hn
  have h0 : 0 < (n:ℝ) := by linarith
  obtain ⟨hl,hu⟩ := Supply.L_bounds hr le_rfl
  obtain ⟨h₁,h₂⟩ := compare_factorial n
  have h₃ := log_le_sub_one_of_pos h0
  have h₄ : log 4 + 4 ≤ 6 := by
    rw [show (4:ℝ) = 2^2 by norm_num, log_pow]
    norm_num
    linarith only [log_two_lt_d9]
  have h₅ := (psi_le_const_mul_self h0.le).trans (mul_le_mul_of_nonneg_right h₄ h0.le)
  constructor <;> apply le_of_mul_le_mul_left _ h0 <;> linarith only [hl,hu,h₁,h₂,h₃,h₅]

/-- A bound with an arbitrary cut, keeping the contributions of the small
and large primes separate. -/
theorem split_bound {q N : ℕ} (hq : 1 ≤ q) (hN : q ≤ N) {s : Finset ℕ}
    (hp : ∀ p ∈ s, p.Prime ∧ q < p) :
    log q * (∑ p ∈ s, 1/(p:ℝ)) ≤ log N - log q + 8 + log q * (s.card / (N:ℝ)) := by
  have hq' : (1:ℝ) ≤ q := by exact_mod_cast hq
  have hq0 : 0 < (q:ℝ) := by linarith
  have hN0 : 0 < (N:ℝ) := by exact_mod_cast (lt_of_lt_of_le (by omega : 0 < q) hN)
  have hmass : ∑ d ∈ Ioc q N, Λ d / d ≤ log N - log q + 8 := by
    have h : mass q + (∑ d ∈ Ioc q N, Λ d / d) = mass N := by
      unfold mass
      rw [← Ioc_union_Ioc_eq_Ioc (Nat.zero_le q) hN,
        sum_union (Ioc_disjoint_Ioc_of_le le_rfl)]
    linarith only [h,(mass_bounds hq).1,(mass_bounds (hq.trans hN)).2]
  rw [← sum_filter_add_sum_filter_not s (fun p => p ≤ N),mul_add]
  apply add_le_add
  · refine le_trans ?_ hmass
    rw [Finset.mul_sum]
    trans ∑ p ∈ s with p ≤ N, Λ p / p
    · refine sum_le_sum (fun p ph => ?_)
      obtain ⟨hpr,hgt⟩ := hp p (mem_filter.mp ph).1
      rw [vonMangoldt_apply_prime hpr, ← mul_div_assoc, mul_one]
      exact div_le_div_of_nonneg_right
        (log_le_log hq0 (by exact_mod_cast hgt.le)) (by positivity)
    apply sum_le_sum_of_subset_of_nonneg
    · intro p ph
      obtain ⟨hps,hpn⟩ := mem_filter.mp ph
      exact mem_Ioc.mpr ⟨(hp p hps).2,hpn⟩
    exact fun _ _ _ => div_nonneg vonMangoldt_nonneg (by positivity)
  apply mul_le_mul_of_nonneg_left _ (log_nonneg hq')
  calc
    _ ≤ ∑ _p ∈ s with ¬ _p ≤ N, 1/(N:ℝ) := by
      refine sum_le_sum (fun p ph => one_div_le_one_div_of_le hN0 ?_)
      exact_mod_cast (lt_of_not_ge (mem_filter.mp ph).2).le
    _ ≤ _ := by
      rw [sum_const, nsmul_eq_mul, ← mul_div_assoc, mul_one]
      exact div_le_div_of_nonneg_right (by exact_mod_cast card_filter_le s _) hN0.le

/-- Explicit superlinear range. The threshold is deliberately conservative. -/
theorem sparse_power {q : ℕ} (hq : 13000 ≤ log (q:ℝ)) {s : Finset ℕ}
    (hp : ∀ p ∈ s, p.Prime ∧ q < p) (hc : s.card ^ 21 ≤ q ^ 22) :
    (∑ p ∈ s, 1/(p:ℝ)) ≤ 1/20 := by
  have hlog : 0 < log (q:ℝ) := by linarith
  have hq1 : 1 ≤ q := by
    by_contra! h
    rw [show q = 0 by omega,Nat.cast_zero,log_zero] at hlog
    exact (lt_irrefl _ hlog)
  let m := max q s.card
  have hmq : q ≤ m := le_max_left _ _
  have hms : s.card ≤ m := le_max_right _ _
  have hm0 : 0 < (m:ℝ) := by exact_mod_cast (show 0 < m by omega)
  have hm : m^21 ≤ q^22 := by
    rcases le_total q s.card with h|h
    · simpa [m,max_eq_right h] using hc
    simp only [m,max_eq_left h]
    exact Nat.pow_le_pow_right hq1 (by decide)
  have hml : (21:ℝ)*log m ≤ 22*log q := by
    have he := Real.log_le_log (by positivity : 0 < (m:ℝ)^21)
      (by exact_mod_cast hm : (m:ℝ)^21 ≤ (q:ℝ)^22)
    simpa only [log_pow,Nat.cast_ofNat] using he
  have hk : log 1024 ≤ 7 := by
    rw [show (1024:ℝ) = 2^10 by norm_num, log_pow]
    norm_num
    linarith only [log_two_lt_d9]
  have ht : (s.card:ℝ)/(1024*m) ≤ 1/1024 := by
    rw [div_le_iff₀ (by positivity : (0:ℝ) < 1024*m)]
    linarith only [show (s.card:ℝ) ≤ m by exact_mod_cast hms]
  have hx := split_bound (N:=1024*m) hq1 (by omega) hp
  rw [Nat.cast_mul,Nat.cast_ofNat,log_mul (by norm_num) hm0.ne'] at hx
  apply le_of_mul_le_mul_left _ hlog
  linarith only [hx,hml,hk,hq,mul_le_mul_of_nonneg_left ht hlog.le]

/-- For any fixed linear growth rate the reciprocal sums tend uniformly to zero. -/
theorem sparse_linear_eps (C : ℕ) {ε : ℝ} (he : 0 < ε) :
    ∃ Q : ℕ, ∀ q : ℕ, Q ≤ q → ∀ s : Finset ℕ, (∀ p ∈ s, p.Prime ∧ q < p) →
      s.card ≤ C*q → (∑ p ∈ s, 1/(p:ℝ)) ≤ ε := by
  obtain ⟨K,hK⟩ := exists_nat_gt ((C:ℝ)/(ε/2))
  have he' : 0 < ε/2 := by positivity
  have hK0 : 0 < (K:ℝ) := lt_of_le_of_lt (by positivity) hK
  have hK1 : 1 ≤ K := by exact_mod_cast (show 0 < K by exact_mod_cast hK0)
  obtain ⟨Q,hQ⟩ := exists_nat_gt (exp ((log K + 8)/(ε/2)))
  refine ⟨max Q 2,?_⟩
  intro q hq s hp hc
  have hq' : exp ((log K + 8)/(ε/2)) < (q:ℝ) :=
    hQ.trans_le (by exact_mod_cast (max_le_iff.mp hq).1)
  have hq0 : 0 < (q:ℝ) := lt_trans (exp_pos _) hq'
  have hlog : 0 < log (q:ℝ) := log_pos (by exact_mod_cast (by omega : 1 < q))
  have ht := (div_lt_iff₀ he').mp ((lt_log_iff_exp_lt hq0).mpr hq')
  have hb : (s.card:ℝ)/(K*q) ≤ ε/2 := by
    rw [div_le_iff₀ (by positivity : (0:ℝ) < K*q)]
    have hC : (C:ℝ) ≤ ε/2 * K := by rw [mul_comm]; exact ((div_lt_iff₀ he').mp hK).le
    rw [← mul_assoc]
    exact le_trans (by exact_mod_cast hc : (s.card:ℝ) ≤ C*q)
      (mul_le_mul_of_nonneg_right hC hq0.le)
  have hx := split_bound (N:=K*q) (show 1 ≤ q by omega)
    (Nat.le_mul_of_pos_left q hK1) hp
  rw [Nat.cast_mul,log_mul hK0.ne' hq0.ne'] at hx
  apply le_of_mul_le_mul_left _ hlog
  linarith only [hx,ht,mul_le_mul_of_nonneg_left hb hlog.le]

theorem sparse_linear (C : ℕ) :
    ∃ Q : ℕ, ∀ q : ℕ, Q ≤ q → ∀ s : Finset ℕ, (∀ p ∈ s, p.Prime ∧ q < p) →
      s.card ≤ C*q → (∑ p ∈ s, 1/(p:ℝ)) ≤ 1/20 := by
  obtain ⟨N,hN⟩ := exists_nat_gt (exp 13000)
  refine ⟨max N (C^21),?_⟩
  intro q hq s hp hc
  have hq' : exp 13000 < (q:ℝ) :=
    hN.trans_le (by exact_mod_cast (max_le_iff.mp hq).1)
  have hl := (lt_log_iff_exp_lt (lt_trans (exp_pos _) hq')).mpr hq'
  apply sparse_power hl.le hp
  refine (Nat.pow_le_pow_left hc 21).trans ?_
  rw [mul_pow,show q^22 = q*q^21 by ring]
  exact Nat.mul_le_mul_right _ (max_le_iff.mp hq).2

end FareyProfile.Growth
#print axioms FareyProfile.Growth.split_bound
#print axioms FareyProfile.Growth.sparse_power
#print axioms FareyProfile.Growth.sparse_linear_eps
#print axioms FareyProfile.Growth.sparse_linear
