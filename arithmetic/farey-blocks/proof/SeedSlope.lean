import SeedPieces
import PairCore

/-! The two primes 23 and 29 suffice to force a nonpositive secant
on the upper interval. Further prime powers preserve this property
when the lower endpoint is rescaled by the product of 1 - 1/p. -/
noncomputable section
namespace FareyProfile.Seed
open Finset

private def width (n : ℕ) := ∏ p ∈ n.primeFactors, (1-1/(p:ℝ))

private def falls (n : ℕ) := ∀ [NeZero n], ∀ {x y : ℝ},
    29/3 ≤ x * width n → x ≤ y → y ≤ 12 →
    blockKernel n y 1 1 ≤ blockKernel n x 1 1

private theorem width_pos (n : ℕ) : 0 < width n := by
  refine prod_pos fun p hp => ?_
  have h : (1:ℝ) < p := by exact_mod_cast (Nat.mem_primeFactors.mp hp).1.one_lt
  exact sub_pos.mpr ((div_lt_one (by linarith : (0:ℝ)<p)).mpr h)

private theorem core_scaled (z : ℝ) {t : ℝ} (ht : 1 ≤ t) :
    coreGap z t = t * coreGap (z/t) 1 := by
  have h := block_scale 1 z ht
  simp only [blockKernel,sign_one,one_mul,kernel_diag] at h
  exact h

private theorem scaled_low {t x y : ℝ} (ht : 1 ≤ t) (hx : 29/3*t ≤ x)
    (hxy : x ≤ y) (hy : y ≤ 176/15*t) :
    coreGap y t - coreGap x t ≤ (-96)/10^9*(y-x) := by
  have hp := zero_lt_one.trans_le ht
  have h := slope_low ((le_div_iff₀ hp).mpr hx) (div_le_div_of_nonneg_right hxy hp.le)
    ((div_le_iff₀ hp).mpr hy)
  rw [core_scaled y ht,core_scaled x ht,← mul_sub]
  apply (mul_le_mul_of_nonneg_left h hp.le).trans
  exact le_of_eq (by field_simp)

private theorem pair_falls : falls (23*29) := by
  intro _ x y hx hxy hy
  have hp : Nat.Prime 23 := by decide
  have hq : Nat.Prime 29 := by decide
  rw [width,Nat.primeFactors_mul hp.ne_zero hq.ne_zero,
    hp.primeFactors,hq.primeFactors,singleton_union] at hx
  norm_num at hx
  have h0 := slope_high (by linarith only [hx]) hxy hy
  have h1 := scaled_low (t:=23/22) (by norm_num) (by linarith only [hx]) hxy (by linarith only [hy])
  have h2 := scaled_low (t:=29/28) (by norm_num) (by linarith only [hx]) hxy (by linarith only [hy])
  have h3 := scaled_low (t:=23/22*(29/28)) (by norm_num) (by linarith only [hx]) hxy
    (by linarith only [hy])
  rw [pair_core_eq hp hq (by decide) (by decide) hy,
    pair_core_eq hp hq (by decide) (by decide) (hxy.trans hy)]
  norm_num [pairCore,unitMass,flatMass,flatRatio] at h0 h1 h2 h3 ⊢
  linarith only [h0,h1,h2,h3,hxy]

private theorem append_falls {n p e : ℕ} (hn : 0 < n) (ho : Odd n) (hp : p.Prime)
    (h5 : 5 ≤ p) (he : 0 < e) (hc : n.Coprime (p^e)) (h : falls n) :
    falls (n*p^e) := by
  intro _ x y hx hxy hy
  let : NeZero n := ⟨hn.ne'⟩
  let : NeZero p := ⟨hp.ne_zero⟩
  obtain ⟨hu,hv,hw⟩ := sparse_weights h5
  have hw' := zero_lt_one.trans_le hw
  have hx' : 0 < x := pos_of_mul_pos_left (lt_of_lt_of_le (by norm_num) hx) (width_pos _).le
  have hwid : width (n*p^e) = (1-1/(p:ℝ)) * width n := by
    rw [mul_comm n]
    exact prime_prod hp he hn hc.symm _
  have hxs : 29/3 ≤ x / flatRatio p * width n := by
    rw [hwid,← mul_assoc] at hx
    have hpe : (5:ℝ) ≤ p := by exact_mod_cast h5
    have hpn : (0:ℝ) < p := by linarith
    rw [flatRatio,div_div_eq_mul_div,show x*((p:ℝ)-1)/p = x*(1-1/(p:ℝ)) by field_simp]
    exact hx
  rw [block_fold ho hp h5 he hc hy,block_fold ho hp h5 he hc (hxy.trans hy)]
  apply add_le_add
  · exact mul_le_mul_of_nonneg_left
      (h (hxs.trans (mul_le_mul_of_nonneg_right (div_le_self hx'.le hw) (width_pos n).le))
        hxy hy) hu.le
  exact mul_le_mul_of_nonneg_left
    (h hxs (div_le_div_of_nonneg_right hxy hw'.le)
      ((div_le_self (hx'.le.trans hxy) hw).trans hy)) (mul_pos hv hw').le

private theorem tail_falls {m : ℕ} (hm : 0 < m) (ho : Odd m)
    (hc : Nat.Coprime (23*29) m) (pr : ∀ q ∈ m.primeFactors, 11 < q) :
    falls (23*29*m) := by
  refine odd_induction (P := fun k => Nat.Coprime (23*29) k →
      (∀ q ∈ k.primeFactors, 11 < q) → falls (23*29*k)) ?_ ?_ m hm ho hc pr
  · intro _ _
    rw [mul_one]
    exact pair_falls
  intro p e k hp _ he hk hok hpk ih hcop ht
  rw [Nat.primeFactors_mul (pow_ne_zero e hp.ne_zero) hk.ne',
    Nat.primeFactors_pow p he.ne',hp.primeFactors,Finset.singleton_union] at ht
  obtain ⟨hp',hk'⟩ := Nat.coprime_mul_iff_right.mp hcop
  have h5 := ht p (mem_insert_self _ _)
  rw [show 23*29*(p^e*k) = 23*29*k*p^e by ring]
  intro _ x y hx hxy hy
  exact append_falls (Nat.mul_pos (by decide) hk) ((by decide : Odd (23*29)).mul hok)
    hp (by omega) he (hp'.mul_left hpk.symm)
    (ih hk' (fun q hq => ht q (mem_insert_of_mem hq))) hx hxy hy

theorem seed_slopes {R : ℕ} [NeZero R] (ho : Odd R) (sr : Squarefree R)
    (pr : ∀ q ∈ R.primeFactors, 11 < q) (hc : 23 ∣ R ∧ 29 ∣ R)
    (hw : (827:ℝ)/1000 ≤ ∏ p ∈ R.primeFactors, (1-1/(p:ℝ))) {x y : ℝ}
    (hx : swapRoot ≤ x) (hxy : x ≤ y) (hy : y ≤ 12) :
    blockKernel R y 1 1 ≤ blockKernel R x 1 1 := by
  have hf : falls R := by
    obtain ⟨m,rfl⟩ := (by decide : Nat.Coprime 23 29).mul_dvd_of_dvd_of_dvd hc.1 hc.2
    have hd : m ∣ 23*29*m := dvd_mul_left _ _
    intro _ z t hz hzt ht
    exact tail_falls (Nat.pos_of_dvd_of_pos hd (NeZero.pos _)) (ho.of_dvd_nat hd)
      (Nat.coprime_of_squarefree_mul sr)
      (fun q hq => pr q (Nat.primeFactors_mono hd (NeZero.ne _) hq)) hz hzt ht
  apply hf _ hxy hy
  exact (by norm_num [swapRoot] : (29:ℝ)/3 ≤ swapRoot * (827/1000)).trans
    (mul_le_mul hx hw (by norm_num) ((by norm_num [swapRoot] : 0 ≤ swapRoot).trans hx))

end FareyProfile.Seed
#print axioms FareyProfile.Seed.seed_slopes
