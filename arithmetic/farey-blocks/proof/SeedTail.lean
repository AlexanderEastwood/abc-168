import TailBuild
import MinimalBlock
import BlockAffine

noncomputable section
namespace FareyProfile.Seed
open Finset
open FareyMoment.Walk.Fourth (product_bounds)

def Rich (Q : Finset ℕ) : Prop :=
  (∀ q ∈ Q, Nat.Prime q ∧ 10000000 < q) ∧ (∑ q ∈ Q, 1/(q:ℝ)) < 1/5000000

def yieldQ (Q : Finset ℕ) := ∏ q ∈ Q, (1+tailDelta q)

theorem rich_erase {Q : Finset ℕ} (h : Rich Q) (q : ℕ) : Rich (Q.erase q) := by
  refine ⟨fun p hp => h.1 p (mem_of_mem_erase hp),?_⟩
  exact (sum_le_sum_of_subset_of_nonneg (erase_subset q Q)
    (fun _ _ _ => by positivity)).trans_lt h.2

private theorem rich_delta {p : ℕ} (hp : 10000000 < p) :
    (0 ≤ tailDelta p ∧ tailDelta p ≤ 1) ∧ tailDelta p ≤ 2*(1/(p:ℝ))^2 := by
  have hx : (10000000:ℝ) < p := by exact_mod_cast hp
  have hd : 0 < (p:ℝ)^2 - 2*p - 1 := by nlinarith
  have hp0 : 0 < (p:ℝ) := by linarith
  unfold tailDelta
  refine ⟨⟨(one_div_pos.mpr hd).le,(div_le_one hd).mpr (by nlinarith)⟩,?_⟩
  rw [show 2*(1/(p:ℝ))^2 = 2/(p:ℝ)^2 by ring,div_le_div_iff₀ hd (by positivity)]
  nlinarith

theorem rich_upper {Q : Finset ℕ} (h : Rich Q) :
    yieldQ Q * (1-2/(5000000:ℝ)^2) ≤ 1 := by
  have hd (p : ℕ) (hp : p ∈ Q) := rich_delta (h.1 p hp).2
  have hs : (∑ q ∈ Q, tailDelta q) ≤ 2/(5000000:ℝ)^2 := by
    calc
      _ ≤ ∑ q ∈ Q, 2*(1/(q:ℝ))^2 := sum_le_sum fun q hq => (hd q hq).2
      _ = 2*∑ q ∈ Q, (1/(q:ℝ))^2 := (mul_sum _ _ _).symm
      _ ≤ 2*(∑ q ∈ Q, 1/(q:ℝ))^2 := mul_le_mul_of_nonneg_left
        (sum_sq_le_sq_sum_of_nonneg fun _ _ => by positivity) (by norm_num)
      _ ≤ _ := by
        have hpos : 0 ≤ ∑ q ∈ Q, 1/(q:ℝ) := sum_nonneg fun _ _ => by positivity
        nlinarith only [pow_le_pow_left₀ hpos h.2.le 2]
  have hy : 0 ≤ yieldQ Q := prod_nonneg fun q hq =>
    add_nonneg zero_le_one (hd q hq).1.1
  refine (mul_le_mul_of_nonneg_left ((sub_le_sub_left hs 1).trans
    (product_bounds Q (fun p => tailDelta p) (fun p hp => (hd p hp).1)).1) hy).trans ?_
  rw [yieldQ,← prod_mul_distrib]
  conv_rhs => rw [← prod_const_one (s:=Q)]
  refine prod_le_prod₀ ?_ ?_
  · intro p hp
    obtain ⟨h0,h1⟩ := (hd p hp).1
    exact mul_nonneg (by linarith) (sub_nonneg.mpr h1)
  · intro p _
    nlinarith [sq_nonneg (tailDelta p)]

theorem rich_floor {N : ℕ} [NeZero N] (h : Rich N.primeFactors) :
    2999999/250000 ≤ 12*floorDensity N ∧
    999/1000 ≤ ∏ p ∈ N.primeFactors, (1-1/(p:ℝ)) := by
  let f := fun q : ℕ => 1/(q:ℝ)
  have hf (q : ℕ) (hq : q ∈ N.primeFactors) : 0 ≤ f q ∧ f q ≤ 1/2 := by
    have hx : (10000000:ℝ) < q := by exact_mod_cast (h.1 q hq).2
    unfold f
    exact ⟨by positivity,one_div_le_one_div_of_le (by norm_num) (by linarith)⟩
  have hs : (∑ q ∈ N.primeFactors, f q) < 1/5000000 := h.2
  have ht (q : ℕ) (hq : q ∈ N.primeFactors) :
      0 ≤ 3/2*f q ∧ 3/2*f q ≤ 1 := by
    obtain ⟨h0,h1⟩ := hf q hq
    constructor <;> linarith
  have hp := (product_bounds N.primeFactors (fun q => 3/2*f q) ht).1
  rw [← mul_sum] at hp
  have hfloor : 1 - 3/2*(∑ q ∈ N.primeFactors, f q) ≤ floorDensity N := by
    refine hp.trans (prod_le_prod₀ (fun q hq => sub_nonneg.mpr (ht q hq).2) ?_)
    intro q hq
    obtain ⟨h0,h1⟩ := hf q hq
    change 1 - 3/2*f q ≤ baseWeight (f q)
    unfold baseWeight
    nlinarith [pow_nonneg h0 3]
  have hl := (product_bounds N.primeFactors f
    (fun q hq => ⟨(hf q hq).1, (hf q hq).2.trans (by norm_num)⟩)).1
  refine ⟨by linarith only [hfloor,hs],?_⟩
  exact le_trans (by linarith only [hs]) hl

private theorem rich_moment {N : ℕ} (h : Rich N.primeFactors) :
    diagMoment N = diagMass N * yieldQ N.primeFactors := by
  rw [diagMoment,diagMass,yieldQ,← prod_mul_distrib]
  refine prod_congr rfl fun p hp => ?_
  have hx : (10000000:ℝ) < p := by exact_mod_cast (h.1 p hp).2
  have h₁ : 0 < (p:ℝ)-1 := by linarith
  have h₂ : 0 < (p:ℝ)^2-1 := by nlinarith
  have h₃ : 0 < (p:ℝ)*((p:ℝ)-2)-1 := by nlinarith
  unfold unitMass flatMass flatRatio tailDelta
  field_simp
  ring

theorem rich_fold {R N : ℕ} [NeZero R] [NeZero N] (ho : Odd R) (hn : Odd N)
    (hc : R.Coprime N) (h : Rich N.primeFactors) {A C : ℝ}
    (ha : ∀ z : ℝ, 2999999/250000 ≤ z → z ≤ 12 → blockKernel R z 1 1 = A-C*z) :
    blockKernel (R*N) 12 1 1 = diagMass N * (A*yieldQ N.primeFactors - 12*C) := by
  have h5 (q : ℕ) (hq : q ∈ N.primeFactors) : 5 ≤ q := by have := (h.1 q hq).2; omega
  have hdiag (t : ℝ) (ht : 1 ≤ t) (hf : t * floorDensity N ≤ 1) :
      blockKernel R 12 t t = A*t-12*C := by
    have ht' : 0 < t := zero_lt_one.trans_le ht
    have hl : 2999999/250000 ≤ 12/t := by
      refine (rich_floor h).1.trans ?_
      rw [le_div_iff₀ ht']
      linarith only [hf]
    have hu : 12/t ≤ 12 := div_le_self (by norm_num) ht
    rw [block_scale R 12 ht,ha _ hl hu]
    field_simp
  have hcrt : blockKernel (R*N) 12 1 1 = signAvg N (blockKernel R 12) := by
    simpa only [blockKernel,mul_one] using block_crt hc 12
  rw [hcrt,sign_affine hn h5 _ (block_no_marks ho le_rfl) hdiag,rich_moment h]
  ring

end FareyProfile.Seed
#print axioms FareyProfile.Seed.rich_erase
#print axioms FareyProfile.Seed.rich_upper
#print axioms FareyProfile.Seed.rich_floor
#print axioms FareyProfile.Seed.rich_fold
