import Profile
/-! The sum of the independent Poisson increments has exactly the two
Poisson marginals of mean α, independently. -/
noncomputable section
namespace FareyProfile
open Finset.HasAntidiagonal

theorem convolution (a b : ℝ) (n : ℕ) :
    ∑ t ∈ antidiagonal n, mass a t.1 * mass b t.2 = mass (a+b) n := by
  rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ (fun i j => mass a i * mass b j)]
  unfold mass
  rw [neg_add,Real.exp_add,add_pow,Finset.sum_div,Finset.mul_sum]
  refine Finset.sum_congr rfl fun k hk => ?_
  have h := Nat.choose_mul_factorial_mul_factorial (Nat.le_of_lt_succ (Finset.mem_range.mp hk))
  have he : (n.factorial : ℝ) = (n.choose k : ℝ) * (k.factorial : ℝ) * (n-k).factorial :=
    by exact_mod_cast h.symm
  field_simp
  rw [he]
  ring

theorem convolve_joint (a b : ℝ) (n : ℕ × ℕ) :
    ∑ t ∈ antidiagonal n, joint a t.1 * joint b t.2 = joint (a+b) n := by
  unfold joint
  rw [← convolution, ← convolution, Finset.sum_mul_sum]
  rw [← Finset.sum_product']
  apply Finset.sum_bij (fun t _ => ((t.1.1,t.2.1),(t.1.2,t.2.2)))
  · intro x h
    rw [Finset.mem_product,mem_antidiagonal,mem_antidiagonal]
    have e := mem_antidiagonal.mp h
    exact ⟨congrArg Prod.fst e,congrArg Prod.snd e⟩
  · rintro ⟨⟨a,b⟩,⟨c,d⟩⟩ _ ⟨⟨e,f⟩,⟨g,h⟩⟩ _ heq
    simp_all
  · rintro ⟨⟨i,j⟩,⟨k,l⟩⟩ h
    simp only [Finset.mem_product,mem_antidiagonal] at h
    exact ⟨((i,k),(j,l)),mem_antidiagonal.mpr (Prod.ext h.1 h.2),rfl⟩
  · intro x _
    dsimp
    ring

abbrev Space := ℕ × ℕ

theorem regroup {g : Space × Space → ℝ} (h : Summable g) :
    (∑' z, g z) = ∑' n, ∑ z ∈ antidiagonal n, g z := by
  conv_rhs => congr; ext; rw [← Finset.sum_finset_coe, ← tsum_fintype (L := .unconditional _)]
  rw [← sigmaAntidiagonalEquivProd.tsum_eq g]
  exact (sigmaAntidiagonalEquivProd.summable_iff.mpr h).tsum_sigma'
    (fun n => (hasSum_fintype _).summable)

theorem add_rates {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    {f : Test} (h : Bounded f) (i j : ℕ) :
    poisStep a (poisStep b f) i j = poisStep (a+b) f i j := by
  let g : Space × Space → ℝ := fun z =>
    joint a z.1 * joint b z.2 * f (i+z.1.1+z.2.1) (j+z.1.2+z.2.2)
  have pos (z : Space × Space) : 0 ≤ joint a z.1 * joint b z.2 :=
    mul_nonneg (joint_nn ha _) (joint_nn hb _)
  have hsum : Summable g :=
    ((joint_one ha).summable.mul_of_nonneg (joint_one hb).summable
      (joint_nn ha) (joint_nn hb)).of_nonneg_of_le
        (fun z => mul_nonneg (pos z) (h _ _).1)
        (fun z => mul_le_of_le_one_right (pos z) (h _ _).2)
  have l : poisStep a (poisStep b f) i j = ∑' z, g z := by
    rw [hsum.tsum_prod]
    simp only [g,poisStep, mul_assoc, tsum_mul_left]
  rw [l,regroup hsum]
  unfold poisStep
  refine tsum_congr fun n => ?_
  rw [← convolve_joint,Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro x hx
  rw [← mem_antidiagonal.mp hx]
  simp only [g, Prod.fst_add,Prod.snd_add,add_assoc]

theorem reduce_rates {l : List ℝ} (hl : Good l) {f : Test} (hf : Bounded f) :
    iterate poisStep l f = poisStep l.sum f := by
  induction l with
  | nil =>
    funext i j
    change f i j = poisStep 0 f i j
    unfold poisStep
    rw [tsum_eq_single (0,0)]
    · simp [joint,mass]
    · rintro ⟨k,s⟩ h
      by_cases e : k = 0
      · have hs : s ≠ 0 := by rintro rfl; exact h (by simp [e])
        simp [joint,mass,zero_pow hs]
      · simp [joint,mass,zero_pow e]
  | cons a l ih =>
    have h : Good l := fun b hb => hl b (by simp [hb])
    change poisStep a (iterate poisStep l f) = poisStep (a+l.sum) f
    rw [ih h]
    funext i j
    exact add_rates (hl a (by simp)).1 (List.sum_nonneg (fun r hr => (h r hr).1)) hf _ _

def phi (a : ℝ) := 1 - ∑' z : ℕ × ℕ, joint a z * min 1 (Real.exp (-a)*flag z.1 z.2)

theorem profile_eq_phi {l : List ℝ} (hl : Good l) : profile l = phi l.sum := by
  have ht : Bounded (test l) := by
    intro i j
    unfold test flag
    exact ⟨le_min zero_le_one (by positivity),min_le_left _ _⟩
  rw [profile,reduce_rates hl ht]
  simp [poisStep, test, phi]

end FareyProfile
#print axioms FareyProfile.profile_eq_phi
