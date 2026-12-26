import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan
import Mathlib.Tactic.FieldSimp
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Tactic.LinearCombination
import Mathlib.Algebra.Field.Periodic
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-! Upper and lower estimates for the normalized cubic standing-wave test.
With s = sin(p + δ), c = cos(p + δ), g is the p derivative of f at fixed δ.
The algebraic step uses s²+c²=1. We then verify the trigonometric derivative
and construct an explicit phase. The field-equation reduction is separate. -/
namespace WaveBound
def f (p s c : ℝ) := (2*p^2+3*s^2)*c-5*p*s
def g (p s c : ℝ) := -p*c + (1-2*p^2-9*s^2)*s

theorem identity (p s c : ℝ) (unit : s^2 + c^2 = 1) :
    c*f p s c - s*g p s c = 2*(p-s*c)^2 + 8*s^4 := by
  unfold f g
  linear_combination (2*p^2+s^2)*unit

theorem projection (p s c : ℝ) (unit : s^2 + c^2 = 1) :
    p^4 ≤ (1+p^2)*(c*f p s c-s*g p s c) := by
  have cert :
      (1+p^2)*(c*f p s c-s*g p s c) - p^4 =
      (p*c-(1+p^2)*s)^2 + (1+p^2)*(p*c-s)^2 + p^2*s^2 + 6*(1+p^2)*s^4 := by
    unfold f g
    linear_combination (3*s^2*(1+p^2)+p^4)*unit
  apply sub_nonneg.mp
  rw [cert]
  positivity

theorem bound (p s c : ℝ) (unit : s^2 + c^2 = 1) :
    p^8 ≤ (1+p^2)^2*(f p s c ^ 2 + g p s c ^ 2) := by
  have e : (c*f p s c-s*g p s c)^2 + (s*f p s c+c*g p s c)^2 =
      f p s c ^ 2 + g p s c ^ 2 := by
    linear_combination (f p s c ^ 2+g p s c ^ 2)*unit
  have h := projection p s c unit
  have hh := mul_self_le_mul_self (by positivity : (0:ℝ) ≤ p^4) h
  rw [← e, mul_add]
  apply le_add_of_le_of_nonneg _ (by positivity)
  convert hh using 1 <;> ring

theorem simple (p s c : ℝ) (hp : 0 < p) (unit : s^2 + c^2 = 1)
    (zero : f p s c = 0) : s*g p s c < 0 := by
  have h : 0 < (1+p^2)*(c*f p s c-s*g p s c) :=
    lt_of_lt_of_le (by positivity) (projection p s c unit)
  have k := pos_of_mul_pos_right h (by positivity)
  simpa [zero] using k

/-- Quantitative consequence for the two real scalar combinations in cubic_witness.md.
    The combinations themselves, A=F3 and B=−p dF3/dp, are hypotheses. -/
theorem residual (p s c A B : ℝ) (hp : 0 < p) (unit : s^2+c^2 = 1)
    (hA : A = -4*p^6*f p s c) (hB : B = -6*A+4*p^7*g p s c) :
    16*p^22 ≤ (1+p^2)^2*(p^2+37)*(A^2+B^2) := by
  have e : -((p*c+6*s)*A+s*B) = 4*p^7*(c*f p s c-s*g p s c) := by
    rw [hB, hA]
    ring
  have u : 4*p^11 ≤ (1+p^2)*(-((p*c+6*s)*A+s*B)) := by
    rw [e]
    convert mul_le_mul_of_nonneg_left (projection p s c unit)
      (show 0 ≤ 4*p^7 by positivity) using 1 <;> ring
  have v : ((p*c+6*s)*A+s*B)^2 ≤ (p^2+37)*(A^2+B^2) := by
    have v1 : (p*c+6*s)^2+s^2 ≤ p^2+37 := by
      have eq : p^2+37-((p*c+6*s)^2+s^2) = (p*s-6*c)^2+c^2 := by
        linear_combination -(p^2+37)*unit
      apply sub_nonneg.mp
      rw [eq]
      positivity
    apply le_trans _ (mul_le_mul_of_nonneg_right v1 (show 0 ≤ A^2+B^2 by positivity))
    nlinarith only [sq_nonneg ((p*c+6*s)*B-s*A)]
  have sq := mul_self_le_mul_self (by positivity : (0:ℝ) ≤ 4*p^11) u
  calc
    16*p^22 = (4*p^11)*(4*p^11) := by ring
    _ ≤ _ := sq
    _ = (1+p^2)^2*((p*c+6*s)*A+s*B)^2 := by ring
    _ ≤ _ := by
      rw [mul_assoc ((1+p^2)^2)]
      exact mul_le_mul_of_nonneg_left v (sq_nonneg _)

/-- Better uniform order as p tends to zero. This certificate applies only
    to the displayed pair of combinations, in the normalization of the note. -/
theorem residualOrder (p s c A B : ℝ) (hp : 0 < p) (unit : s^2+c^2 = 1)
    (hA : A = -4*p^6*f p s c) (hB : B = -6*A+4*p^7*g p s c) :
    16*p^20 ≤ 50*(1+p^2)^2*(A^2+B^2) := by
  let H := c*f p s c-s*g p s c
  let X := (1+p^2)*H
  have hx : p^4 ≤ X := projection p s c unit
  have hx2 : p^8 ≤ X^2 := by
    convert mul_self_le_mul_self (by positivity : (0:ℝ) ≤ p^4) hx using 1 <;> ring
  have hs : p^6*s^2 ≤ X^2 := by
    by_cases h : s^2 ≤ p^2
    · apply le_trans _ hx2
      convert mul_le_mul_of_nonneg_left h (show 0 ≤ p^6 by positivity) using 1
      ring
    · have a : p^6 ≤ s^6 := by
        convert pow_le_pow_left₀ (sq_nonneg p) (le_of_not_ge h) 3 using 1 <;> ring
      have b : s^4 ≤ X := by
        unfold X H
        rw [identity p s c unit]
        have z : 0 ≤ p^2*(2*(p-s*c)^2+8*s^4) := by positivity
        nlinarith only [z, sq_nonneg (p-s*c), sq_nonneg (s^2)]
      apply le_trans (mul_le_mul_of_nonneg_right a (sq_nonneg s))
      convert mul_self_le_mul_self (by positivity : (0:ℝ) ≤ s^4) b using 1 <;> ring
  let T := 7*p^2+43*s^2
  have ht : 0 < T := by unfold T; positivity
  have coeff : (p*c+6*s)^2+s^2 ≤ T := by
    have eq : T-((p*c+6*s)^2+s^2) = 7*p^2*s^2+6*(p*c-s)^2 := by
      unfold T
      linear_combination -7*p^2*unit
    apply sub_nonneg.mp
    rw [eq]
    positivity
  have cauchy : ((p*c+6*s)*A+s*B)^2 ≤ T*(A^2+B^2) := by
    apply le_trans _ (mul_le_mul_of_nonneg_right coeff (show 0 ≤ A^2+B^2 by positivity))
    nlinarith only [sq_nonneg ((p*c+6*s)*B-s*A)]
  have pre : p^6*T ≤ 50*X^2 := by
    unfold T
    nlinarith only [hx2,hs]
  have eq : (p*c+6*s)*A+s*B = -(4*p^7*H) := by
    unfold H
    rw [hB,hA]
    ring
  apply le_of_mul_le_mul_right _ ht
  calc
    16*p^20*T = 16*p^14*(p^6*T) := by ring
    _ ≤ 16*p^14*(50*X^2) := mul_le_mul_of_nonneg_left pre (by positivity)
    _ = 50*(1+p^2)^2*((p*c+6*s)*A+s*B)^2 := by rw [eq]; unfold X; ring
    _ ≤ 50*(1+p^2)^2*(T*(A^2+B^2)) := mul_le_mul_of_nonneg_left cauchy (by positivity)
    _ = _ := by ring

#print axioms residualOrder
#print axioms residual
#print axioms identity
#print axioms projection
#print axioms bound
#print axioms simple
noncomputable def signal (δ p : ℝ) := f p (Real.sin (p+δ)) (Real.cos (p+δ))
noncomputable def third (δ p : ℝ) := -4*p^6*signal δ p

theorem signal_derivative (p δ : ℝ) : HasDerivAt (signal δ)
    (g p (Real.sin (p+δ)) (Real.cos (p+δ))) p := by
  have h := hasDerivAt_id' p
  have hs := (h.add_const δ).sin
  have hc := (h.add_const δ).cos
  have a := (((h.pow 2).const_mul 2).add ((hs.pow 2).const_mul 3)).mul hc
  have b := (h.const_mul 5).mul hs
  convert a.sub b using 1
  · rfl
  simp only [g, Pi.add_apply, Pi.pow_apply]
  linear_combination -6*Real.sin (p+δ)*(Real.sin_sq_add_cos_sq (p+δ))

theorem third_derivative (p δ : ℝ) :
    HasDerivAt (third δ) (-24*p^5*signal δ p -
        4*p^6*g p (Real.sin (p+δ)) (Real.cos (p+δ))) p := by
  convert (((hasDerivAt_id' p).pow 6).const_mul (-4)).mul (signal_derivative p δ) using 1
  · rfl
  simp only [Pi.pow_apply]
  ring

theorem derivativeBound (p δ : ℝ) (hp : 0 < p) :
    16*p^20 ≤ 50*(1+p^2)^2*((third δ p)^2+(-p*deriv (third δ) p)^2) := by
  apply residualOrder p _ _ _ _ hp (Real.sin_sq_add_cos_sq (p+δ))
  · rfl
  · rw [(third_derivative p δ).deriv]
    unfold third
    ring

theorem control (p : ℝ) :
    third (-p) p = -8*p^8 ∧ -p*deriv (third (-p)) p = 44*p^8 := by
  rw [(third_derivative p (-p)).deriv]
  simp only [third, signal, f, g, add_neg_cancel, Real.sin_zero, Real.cos_zero]
  constructor <;> ring

#print axioms signal_derivative
#print axioms third_derivative
#print axioms derivativeBound
#print axioms control
/-- Squared Euclidean norm, with δ held fixed inside deriv. -/
noncomputable def energy (p δ : ℝ) :=
  (third δ p)^2+(-p*deriv (third δ) p)^2

/-- Only choose the witness phase AFTER computing the fixed-phase derivative. -/
noncomputable def witnessPhase (p : ℝ) := 2*Real.arctan (p/2)-p

theorem witnessCircle (p : ℝ) :
    Real.sin (p+witnessPhase p) = (4*p)/(4+p^2) ∧
    Real.cos (p+witnessPhase p) = (4-p^2)/(4+p^2) := by
  have arg : p+witnessPhase p = 2*Real.arctan (p/2) := by unfold witnessPhase; ring
  rw [arg,Real.sin_two_mul,Real.cos_two_mul,Real.sin_arctan,Real.cos_arctan]
  constructor <;> field_simp <;> rw [Real.sq_sqrt (by positivity)] <;> ring

theorem witnessValues (p : ℝ) :
    third (witnessPhase p) p = 8*p^10*(p^4+14*p^2+88)/(p^2+4)^3 ∧
    -p*deriv (third (witnessPhase p)) p =
      -4*p^10*(19*p^4+224*p^2+1744)/(p^2+4)^3 := by
  rw [(third_derivative p (witnessPhase p)).deriv]
  unfold third signal f g
  rw [(witnessCircle p).1,(witnessCircle p).2]
  constructor <;> field_simp <;> ring

theorem witnessUpper (p : ℝ) :
    (1+p^2)^2 * energy p (witnessPhase p) ≤ 152^2 * p^20 := by
  unfold energy
  rw [(witnessValues p).1,(witnessValues p).2]
  field_simp
  apply sub_nonneg.mp
  ring_nf
  positivity

/-- The lower envelope has the stated scale at all positive p.
    The constants are sufficient, with no optimality assertion. -/
theorem envelope (p : ℝ) (hp : 0 < p) :
    (∀ δ : ℝ, 16*p^20 ≤ 50*(1+p^2)^2*energy p δ) ∧
    (∃ δ : ℝ, (1+p^2)^2*energy p δ ≤ 152^2*p^20) :=
  ⟨fun δ => derivativeBound p δ hp, witnessPhase p, witnessUpper p⟩

#print axioms witnessCircle
#print axioms witnessValues
#print axioms witnessUpper
#print axioms envelope

/-- A minimizing phase actually exists, and its energy has both bounds. -/
theorem minimum (p : ℝ) (hp : 0 < p) :
    ∃ δ : ℝ, (∀ θ : ℝ, energy p δ ≤ energy p θ) ∧
      16*p^20 ≤ 50*(1+p^2)^2*energy p δ ∧
      (1+p^2)^2*energy p δ ≤ 152^2*p^20 := by
  have cont : Continuous (energy p) := by
    change Continuous (fun δ => energy p δ)
    simp only [energy, (third_derivative p _).deriv, third, signal, f, g]
    fun_prop
  have per : Function.Periodic (energy p) (2*Real.pi) := by
    intro θ
    simp only [energy, (third_derivative p _).deriv, third, signal,
      ← add_assoc, Real.sin_periodic (p+θ), Real.cos_periodic (p+θ)]
  obtain ⟨δ, _, hδ⟩ := isCompact_Icc.exists_isMinOn
    (Set.nonempty_Icc.mpr (le_add_of_nonneg_right Real.two_pi_pos.le :
      (0 : ℝ) ≤ 0+2*Real.pi)) cont.continuousOn
  have h : ∀ θ : ℝ, energy p δ ≤ energy p θ := by
    intro θ
    have mem : energy p θ ∈ Set.range (energy p) := ⟨θ, rfl⟩
    rw [← per.image_Icc Real.two_pi_pos 0] at mem
    obtain ⟨φ, hφ, e⟩ := mem
    rw [← e]
    exact hδ hφ
  refine ⟨δ, h, (envelope p hp).1 δ, ?_⟩
  exact le_trans (mul_le_mul_of_nonneg_left (h (witnessPhase p)) (by positivity))
    (witnessUpper p)

#print axioms minimum
end WaveBound
