import SeedEval
import SeedExtend

/-! Boolean certificates for both endpoints of the prime threshold interval. -/
noncomputable section
namespace FareyProfile.Seed

def lineTest (v : Line) : Bool :=
  v.ok && decide (v.b < v.a ∧
    v.a * 2808999894000000 + 12*v.d*2808999893999999 <
      v.b * 2808999894000000 + 12*v.c*2808999893999999 ∧
    v.b * 2703999896000000 + 12*v.c*2703999895999999 <
      v.a * 2703999896000000 + 12*v.d*2703999895999999)

def cutTest (v : Line) : Bool :=
  v.ok && decide (v.b < v.a ∧
    v.a * 25000000000000 + 12*v.d*24999999999998 <
      v.b * 25000000000000 + 12*v.c*24999999999998)

def AffineOnEnd (l : List ℕ) (A C : ℝ) : Prop :=
  ∀ z : ℝ, 2999999/250000 ≤ z → z ≤ 12 → H l.prod z = A-C*z

theorem end_line {l : List ℕ} (hl : Valid l) {v : Line} (hv : v = evaluate l 1 1)
    (hok : v.ok = true) : AffineOnEnd l (v.start/scale l) (v.rate/scale l) := by
  have hp := scale_pos hl
  intro z hz hu
  subst v
  apply mul_left_cancel₀ hp.ne'
  rw [← eval_single hl hz hu hok,Line.atZ]
  field_simp

theorem line_spec {l : List ℕ} (hl : Valid l) {v : Line} (hv : v = evaluate l 1 1)
    (ht : lineTest v = true) : ∃ A C : ℝ, 0 < A ∧
    (tailDelta 53000000 < 12*C/A - 1 ∧ 12*C/A - 1 < tailDelta 52000000) ∧ AffineOnEnd l A C := by
  simp only [lineTest,Bool.and_eq_true,decide_eq_true_eq] at ht
  obtain ⟨hok,hba,h₁,h₂⟩ := ht
  have hb : (v.b:ℝ) < v.a := by exact_mod_cast hba
  have h1 : (v.a:ℝ)*2808999894000000 + 12*v.d*2808999893999999 <
      (v.b:ℝ)*2808999894000000 + 12*v.c*2808999893999999 := by exact_mod_cast h₁
  have h2 : (v.b:ℝ)*2703999896000000 + 12*v.c*2703999895999999 <
      (v.a:ℝ)*2703999896000000 + 12*v.d*2703999895999999 := by exact_mod_cast h₂
  have hp := scale_pos hl
  have hs : 0 < v.start := sub_pos.mpr hb
  refine ⟨_,_,div_pos hs hp,?_,end_line hl hv hok⟩
  rw [← mul_div_assoc,div_div_div_cancel_right₀ hp.ne']
  constructor
  · rw [lt_sub_iff_add_lt,lt_div_iff₀ hs]
    norm_num [Line.start,Line.rate,tailDelta]
    linarith only [h1]
  · rw [sub_lt_iff_lt_add,div_lt_iff₀ hs]
    norm_num [Line.start,Line.rate,tailDelta]
    linarith only [h2]

theorem cut_spec {l : List ℕ} (hl : Valid l) {v : Line} (hv : v = evaluate l 1 1)
    (ht : cutTest v = true) :
    ∃ a c : ℝ, 0 < a ∧ a < 12*c*(1-2/(5000000:ℝ)^2) ∧ AffineOnEnd l a c := by
  simp only [cutTest,Bool.and_eq_true,decide_eq_true_eq] at ht
  obtain ⟨hok,hba,h₁⟩ := ht
  have hb : (v.b:ℝ) < v.a := by exact_mod_cast hba
  have h1 : (v.a:ℝ)*25000000000000 + 12*v.d*24999999999998 <
      (v.b:ℝ)*25000000000000 + 12*v.c*24999999999998 := by exact_mod_cast h₁
  have hp := scale_pos hl
  have hs : 0 < v.start := sub_pos.mpr hb
  refine ⟨_,_,div_pos hs hp,?_,end_line hl hv hok⟩
  rw [← mul_div_assoc,div_mul_eq_mul_div,div_lt_div_iff_of_pos_right hp]
  unfold Line.start Line.rate
  linarith only [h1]

end FareyProfile.Seed
#print axioms FareyProfile.Seed.line_spec
#print axioms FareyProfile.Seed.cut_spec
