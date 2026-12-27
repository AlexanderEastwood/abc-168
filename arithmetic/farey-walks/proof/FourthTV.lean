import TV

/-! # Fourth step total variation
Write x = 1/p. U is the unit second-coordinate event and G is the good
event. The arithmetic input is given as local density and stationary mass
hypotheses. The final estimate is deterministic for any finite set of factors.
-/
noncomputable section
namespace FareyMoment.Walk.Fourth
open Finset

variable {Y : Type*} [Fintype Y]

def mass (a : Y → ℝ) (G : Y → Prop) [DecidablePred G] :=
  ∑ y, if G y then a y else 0

def loss (x : ℝ) := 2*x^2/(1-x^2)

theorem local_bounds (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1/3)
    (a b : Y → ℝ) (ha : ∑ y, a y = 1) (hb : ∑ y, b y = 1)
    (bn : ∀ y, 0 ≤ b y)
    (U G : Y → Prop) [DecidablePred U] [DecidablePred G]
    (sub : ∀ y, U y → G y)
    (um : mass b U = 1/(1+x)) (gm : mass b G = 1-loss x)
    (un : ∀ y, U y → a y = b y * (1-x^4))
    (low : ∀ y, ¬U y → b y * ((1-x^2)*(1-x)) ≤ a y)
    (eq : ∀ y, ¬U y → G y → a y = b y * ((1-x^2)*(1-x))) :
    tv a b ≤ x^2 ∧ mass a G = 1-3*x^2+2*x^3 := by
  let d := 1-x^4
  let e := (1-x^2)*(1-x)
  have h1 : 0 < 1+x := by positivity
  have h2 : 0 < 1-x^2 := by nlinarith
  have hd : d ≤ 1 := sub_le_self _ (by positivity)
  have he : e ≤ 1 := by dsimp [e]; nlinarith [mul_nonneg (sq_nonneg x) (show 0 ≤ 1-x by linarith)]
  constructor
  · have est (y : Y) : |a y-b y| ≤ a y-b y +
        2 * (b y * (1-e) + (if U y then b y else 0) * (e-d)) := by
      rw [abs_le]
      by_cases h : U y
      · rw [ite_eq_left h, un y h]
        change -(b y*d-b y+2*(b y*(1-e)+b y*(e-d))) ≤ b y*d-b y ∧
          b y*d-b y ≤ b y*d-b y+2*(b y*(1-e)+b y*(e-d))
        constructor <;> nlinarith [mul_le_mul_of_nonneg_left hd (bn y)]
      · rw [ite_eq_right h]
        have l : b y * e ≤ a y := low y h
        constructor <;> nlinarith [mul_le_mul_of_nonneg_left he (bn y)]
    rw [tv,div_le_iff₀ (by norm_num : (0:ℝ)<2)]
    refine (sum_le_sum fun y _ => est y).trans ?_
    unfold mass at um
    rw [sum_add_distrib,sum_sub_distrib,ha,hb,← mul_sum,sum_add_distrib,← sum_mul,
      ← sum_mul,hb,um]
    dsimp [d,e]
    field_simp
    exact le_of_eq (by ring)
  · have eqa (y : Y) : (if G y then a y else 0) =
        (if G y then b y else 0)*e + (if U y then b y else 0)*(d-e) := by
      by_cases h : U y
      · rw [ite_eq_left (sub y h),ite_eq_left (sub y h),ite_eq_left h,un y h]
        dsimp [d]
        ring
      by_cases g : G y
      · rw [ite_eq_left g,ite_eq_left g,ite_eq_right h,eq y h g]
        dsimp [e]
        ring
      simp [h,g]
    unfold mass at *
    simp_rw [eqa]
    rw [sum_add_distrib,← sum_mul,← sum_mul,gm,um]
    dsimp [d,e,loss]
    field_simp
    ring

theorem event_bound (a b : Y → ℝ) (ha : ∑ y, a y = 1) (hb : ∑ y, b y = 1)
    (G : Y → Prop) [DecidablePred G] :
    mass b G - mass a G ≤ tv a b := by
  have e (y : Y) : 2*((if G y then b y else 0)-(if G y then a y else 0)) ≤
      |a y - b y| + (b y - a y) := by
    by_cases h : G y
    · simp only [ite_eq_left h]
      linarith [neg_le_abs (a y-b y)]
    simp only [ite_eq_right h]
    linarith [le_abs_self (a y-b y)]
  have hh := sum_le_sum (s := univ) fun y _ => e y
  rw [← mul_sum,sum_sub_distrib,sum_add_distrib,sum_sub_distrib,hb,ha] at hh
  unfold mass tv
  linarith

variable {I : Type*}
theorem product_bounds (s : Finset I) (f : I → ℝ)
    (h : ∀ i ∈ s, 0 ≤ f i ∧ f i ≤ 1) :
    1 - ∑ i ∈ s, f i ≤ ∏ i ∈ s, (1-f i) ∧
    ∏ i ∈ s, (1-f i) ≤ 1 - ∑ i ∈ s, f i + (∑ i ∈ s, f i)^2/2 := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    obtain ⟨z,u⟩ := h i (mem_insert_self _ _)
    obtain ⟨l,r⟩ := ih (fun j hj => h j (mem_insert_of_mem hj))
    have m : 0 ≤ ∑ j ∈ s, f j := sum_nonneg fun j hj => (h j (mem_insert_of_mem hj)).1
    rw [prod_insert hi,sum_insert hi]
    constructor
    · nlinarith [mul_le_mul_of_nonneg_left l (sub_nonneg.mpr u),mul_nonneg z m]
    · nlinarith [mul_le_mul_of_nonneg_left l z]

private theorem local_loss {x : ℝ} (hx : 0 ≤ x) (hu : x ≤ 1/3) :
    (0 ≤ loss x ∧ loss x ≤ 1) ∧ loss x ≤ 2*x^2+x^3 := by
  have hd : 0 < 1-x^2 := by nlinarith
  unfold loss
  refine ⟨⟨by positivity, (div_le_iff₀ hd).mpr (by nlinarith)⟩, (div_le_iff₀ hd).mpr ?_⟩
  nlinarith only [mul_nonneg (pow_nonneg hx 3) (show 0 ≤ 1-2*x-x^2 by nlinarith)]

theorem product_error (s : Finset I) (x : I → ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i ∧ x i ≤ 1/3)
    (d : ℝ) (lo : (∏ i ∈ s, (1-loss (x i))) - (∏ i ∈ s, (1-3*x i^2+2*x i^3)) ≤ d)
    (hi : d ≤ ∑ i ∈ s, x i^2) :
    |d - ∑ i ∈ s, x i^2| ≤ (9/2)*(∑ i ∈ s, x i^2)^2 + 3*∑ i ∈ s, x i^3 := by
  let g := fun i => 3*x i^2-2*x i^3
  have gh (i) (h : i ∈ s) : 0 ≤ g i ∧ g i ≤ 1 := by
    obtain ⟨a,b⟩ := hx i h
    dsimp [g]
    constructor
    · nlinarith [mul_nonneg (sq_nonneg (x i)) (show 0 ≤ 3-2*x i by linarith)]
    · nlinarith [pow_nonneg a 3]
  have l := (product_bounds s (fun i => loss (x i)) (fun i h =>
    (local_loss (hx i h).1 (hx i h).2).1)).1
  have r := (product_bounds s g gh).2
  have hL : ∑ i ∈ s, loss (x i) ≤ ∑ i ∈ s, (2*x i^2+x i^3) :=
    sum_le_sum fun i h => (local_loss (hx i h).1 (hx i h).2).2
  rw [sum_add_distrib,← mul_sum] at hL
  have pos : 0 ≤ ∑ i ∈ s, x i^3 := sum_nonneg fun i h => pow_nonneg (hx i h).1 _
  have z : 0 ≤ ∑ i ∈ s, g i := sum_nonneg fun i h => (gh i h).1
  have gs : ∑ i ∈ s, g i = 3*∑ i ∈ s, x i^2 - 2*∑ i ∈ s, x i^3 := by
    simp only [g,sum_sub_distrib,mul_sum]
  have sq := pow_le_pow_left₀ z (show ∑ i ∈ s, g i ≤ 3*∑ i ∈ s, x i^2 by linarith) 2
  have gp (i) : 1-g i = 1-3*x i^2+2*x i^3 := by dsimp [g]; ring
  simp_rw [gp] at r
  rw [abs_of_nonpos (sub_nonpos.mpr hi)]
  linarith only [sq,gs,l,r,hL,lo]

theorem overlap (a b : Y → ℝ) (ha : ∑ y, a y = 1) (hb : ∑ y, b y = 1) :
    ∑ y, min (a y) (b y) = 1 - tv a b := by
  have e (y) : min (a y) (b y) = (a y+b y-|a y-b y|)/2 := by
    rcases le_total (a y) (b y) with h|h
    · rw [min_eq_left h,abs_of_nonpos (sub_nonpos.mpr h)]
      ring
    rw [min_eq_right h,abs_of_nonneg (sub_nonneg.mpr h)]
    ring
  simp_rw [e]
  rw [← sum_div,sum_sub_distrib,sum_add_distrib,ha,hb,tv]
  ring

variable [Fintype I] [DecidableEq I] {Z : I → Type*} [∀ i, Fintype (Z i)]

def law (a : ∀ i, Z i → ℝ) (z : ∀ i, Z i) := ∏ i, a i (z i)

theorem law_sum (a : ∀ i, Z i → ℝ) (ha : ∀ i, ∑ y, a i y = 1) :
    ∑ z, law a z = 1 := by
  unfold law
  rw [← Fintype.prod_sum]
  simp [ha]

theorem law_tv (a b : ∀ i, Z i → ℝ) (ha : ∀ i, ∑ y, a i y = 1)
    (hb : ∀ i, ∑ y, b i y = 1)
    (an : ∀ i y, 0 ≤ a i y) (bn : ∀ i y, 0 ≤ b i y) :
    tv (law a) (law b) ≤ ∑ i, tv (a i) (b i) := by
  have m (i) (y : Z i) : 0 ≤ min (a i y) (b i y) := le_min (an i y) (bn i y)
  have u (i) : tv (a i) (b i) ≤ 1 := by
    have hh := sum_nonneg (s:=univ) fun y _ => m i y
    rw [overlap _ _ (ha i) (hb i)] at hh
    linarith
  have h := (product_bounds univ (fun i => tv (a i) (b i))
    (fun i _ => ⟨tv_nonneg _ _,u i⟩)).1
  simp_rw [← overlap _ _ (ha _) (hb _)] at h -- restrict rewrite to each factor
  rw [Fintype.prod_sum] at h
  have e (z : ∀ i, Z i) : (∏ i, min (a i (z i)) (b i (z i))) ≤
      min (law a z) (law b z) :=
    le_min (prod_le_prod₀ (fun i _ => m i _) (fun _ _ => min_le_left _ _))
      (prod_le_prod₀ (fun i _ => m i _) (fun _ _ => min_le_right _ _))
  have d := h.trans (sum_le_sum fun z _ => e z)
  rw [overlap _ _ (law_sum a ha) (law_sum b hb)] at d
  linarith

variable [DecidableEq Y]
theorem projected_mass (a : ∀ i, Z i → ℝ) (π : (∀ i, Z i) → Y)
    (G : ∀ i, Z i → Prop) [∀ i, DecidablePred (G i)]
    (H : Y → Prop) [DecidablePred H] (desc : ∀ z, H (π z) ↔ ∀ i, G i (z i)) :
    mass (push π (law a)) H = ∏ i, mass (a i) (G i) := by
  unfold mass push
  simp_rw [ite_sum_zero]
  rw [sum_comm,Fintype.prod_sum]
  apply sum_congr rfl
  intro z _
  rw [sum_eq_single (π z)]
  rotate_left
  · intro y _ hy
    simp [Ne.symm hy]
  · simp
  by_cases h : H (π z)
  · simp [h,law,(desc z).mp h]
  have q := mt (desc z).mpr h
  obtain ⟨i,hi⟩ := not_forall.mp q
  rw [prod_eq_zero (mem_univ i) (by simp [hi])]
  simp [h]

theorem squeeze (a b : ∀ i, Z i → ℝ) (π : (∀ i, Z i) → Y)
    (G : ∀ i, Z i → Prop) [∀ i, DecidablePred (G i)]
    (H : Y → Prop) [DecidablePred H] (desc : ∀ z, H (π z) ↔ ∀ i, G i (z i))
    (ha : ∀ i, ∑ y, a i y = 1) (hb : ∀ i, ∑ y, b i y = 1)
    (an : ∀ i y, 0 ≤ a i y) (bn : ∀ i y, 0 ≤ b i y)
    (x : I → ℝ) (hx : ∀ i, 0 ≤ x i ∧ x i ≤ 1/3)
    (gs : ∀ i, mass (b i) (G i) = 1-loss (x i))
    (gl : ∀ i, tv (a i) (b i) ≤ x i^2 ∧ mass (a i) (G i) = 1-3*x i^2+2*x i^3) :
    let d := tv (push π (law a)) (push π (law b))
    ((∏ i, (1-loss (x i))) - (∏ i, (1-3*x i^2+2*x i^3)) ≤ d ∧ d ≤ ∑ i, x i^2) ∧
    |d - ∑ i, x i^2| ≤ (9/2)*(∑ i, x i^2)^2 + 3*∑ i, x i^3 := by
  have unit (c : ∀ i, Z i → ℝ) (hc : ∀ i, ∑ y, c i y = 1) :
      ∑ y, push π (law c) y = 1 := by
    unfold push
    rw [sum_comm]
    simpa using law_sum c hc
  have lo := event_bound _ _ (unit a ha) (unit b hb) H
  rw [projected_mass b π G H desc,projected_mass a π G H desc] at lo
  simp_rw [gs,fun i => (gl i).2] at lo
  have hi := (tv_push π (law a) (law b)).trans ((law_tv a b ha hb an bn).trans
    (sum_le_sum fun i _ => (gl i).1))
  exact ⟨⟨lo,hi⟩,product_error univ x (fun i _ => hx i) _ lo hi⟩

end FareyMoment.Walk.Fourth
#print axioms FareyMoment.Walk.Fourth.local_bounds
#print axioms FareyMoment.Walk.Fourth.squeeze
