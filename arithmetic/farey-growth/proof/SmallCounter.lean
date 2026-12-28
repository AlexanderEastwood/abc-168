import PairFamily
noncomputable section
namespace FareyProfile.Growth
open Vary

private def k (x : ℝ) := (10:ℝ)^9 * H pair1113 1 x
private def l (x : ℝ) := 26889/1000 - 236001/100000*x
private def b (x : ℝ) := 1336/1000*x-15554/1000

private theorem formula (x : ℝ) :
    k x = 10^9 * (
    1/(11^6-11^4) * (130/168 * max 0 (min (10/11*(x-19/2)) ((53/5-x)/11)) +
    1/14 * max 0 (min (10/11*(x-247/24)) ((689/60-x)/11))) -
    1/(13^6-13^4) * (88/120 * max 0 (min (12/13*(x-19/2)) ((127/12-x)/13)) +
    1/12 * max 0 (min (12/13*(x-209/20)) ((1397/120-x)/13)))) := by
  norm_num [k,H_one,pair1113,swapArm,swapTent]

private def Goals (x : ℝ) : Prop :=
  (x ≤ 113/10 → 0 ≤ k x) ∧ (10 ≤ x → l x ≤ k x) ∧
  (10 ≤ x → x ≤ 52/5 → 885/100 ≤ k x) ∧
  (689/60 ≤ x → x ≤ 1397/120 → b x ≤ k x) ∧ (1397/120 ≤ x → 0 ≤ k x)

private theorem p0 {x : ℝ} (_hx : 0 ≤ x) (hy : x ≤ 19/2) : Goals x := by
  have eq := formula x
  have t0 : max 0 (min (10/11*(x-19/2)) ((53/5-x)/11)) = 0 := max_eq_left (min_le_of_left_le (by linarith))
  have t1 : max 0 (min (10/11*(x-247/24)) ((689/60-x)/11)) = 0 := max_eq_left (min_le_of_left_le (by linarith))
  have t2 : max 0 (min (12/13*(x-19/2)) ((127/12-x)/13)) = 0 := max_eq_left (min_le_of_left_le (by linarith))
  have t3 : max 0 (min (12/13*(x-209/20)) ((1397/120-x)/13)) = 0 := max_eq_left (min_le_of_left_le (by linarith))
  rw [t0,t1,t2,t3] at eq
  unfold Goals l b
  refine ⟨?_,?_,?_,?_,?_⟩ <;> intros <;> linarith

private theorem p1 {x : ℝ} (hx : 19/2 ≤ x) (hy : x ≤ 115/12) : Goals x := by
  have eq := formula x
  have t0 : max 0 (min (10/11*(x-19/2)) ((53/5-x)/11)) = (10/11*(x-19/2)) := by
    rw [min_eq_left (by linarith),max_eq_right (by linarith)]
  have t1 : max 0 (min (10/11*(x-247/24)) ((689/60-x)/11)) = 0 := max_eq_left (min_le_of_left_le (by linarith))
  have t2 : max 0 (min (12/13*(x-19/2)) ((127/12-x)/13)) = (12/13*(x-19/2)) := by
    rw [min_eq_left (by linarith),max_eq_right (by linarith)]
  have t3 : max 0 (min (12/13*(x-209/20)) ((1397/120-x)/13)) = 0 := max_eq_left (min_le_of_left_le (by linarith))
  rw [t0,t1,t2,t3] at eq
  unfold Goals l b
  refine ⟨?_,?_,?_,?_,?_⟩ <;> intros <;> linarith

private theorem p2 {x : ℝ} (hx : 115/12 ≤ x) (hy : x ≤ 48/5) : Goals x := by
  have eq := formula x
  have t0 : max 0 (min (10/11*(x-19/2)) ((53/5-x)/11)) = (10/11*(x-19/2)) := by
    rw [min_eq_left (by linarith),max_eq_right (by linarith)]
  have t1 : max 0 (min (10/11*(x-247/24)) ((689/60-x)/11)) = 0 := max_eq_left (min_le_of_left_le (by linarith))
  have t2 : max 0 (min (12/13*(x-19/2)) ((127/12-x)/13)) = ((127/12-x)/13) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t3 : max 0 (min (12/13*(x-209/20)) ((1397/120-x)/13)) = 0 := max_eq_left (min_le_of_left_le (by linarith))
  rw [t0,t1,t2,t3] at eq
  unfold Goals l b
  refine ⟨?_,?_,?_,?_,?_⟩ <;> intros <;> linarith

private theorem p3 {x : ℝ} (hx : 48/5 ≤ x) (hy : x ≤ 247/24) : Goals x := by
  have eq := formula x
  have t0 : max 0 (min (10/11*(x-19/2)) ((53/5-x)/11)) = ((53/5-x)/11) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t1 : max 0 (min (10/11*(x-247/24)) ((689/60-x)/11)) = 0 := max_eq_left (min_le_of_left_le (by linarith))
  have t2 : max 0 (min (12/13*(x-19/2)) ((127/12-x)/13)) = ((127/12-x)/13) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t3 : max 0 (min (12/13*(x-209/20)) ((1397/120-x)/13)) = 0 := max_eq_left (min_le_of_left_le (by linarith))
  rw [t0,t1,t2,t3] at eq
  unfold Goals l b
  refine ⟨?_,?_,?_,?_,?_⟩ <;> intros <;> linarith

private theorem p4 {x : ℝ} (hx : 247/24 ≤ x) (hy : x ≤ 52/5) : Goals x := by
  have eq := formula x
  have t0 : max 0 (min (10/11*(x-19/2)) ((53/5-x)/11)) = ((53/5-x)/11) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t1 : max 0 (min (10/11*(x-247/24)) ((689/60-x)/11)) = (10/11*(x-247/24)) := by
    rw [min_eq_left (by linarith),max_eq_right (by linarith)]
  have t2 : max 0 (min (12/13*(x-19/2)) ((127/12-x)/13)) = ((127/12-x)/13) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t3 : max 0 (min (12/13*(x-209/20)) ((1397/120-x)/13)) = 0 := max_eq_left (min_le_of_left_le (by linarith))
  rw [t0,t1,t2,t3] at eq
  unfold Goals l b
  refine ⟨?_,?_,?_,?_,?_⟩ <;> intros <;> linarith

private theorem p5 {x : ℝ} (hx : 52/5 ≤ x) (hy : x ≤ 209/20) : Goals x := by
  have eq := formula x
  have t0 : max 0 (min (10/11*(x-19/2)) ((53/5-x)/11)) = ((53/5-x)/11) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t1 : max 0 (min (10/11*(x-247/24)) ((689/60-x)/11)) = ((689/60-x)/11) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t2 : max 0 (min (12/13*(x-19/2)) ((127/12-x)/13)) = ((127/12-x)/13) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t3 : max 0 (min (12/13*(x-209/20)) ((1397/120-x)/13)) = 0 := max_eq_left (min_le_of_left_le (by linarith))
  rw [t0,t1,t2,t3] at eq
  unfold Goals l b
  refine ⟨?_,?_,?_,?_,?_⟩ <;> intros <;> linarith

private theorem p6 {x : ℝ} (hx : 209/20 ≤ x) (hy : x ≤ 253/24) : Goals x := by
  have eq := formula x
  have t0 : max 0 (min (10/11*(x-19/2)) ((53/5-x)/11)) = ((53/5-x)/11) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t1 : max 0 (min (10/11*(x-247/24)) ((689/60-x)/11)) = ((689/60-x)/11) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t2 : max 0 (min (12/13*(x-19/2)) ((127/12-x)/13)) = ((127/12-x)/13) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t3 : max 0 (min (12/13*(x-209/20)) ((1397/120-x)/13)) = (12/13*(x-209/20)) := by
    rw [min_eq_left (by linarith),max_eq_right (by linarith)]
  rw [t0,t1,t2,t3] at eq
  unfold Goals l b
  refine ⟨?_,?_,?_,?_,?_⟩ <;> intros <;> linarith

private theorem p7 {x : ℝ} (hx : 253/24 ≤ x) (hy : x ≤ 127/12) : Goals x := by
  have eq := formula x
  have t0 : max 0 (min (10/11*(x-19/2)) ((53/5-x)/11)) = ((53/5-x)/11) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t1 : max 0 (min (10/11*(x-247/24)) ((689/60-x)/11)) = ((689/60-x)/11) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t2 : max 0 (min (12/13*(x-19/2)) ((127/12-x)/13)) = ((127/12-x)/13) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t3 : max 0 (min (12/13*(x-209/20)) ((1397/120-x)/13)) = ((1397/120-x)/13) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  rw [t0,t1,t2,t3] at eq
  unfold Goals l b
  refine ⟨?_,?_,?_,?_,?_⟩ <;> intros <;> linarith

private theorem p8 {x : ℝ} (hx : 127/12 ≤ x) (hy : x ≤ 53/5) : Goals x := by
  have eq := formula x
  have t0 : max 0 (min (10/11*(x-19/2)) ((53/5-x)/11)) = ((53/5-x)/11) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t1 : max 0 (min (10/11*(x-247/24)) ((689/60-x)/11)) = ((689/60-x)/11) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t2 : max 0 (min (12/13*(x-19/2)) ((127/12-x)/13)) = 0 := max_eq_left (min_le_of_right_le (by linarith))
  have t3 : max 0 (min (12/13*(x-209/20)) ((1397/120-x)/13)) = ((1397/120-x)/13) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  rw [t0,t1,t2,t3] at eq
  unfold Goals l b
  refine ⟨?_,?_,?_,?_,?_⟩ <;> intros <;> linarith

private theorem p9 {x : ℝ} (hx : 53/5 ≤ x) (hy : x ≤ 689/60) : Goals x := by
  have eq := formula x
  have t0 : max 0 (min (10/11*(x-19/2)) ((53/5-x)/11)) = 0 := max_eq_left (min_le_of_right_le (by linarith))
  have t1 : max 0 (min (10/11*(x-247/24)) ((689/60-x)/11)) = ((689/60-x)/11) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  have t2 : max 0 (min (12/13*(x-19/2)) ((127/12-x)/13)) = 0 := max_eq_left (min_le_of_right_le (by linarith))
  have t3 : max 0 (min (12/13*(x-209/20)) ((1397/120-x)/13)) = ((1397/120-x)/13) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  rw [t0,t1,t2,t3] at eq
  unfold Goals l b
  refine ⟨?_,?_,?_,?_,?_⟩ <;> intros <;> linarith

private theorem p10 {x : ℝ} (hx : 689/60 ≤ x) (hy : x ≤ 1397/120) : Goals x := by
  have eq := formula x
  have t0 : max 0 (min (10/11*(x-19/2)) ((53/5-x)/11)) = 0 := max_eq_left (min_le_of_right_le (by linarith))
  have t1 : max 0 (min (10/11*(x-247/24)) ((689/60-x)/11)) = 0 := max_eq_left (min_le_of_right_le (by linarith))
  have t2 : max 0 (min (12/13*(x-19/2)) ((127/12-x)/13)) = 0 := max_eq_left (min_le_of_right_le (by linarith))
  have t3 : max 0 (min (12/13*(x-209/20)) ((1397/120-x)/13)) = ((1397/120-x)/13) := by
    rw [min_eq_right (by linarith),max_eq_right (by linarith)]
  rw [t0,t1,t2,t3] at eq
  unfold Goals l b
  refine ⟨?_,?_,?_,?_,?_⟩ <;> intros <;> linarith

private theorem p11 {x : ℝ} (hx : 1397/120 ≤ x) (_hy : x ≤ 12) : Goals x := by
  have eq := formula x
  have t0 : max 0 (min (10/11*(x-19/2)) ((53/5-x)/11)) = 0 := max_eq_left (min_le_of_right_le (by linarith))
  have t1 : max 0 (min (10/11*(x-247/24)) ((689/60-x)/11)) = 0 := max_eq_left (min_le_of_right_le (by linarith))
  have t2 : max 0 (min (12/13*(x-19/2)) ((127/12-x)/13)) = 0 := max_eq_left (min_le_of_right_le (by linarith))
  have t3 : max 0 (min (12/13*(x-209/20)) ((1397/120-x)/13)) = 0 := max_eq_left (min_le_of_right_le (by linarith))
  rw [t0,t1,t2,t3] at eq
  unfold Goals l b
  refine ⟨?_,?_,?_,?_,?_⟩ <;> intros <;> linarith

private theorem goals {x : ℝ} (hx : 0 ≤ x) (hy : x ≤ 12) : Goals x := by
  rcases le_total x (19/2) with h|h
  · exact p0 (by linarith) h
  rcases le_total x (115/12) with h|h
  · exact p1 (by linarith) h
  rcases le_total x (48/5) with h|h
  · exact p2 (by linarith) h
  rcases le_total x (247/24) with h|h
  · exact p3 (by linarith) h
  rcases le_total x (52/5) with h|h
  · exact p4 (by linarith) h
  rcases le_total x (209/20) with h|h
  · exact p5 (by linarith) h
  rcases le_total x (253/24) with h|h
  · exact p6 (by linarith) h
  rcases le_total x (127/12) with h|h
  · exact p7 (by linarith) h
  rcases le_total x (53/5) with h|h
  · exact p8 (by linarith) h
  rcases le_total x (689/60) with h|h
  · exact p9 (by linarith) h
  rcases le_total x (1397/120) with h|h
  · exact p10 (by linarith) h
  exact p11 (by linarith) hy

private theorem combo {x : ℝ} (hx : 0 ≤ x) (hy : x ≤ 12) :
    0 ≤ 224 * k x + 16 * k (x/(17/16)) + 14 * k (x/(19/18)) + k (x/(17/16)/(19/18)) := by
  have a := goals hx hy
  have c := goals (x:=x/(17/16)) (by linarith) (by linarith)
  have d := goals (x:=x/(19/18)) (by linarith) (by linarith)
  have e := goals (x:=x/(17/16)/(19/18)) (by linarith) (by linarith)
  rcases le_total x (113/10) with h|h
  · linarith only [a.1 h,c.1 (by linarith),d.1 (by linarith),e.1 (by linarith)]
  have hc := c.2.1 (by linarith)
  have hd := d.2.1 (by linarith)
  unfold l at hc hd
  rcases le_total x (1397/120) with j|j
  · have he := e.2.2.1 (by linarith) (by linarith)
    rcases le_total x (689/60) with i|i
    · have ha := a.2.1 (by linarith)
      unfold l at ha
      linarith only [i,ha,hc,hd,he]
    have ha := a.2.2.2.1 i j
    unfold b at ha
    linarith only [i,ha,hc,hd,he]
  linarith only [hy,hc,hd,a.2.2.2.2 j,e.1 (by linarith)]

private theorem nonneg (x : ℝ) (hx : 0 ≤ x) (hy : x ≤ 12) :
    0 ≤ H pair1113 (17*19) x := by
  have hs (z : ℝ) (hz : z ≤ 12) :
      H pair1113 19 z = unitMass 19 * H pair1113 1 z +
        flatMass 19 * flatRatio 19 * H pair1113 1 (z / flatRatio 19) := by
    simpa only [Nat.mul_one] using H_cons pair1113 (r:=19) (R:=1)
      odd_one (by decide) (by decide) (by decide) hz
  rw [H_cons pair1113 (r:=17) (R:=19) (by decide) (by decide) (by decide) (by decide) hy,
    hs x hy,hs _ (by norm_num [flatRatio]; linarith)]
  have hh := combo hx hy
  norm_num [k,unitMass,flatMass,flatRatio] at hh ⊢
  linarith only [hh]

theorem feasible_blocked (B : ℕ) :
    (∃ S, Allowed pair1113 (17*19) S B) ∧ ¬Reverses pair1113 (17*19) B := by
  have hp : Nat.Prime 17 := by decide
  have hq : Nat.Prime 19 := by decide
  have hc : Nat.Coprime 17 19 := by decide
  apply blocked pair1113 (by decide) ((Nat.squarefree_mul hc).mpr ⟨hp.squarefree,hq.squarefree⟩)
    _ _ nonneg B
  · rw [Nat.primeFactors_mul hp.ne_zero hq.ne_zero,hp.primeFactors,hq.primeFactors]
    simp [pair1113]
  rw [block_floor hc,floorDensity,floorDensity,hp.primeFactors,hq.primeFactors,
    Finset.prod_singleton,Finset.prod_singleton]
  norm_num [baseWeight]

end FareyProfile.Growth
#print axioms FareyProfile.Growth.feasible_blocked
