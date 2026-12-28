import PairBox
import PairLow
import PairDivisors

/-! Eight closed intervals and exact rational point tests. -/
namespace FareyProfile.Vary

def posBox (l : List ℕ) (n x y : ℕ) : Bool :=
  let v := box l n x y
  decide (v.2 < v.1)

def negBox (l : List ℕ) (n x : ℕ) : Bool :=
  let v := box l n x x
  decide (v.1 < v.2)

def cover (l : List ℕ) (x : ℕ) : List ℕ → Bool
  | [] => decide (768 ≤ x) && posBox l 64 x x
  | y::ys => posBox l 64 x y && cover l y ys

def grid (l : List ℕ) := cover l 640 [704,736,752,760,764,766,767,768]

def target (l : List ℕ) : ℕ :=
  if 19 ∈ l then 1199 else if 23 ∈ l then 1183 else if 29 ∈ l then 1170 else 1149

def pre (l : List ℕ) (t : ℕ) : Bool :=
  decide (t < 1200) && decide (950 * denF l < numF l * t) &&
  posBox [] (denF l * 100) (numF l * t) (numF l * t)

def subtests (l : List ℕ) : Bool :=
  l.sublists.all fun s => decide (s.prod = 1) || decide (s.prod = l.prod) ||
    (pre s (target s) && negBox s 100 (target s))

noncomputable section
theorem posBox_sound {l : List ℕ} (h : Seed.Valid l) {n x y : ℕ} (hn : 0 < n)
    {z : ℝ} (hz : z ≤ 12) (hx : (x:ℝ) ≤ n*z) (hy : (n:ℝ)*z ≤ y)
    (ht : posBox l n x y = true) : 0 < profile l z := by
  have hnr : (0:ℝ) < n := by exact_mod_cast hn
  apply pos_of_mul_pos_right _ (mul_pos (weight_pos h) hnr).le
  rw [← rect_eq h hnr hz]
  refine lt_of_lt_of_le ?_ (rect_mono l n hx hy)
  rw [← box_eq,sub_pos]
  simp only [posBox,decide_eq_true_eq] at ht
  exact_mod_cast ht

theorem negBox_sound {l : List ℕ} (h : Seed.Valid l) {x : ℕ} (hx : x < 1200)
    (ht : negBox l 100 x = true) : profile l (x/100) < 0 := by
  have hz : (x:ℝ)/100 ≤ 12 := by
    have : (x:ℝ) < 1200 := by exact_mod_cast hx
    linarith
  have he := rect_eq h (by norm_num : (0:ℝ) < (100:ℕ)) hz
  rw [show ((100:ℕ):ℝ)*((x:ℝ)/100) = x by push_cast; ring, ← box_eq] at he
  have hn : ((box l 100 x x).1:ℝ) - (box l 100 x x).2 < 0 := by
    rw [sub_neg]
    simp only [negBox,decide_eq_true_eq] at ht
    exact_mod_cast ht
  rw [he] at hn
  exact neg_of_mul_neg_right hn (mul_pos (weight_pos h) (by norm_num)).le

theorem cover_sound {l : List ℕ} (h : Seed.Valid l) {x : ℕ} {ys : List ℕ} {z : ℝ}
    (hx : (x:ℝ) ≤ 64*z) (hu : z ≤ 12) (ht : cover l x ys = true) : 0 < profile l z := by
  induction ys generalizing x with
  | nil =>
    simp only [cover,Bool.and_eq_true,decide_eq_true_eq] at ht
    have hr : (768:ℝ) ≤ x := by exact_mod_cast ht.1
    exact posBox_sound h (by decide) hu (by simpa using hx) (by push_cast; linarith) ht.2
  | cons y ys ih =>
    simp only [cover,Bool.and_eq_true] at ht
    rcases le_or_gt (64*z) (y:ℝ) with hy|hy
    · exact posBox_sound h (by decide) hu (by simpa using hx) (by simpa using hy) ht.1
    exact ih hy.le ht.2

theorem low_list {l : List ℕ} (h : Seed.Valid l) {z : ℝ} (hz : z ≤ 10) :
    0 ≤ profile l z ∧ (19/2 < z → 0 < profile l z) := by
  induction l generalizing z with
  | nil =>
    simpa [profile,H_one,examplePair] using low hz
  | cons p l ih =>
    have hp := (h.pr p List.mem_cons_self).2
    obtain ⟨hu,hv,hw⟩ := sparse_weights (show 5 ≤ p by omega)
    have hw' := zero_lt_one.trans_le hw
    have hs := (ih h.tail ((div_le_iff₀ hw').mpr (by linarith) : z/flatRatio p ≤ 10)).1
    have h₂ := mul_nonneg (mul_pos hv hw').le hs
    rw [profile_cons h (by linarith)]
    exact ⟨add_nonneg (mul_nonneg hu.le (ih h.tail hz).1) h₂,
      fun hl => add_pos_of_pos_of_nonneg (mul_pos hu ((ih h.tail hz).2 hl)) h₂⟩

theorem grid_sound {l : List ℕ} (h : Seed.Valid l) (ht : grid l = true)
    {z : ℝ} (hz : z ≤ 12) : 0 ≤ profile l z ∧ (19/2 < z → 0 < profile l z) := by
  rcases le_or_gt z 10 with hz'|hz'
  · exact low_list h hz'
  have hh := cover_sound h (ys:=[704,736,752,760,764,766,767,768]) (x:=640) (by norm_num; linarith) hz ht
  exact ⟨hh.le,fun _ => hh⟩

theorem pre_sound {l : List ℕ} (h : Seed.Valid l) {t : ℕ} (ht : pre l t = true) :
    t < 1200 ∧ (t:ℝ)/100 < 12 ∧ 19/2 < floorDensity l.prod * (t/100) ∧
      0 < H examplePair 1 (floorDensity l.prod * (t/100)) := by
  simp only [pre,Bool.and_eq_true,decide_eq_true_eq] at ht
  have htr : (t:ℝ) < 1200 := by exact_mod_cast ht.1.1
  have hf : (950:ℝ) * denF l < (numF l:ℝ)*t := by exact_mod_cast ht.1.2
  have hd : (0:ℝ) < denF l := by exact_mod_cast den_pos h
  have hu : (t:ℝ)/100 < 12 := by linarith
  have hl : 19/2 < floorDensity l.prod * (t/100) := by
    rw [floor_eq h,div_mul_div_comm,lt_div_iff₀ (by positivity)]
    linarith only [hf]
  have ha : 0 ≤ alpha l.prod := Finset.sum_nonneg (fun _ _ => by positivity)
  have hle := (floor_bounds l.prod).2.trans (Real.exp_le_one_iff.mpr (neg_nonpos.mpr ha))
  have hw := (mul_le_of_le_one_left (by positivity : (0:ℝ) ≤ t/100) hle).trans hu.le
  have he : (((denF l * 100 : ℕ):ℝ))*(floorDensity l.prod*(t/100)) = ((numF l*t:ℕ):ℝ) := by
    rw [floor_eq h]
    push_cast
    field_simp
  have hpos := posBox_sound (l:=[]) ⟨by simp,by simp⟩ (Nat.mul_pos (den_pos h) (by decide))
    hw he.ge he.le ht.2
  exact ⟨ht.1.1,hu,hl,by simpa [profile] using hpos⟩

end
end FareyProfile.Vary
#print axioms FareyProfile.Vary.grid_sound
#print axioms FareyProfile.Vary.pre_sound
#print axioms FareyProfile.Vary.negBox_sound
