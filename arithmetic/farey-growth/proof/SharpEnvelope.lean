import PairFamily

/-! Uniform control of all shifts under arbitrarily many prime folds.
A power weight bounds the positive contribution below the crossing.
The first shift down from above 11.5 stays above 11.4. -/
noncomputable section
namespace FareyProfile.Growth
open Vary

private theorem envelope_step {m F G u v w x y z : ℝ} {n : ℕ}
    (hm : 0 ≤ m) (hg : 0 ≤ G) (hu : 0 ≤ u) (hv : 0 ≤ v) (hx : 0 < x)
    (h1 : G^3 ≤ u + v) (h2 : G^19 * (u + v * w^n) ≤ 1)
    (hy : F^19 * y ≤ -m * F^22 + (4/10^10)*(107/10/x)^n)
    (hz : F^19 * z ≤ -m * F^22 + (4/10^10)*(107/10/(x/w))^n) :
    (G*F)^19 * (u * y + v * z) ≤ -m * (G * F)^22 + (4/10^10)*(107/10/x)^n := by
  have hw : (107/10/(x/w))^n = (107/10/x)^n * w^n := by
    rw [div_div_eq_mul_div,mul_div_right_comm,mul_pow]
  rw [hw] at hz
  have hleft := mul_le_mul_of_nonneg_right h1 (by positivity : 0 ≤ m * F^22 * G^19)
  have hright := mul_le_of_le_one_left (by positivity : 0 ≤ (4/10^10)*(107/10/x)^n) h2
  rw [mul_pow,mul_pow]
  linarith only [hleft,hright,
    mul_le_mul_of_nonneg_left hy (by positivity : 0 ≤ G^19 * u),
    mul_le_mul_of_nonneg_left hz (by positivity : 0 ≤ G^19 * v)]

private theorem fold_eq {a : Pair} {p : ℕ} {l : List ℕ}
    (h : Seed.Valid (p::l)) {x : ℝ} (hu : x ≤ 12) :
    @H a (p::l).prod ⟨h.ne⟩ x =
      unitMass p * @H a l.prod ⟨h.tail.ne⟩ x +
        flatMass p * flatRatio p * @H a l.prod ⟨h.tail.ne⟩ (x / flatRatio p) := by
  obtain ⟨hp,hp'⟩ := h.pr p List.mem_cons_self
  let : NeZero p := ⟨hp.ne_zero⟩
  let : NeZero l.prod := ⟨h.tail.ne⟩
  exact H_cons a h.tail.odd hp (by omega) h.cop hu

/-- The main inequality holds for any number of factors. Multiplication
by the nineteenth power of the density absorbs growth of the power term. -/
theorem envelope {a : Pair} {q : ℕ}
    (hbase : ∀ x : ℝ, 0 < x → x ≤ 115/10 → H a 1 x ≤ -(1/(240*(q:ℝ)^7)) +
      (4/10^10)*(107/10/x)^(3*q))
    (hw : ∀ p : ℕ, q < p → (baseWeight (1/(p:ℝ)))^3 ≤ unitMass p + flatMass p * flatRatio p ∧
      (baseWeight (1/(p:ℝ)))^19 * (unitMass p + flatMass p * flatRatio p * (flatRatio p)^(3*q)) ≤ 1)
    {l : List ℕ} (h : Seed.Valid l) (pr : ∀ p ∈ l, q < p)
    {x : ℝ} (hx : 0 < x) (hu : x ≤ 115/10) :
    floorDensity l.prod ^ 19 * @H a l.prod ⟨h.ne⟩ x ≤
      -(1/(240*(q:ℝ)^7)) * floorDensity l.prod ^ 22 + (4/10^10)*(107/10/x)^(3*q) := by
  induction l generalizing x with
  | nil =>
    have hf : floorDensity 1 = 1 := by simp [floorDensity]
    simp only [List.prod_nil,hf,one_pow,mul_one,one_mul]
    exact hbase x hx hu
  | cons p l ih =>
    have hpq := pr p List.mem_cons_self
    have hs (r : ℕ) (hr : r ∈ l) := pr r (List.mem_cons_of_mem p hr)
    obtain ⟨hp,hp'⟩ := h.pr p List.mem_cons_self
    obtain ⟨hu',hv,hw'⟩ := sparse_weights (p:=p) (by omega)
    have hwp := zero_lt_one.trans_le hw'
    have hf := floorDensity_mul hp (by decide : 0 < 1) (Nat.pos_of_ne_zero h.tail.ne) h.cop
    rw [pow_one] at hf
    have he : floorDensity (p::l).prod = baseWeight (1/(p:ℝ)) * floorDensity l.prod := hf
    have hg : 0 < baseWeight (1/(p:ℝ)) := by
      have hg' := (floor_bounds (p::l).prod).1
      rw [he] at hg'
      exact pos_of_mul_pos_left hg' (floor_bounds _).1.le
    rw [fold_eq h (hu.trans (by norm_num)),he]
    exact envelope_step (by positivity) hg.le hu'.le (mul_pos hv hwp).le hx
      (hw p hpq).1 (hw p hpq).2 (ih h.tail hs hx hu)
      (ih h.tail hs (div_pos hx hwp) ((div_le_self hx.le hw').trans hu))

private theorem tail_floor {p : ℕ} {l : List ℕ} (h : Seed.Valid (p::l)) :
    floorDensity (p::l).prod ≤ floorDensity l.prod := by
  let : NeZero p := ⟨(h.pr p List.mem_cons_self).1.ne_zero⟩
  let : NeZero l.prod := ⟨h.tail.ne⟩
  have ha : 0 ≤ alpha p := Finset.sum_nonneg (fun _ _ => by positivity)
  have hp := (floor_bounds p).2.trans (Real.exp_le_one_iff.mpr (neg_nonpos.mpr ha))
  rw [List.prod_cons,block_floor h.cop]
  exact mul_le_of_le_one_left (floor_bounds _).1.le hp

private theorem first_landing {a : Pair} {q : ℕ}
    (hbase : ∀ x : ℝ, 0 < x → x ≤ 115/10 → H a 1 x ≤ -(1/(240*(q:ℝ)^7)) +
      (4/10^10)*(107/10/x)^(3*q))
    (hw : ∀ p : ℕ, q < p → (baseWeight (1/(p:ℝ)))^3 ≤ unitMass p + flatMass p * flatRatio p ∧
      (baseWeight (1/(p:ℝ)))^19 * (unitMass p + flatMass p * flatRatio p * (flatRatio p)^(3*q)) ≤ 1)
    (hexp : (4/10^10:ℝ)*(107/114)^(3*q) < 1/(240*(q:ℝ)^7) * (19/24)^22)
    {l : List ℕ} (h : Seed.Valid l) (pr : ∀ p ∈ l, q < p) (hf : 19/24 < floorDensity l.prod)
    {x : ℝ} (hx : 114/10 ≤ x) (hu : x ≤ 115/10) :
    @H a l.prod ⟨h.ne⟩ x < 0 := by
  have hx0 : 0 < x := by linarith
  have hxx : 107/10/x ≤ 107/114 := (div_le_iff₀ hx0).mpr (by linarith)
  have hp := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity) hxx (3*q))
    (by norm_num : (0:ℝ) ≤ 4/10^10)
  have hs := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by norm_num) hf.le 22)
    (by positivity : 0 ≤ 1/(240*(q:ℝ)^7))
  have hneg := (hp.trans_lt hexp).trans_le hs
  refine neg_of_mul_neg_right (lt_of_le_of_lt (envelope hbase hw h pr hx0 hu) ?_)
    (pow_nonneg (floor_bounds _).1.le 19)
  linarith only [hneg]

private theorem landing_bound {a : Pair} {q : ℕ} (hq : 127 ≤ q)
    (hbase : ∀ x : ℝ, 0 < x → x ≤ 115/10 → H a 1 x ≤ -(1/(240*(q:ℝ)^7)) +
      (4/10^10)*(107/10/x)^(3*q))
    (hhigh : ∀ x : ℝ, 115/10 ≤ x → x ≤ 12 → H a 1 x ≤ 0)
    (hw : ∀ p : ℕ, q < p → (baseWeight (1/(p:ℝ)))^3 ≤ unitMass p + flatMass p * flatRatio p ∧
      (baseWeight (1/(p:ℝ)))^19 * (unitMass p + flatMass p * flatRatio p * (flatRatio p)^(3*q)) ≤ 1)
    (hexp : (4/10^10:ℝ)*(107/114)^(3*q) < 1/(240*(q:ℝ)^7) * (19/24)^22)
    {l : List ℕ} (h : Seed.Valid l) (pr : ∀ p ∈ l, q < p) (hf : 19/24 < floorDensity l.prod)
    {x : ℝ} (hx : 114/10 ≤ x) (hu : x ≤ 12) :
    @H a l.prod ⟨h.ne⟩ x ≤ 0 ∧ (x ≤ 115/10 * spread l → @H a l.prod ⟨h.ne⟩ x < 0) := by
  induction l generalizing x with
  | nil =>
    rcases le_or_gt x (115/10) with hle|hgt
    · have hn := first_landing hbase hw hexp h pr hf hx hle
      exact ⟨hn.le,fun _ => hn⟩
    refine ⟨hhigh x hgt.le hu,fun hsp => ?_⟩
    simp only [spread,List.map_nil,List.prod_nil,mul_one] at hsp
    exact (hgt.not_ge hsp).elim
  | cons p l ih =>
    rcases le_or_gt x (115/10) with hle|hgt
    · have hn := first_landing hbase hw hexp h pr hf hx hle
      exact ⟨hn.le,fun _ => hn⟩
    have hpq := pr p List.mem_cons_self
    have hp : (127:ℝ) < p := by exact_mod_cast (hq.trans_lt hpq)
    obtain ⟨hU,hV,hW⟩ := sparse_weights (p:=p) (by omega)
    have hwp := zero_lt_one.trans_le hW
    have hw : flatRatio p ≤ 115/114 := by
      rw [flatRatio,div_le_iff₀ (by linarith : 0 < (p:ℝ) - 1)]
      linarith
    have hxl : 114/10 ≤ x / flatRatio p := by
      rw [le_div_iff₀ hwp]
      linarith
    have hxu := (div_le_self (by linarith : 0 ≤ x) hW).trans hu
    have ht (r : ℕ) (hr : r ∈ l) := pr r (List.mem_cons_of_mem _ hr)
    have hft := hf.trans_le (tail_floor h)
    have h1 := mul_nonpos_of_nonneg_of_nonpos hU.le (ih h.tail ht hft hx hu).1
    have h2 := ih h.tail ht hft hxl hxu
    have hV' := mul_pos hV hwp
    rw [fold_eq h hu]
    refine ⟨add_nonpos h1 (mul_nonpos_of_nonneg_of_nonpos hV'.le h2.1),fun hsp => ?_⟩
    apply add_neg_of_nonpos_of_neg h1
    apply mul_neg_of_pos_of_neg hV'
    apply h2.2
    rw [div_le_iff₀ hwp,mul_assoc,mul_comm (spread l)]
    exact hsp

/-- At scores at least 11.4, the folded profile is strictly negative
if choosing every shift can bring the score down to 11.5 or below. -/
theorem landing {a : Pair} {q : ℕ} (hq : 127 ≤ q)
    (hbase : ∀ x : ℝ, 0 < x → x ≤ 115/10 → H a 1 x ≤ -(1/(240*(q:ℝ)^7)) +
      (4/10^10)*(107/10/x)^(3*q))
    (hhigh : ∀ x : ℝ, 115/10 ≤ x → x ≤ 12 → H a 1 x ≤ 0)
    (hw : ∀ p : ℕ, q < p → (baseWeight (1/(p:ℝ)))^3 ≤ unitMass p + flatMass p * flatRatio p ∧
      (baseWeight (1/(p:ℝ)))^19 * (unitMass p + flatMass p * flatRatio p * (flatRatio p)^(3*q)) ≤ 1)
    (hexp : (4/10^10:ℝ)*(107/114)^(3*q) < 1/(240*(q:ℝ)^7) * (19/24)^22)
    {l : List ℕ} (h : Seed.Valid l) (pr : ∀ p ∈ l, q < p) (hf : 19/24 < floorDensity l.prod)
    {x : ℝ} (hx : 114/10 ≤ x) (hu : x ≤ 12) (hsp : x ≤ 115/10 * spread l) :
    @H a l.prod ⟨h.ne⟩ x < 0 :=
  (landing_bound hq hbase hhigh hw hexp h pr hf hx hu).2 hsp

end FareyProfile.Growth
#print axioms FareyProfile.Growth.envelope
#print axioms FareyProfile.Growth.landing
