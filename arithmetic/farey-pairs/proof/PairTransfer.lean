import PairBound
import PairGaps
import CrossFloor

/-! Pass from exact profile certificates for a variable pair to
statements about actual walks in the open score window. -/
noncomputable section
namespace FareyProfile.Vary
open Finset Filter Topology

variable (a : Pair)

theorem score_eq {T : ℕ} [NeZero T] (pt : ∀ r ∈ T.primeFactors, a.q < r) :
    score a T = (2 / floorDensity (3*a.p^6*a.q^6)) / floorDensity T := by
  rw [score,base_split a.hp a.hq a.hp5 a.hpq pt,div_div]

theorem score_mul {R S : ℕ} [NeZero R] [NeZero S]
    (pr : ∀ r ∈ R.primeFactors, a.q < r) (ps : ∀ r ∈ S.primeFactors, a.q < r)
    (hc : R.Coprime S) :
    (∀ r ∈ (R*S).primeFactors, a.q < r) ∧
      score a (R*S) = score a R / floorDensity S ∧
      score a S = floorDensity R * score a (R*S) := by
  have pt (r : ℕ) (hr : r ∈ (R*S).primeFactors) : a.q < r := by
    rw [Nat.primeFactors_mul (NeZero.ne R) (NeZero.ne S)] at hr
    exact (mem_union.mp hr).elim (pr r) (ps r)
  refine ⟨pt,?_,?_⟩
  · rw [score_eq a pt,score_eq a pr,block_floor hc,← div_div]
  rw [score_eq a ps,score_eq a pt,block_floor hc,mul_comm (floorDensity R) (floorDensity S),
    ← div_div,mul_div_cancel₀ _ (floor_bounds R).1.ne']

private theorem floor_max (R : ℕ) : floorDensity R ≤ 1 := by
  have ha : 0 ≤ alpha R := sum_nonneg (fun _ _ => by positivity)
  exact (floor_bounds R).2.trans (Real.exp_le_one_iff.mpr (neg_nonpos.mpr ha))

/-- Joint approximation of the two scores by one choice of cofactor.
The beta bound keeps the effect of the added primes on the profile small. -/
theorem approach {R : ℕ} [NeZero R] (ho : Odd R) (sr : Squarefree R)
    (pr : ∀ r ∈ R.primeFactors, a.q < r) (B : ℕ)
    {z ε : ℝ} (hu : z < 12) (hl : 19/2 < floorDensity R * z) (he : 0 < ε)
    {P : ℝ → Prop} (hP : ∀ᶠ y in 𝓝 z, P y) :
    ∃ S, Allowed a R S B ∧ beta S < ε ∧ score a S = floorDensity R * score a (R*S) ∧
      P (score a (R*S)) := by
  have hf := (floor_bounds R).1
  have hz : 19/2 / floorDensity R < z := by rw [div_lt_iff₀ hf,mul_comm z]; exact hl
  have hR : score a R < 19/2 / floorDensity R := by
    rw [score_eq a pr]
    exact div_lt_div_of_pos_right (base_bound a.hp a.hq a.hp5 a.hpq) hf
  obtain ⟨d,hd,hnear⟩ := Metric.eventually_nhds_iff.mp hP
  obtain ⟨l,hll,hlu⟩ := exists_between (max_lt hz (sub_lt_self z hd))
  obtain ⟨hll',hdl⟩ := max_lt_iff.mp hll
  have hrl := hR.trans hll'
  have h0 : 0 < score a R := div_pos (by norm_num) (floor_bounds _).1
  have hl0 := h0.trans hrl
  have hz0 := hl0.trans hlu
  obtain ⟨S,hs,hos,ss,ps,hlo,hhi,hb⟩ := first_crossing_squarefree
    (div_pos h0 hz0) (div_lt_div_of_pos_left h0 hl0 hlu) ((div_lt_one hl0).mpr hrl)
    he (max (max B a.q) R)
  let : NeZero S := ⟨hs.ne'⟩
  have hps (r : ℕ) (h : r ∈ S.primeFactors) : max B a.q < r :=
    (le_max_left _ _).trans_lt (ps r h)
  have hqs (r : ℕ) (h : r ∈ S.primeFactors) : a.q < r :=
    (le_max_right _ _).trans_lt (hps r h)
  have hc : R.Coprime S := by
    apply (Nat.disjoint_primeFactors (NeZero.ne R) hs.ne').mp
    apply disjoint_left.mpr
    intro r hqr hq
    have hle := Nat.le_of_dvd (NeZero.pos R) (Nat.dvd_of_mem_primeFactors hqr)
    exact (ps r hq).not_ge (hle.trans (le_max_right _ _))
  obtain ⟨pt,hscore,hpre⟩ := score_mul a pr hqs hc
  have fs := (floor_bounds S).1
  have htlo : l < score a (R*S) := by
    rw [hscore,lt_div_iff₀ fs,mul_comm l]
    exact (lt_div_iff₀ hl0).mp hhi
  have hthi : score a (R*S) < z := by
    rw [hscore,div_lt_iff₀ fs,mul_comm z]
    exact (div_lt_iff₀ hz0).mp hlo
  have hslo : 19/2 < score a S := by
    rw [hpre,mul_comm,← div_lt_iff₀ hf]
    exact hll'.trans htlo
  have hle : score a S ≤ score a (R*S) := by
    rw [hpre]
    exact mul_le_of_le_one_left (hl0.trans htlo).le (floor_max R)
  have hst : InBand a S := ⟨hs,hos,ss,hqs,hslo,hle.trans_lt (hthi.trans hu)⟩
  have htt : InBand a (R*S) :=
    ⟨Nat.mul_pos (NeZero.pos R) hs,ho.mul hos,(Nat.squarefree_mul hc).mpr ⟨sr,ss⟩,
      pt,hslo.trans_le hle,hthi.trans hu⟩
  refine ⟨S,⟨hst,htt,hc,fun r hr => (le_max_left _ _).trans_lt (hps r hr)⟩,hb,hpre,hnear ?_⟩
  rw [Real.dist_eq,abs_lt]
  constructor <;> linarith only [hdl,htlo,hthi,hd]

private theorem signed {R : ℕ} [NeZero R] (ho : Odd R) (sr : Squarefree R)
    (pr : ∀ r ∈ R.primeFactors, a.q < r) {z c : ℝ} (hu : z < 12)
    (hl : 19/2 < floorDensity R * z) (hc : c = 1 ∨ c = -1)
    (hneg : c * H a R z < 0) (hpos : 0 < H a 1 (floorDensity R * z)) (B : ℕ) :
    ∃ S, Allowed a R S B ∧ 0 < gap a S ∧ c * gap a (R*S) < 0 := by
  have hz : 0 < z :=
    pos_of_mul_pos_right (lt_trans (by norm_num) hl) (floor_bounds R).1.le
  have hs : floorDensity R * z < 12 := (mul_le_of_le_one_left hz.le (floor_max R)).trans_lt hu
  obtain ⟨ε,he,hfinal⟩ := transfer_cut a ho hu hc hneg
  obtain ⟨δ,hd,hstart⟩ := transfer_cut a (R:=1) (by decide) hs (c:=-1) (Or.inr rfl)
    (by rw [neg_one_mul]; exact neg_lt_zero.mpr hpos)
  have hcont : ContinuousAt (fun y => floorDensity R * y) z := by fun_prop
  obtain ⟨S,hallow,hb,hpre,hf,hi⟩ := approach a ho sr pr B hu hl (lt_min he hd)
    (hfinal.and (hcont.eventually hstart))
  have ⟨⟨hs0,hos,_,ps,_,hsu⟩,⟨_,hot,_,pt,_,htu⟩,hcop,_⟩ := hallow
  let : NeZero S := ⟨hs0.ne'⟩
  have h5 (r : ℕ) (hr : r ∈ S.primeFactors) : 5 ≤ r :=
    a.hp5.trans (a.hpq.trans (ps r hr)).le
  have hl₁ := hi S hos h5 (lt_min_iff.mp hb).2
  have hl₂ := hf S hos h5 (lt_min_iff.mp hb).1
  have hcore (v : ℝ) : block a 1 v = core a v := by
    funext x y
    rw [block,sign_one,one_mul,one_mul]
  change (-1) * signAvg S (block a 1 (floorDensity R * score a (R*S))) < 0 at hl₁
  rw [neg_one_mul,neg_lt_zero,hcore,← hpre] at hl₁
  refine ⟨S,hallow,?_,?_⟩
  · rw [difference a hos ps hsu.le]
    exact mul_pos (mul_pos (floor_bounds _).1 (by norm_num)) hl₁
  rw [difference a hot pt htu.le,block_crt_eq a hcop,mul_left_comm]
  exact mul_neg_of_pos_of_neg (mul_pos (floor_bounds _).1 (by norm_num)) hl₂

theorem reverses {R : ℕ} [NeZero R] (ho : Odd R) (sr : Squarefree R)
    (pr : ∀ r ∈ R.primeFactors, a.q < r) {z : ℝ} (hu : z < 12)
    (hl : 19/2 < floorDensity R * z) (hneg : H a R z < 0)
    (hpos : 0 < H a 1 (floorDensity R * z)) (B : ℕ) : Reverses a R B := by
  obtain ⟨S,ha,hp,hn⟩ := signed a ho sr pr hu hl (c:=1) (Or.inl rfl)
    (by simpa only [one_mul]) hpos B
  exact ⟨S,ha,hp,by simpa only [one_mul] using hn⟩

theorem positive_both {R : ℕ} [NeZero R] (ho : Odd R) (sr : Squarefree R)
    (pr : ∀ r ∈ R.primeFactors, a.q < r) {z : ℝ} (hu : z < 12)
    (hl : 19/2 < floorDensity R * z) (hgood : 0 < H a R z)
    (hpos : 0 < H a 1 (floorDensity R * z)) (B : ℕ) :
    ∃ S, Allowed a R S B ∧ 0 < gap a S ∧ 0 < gap a (R*S) := by
  obtain ⟨S,ha,hp,hn⟩ := signed a ho sr pr hu hl (c:=-1) (Or.inr rfl)
    (by simpa only [neg_one_mul,neg_lt_zero]) hpos B
  exact ⟨S,ha,hp,by simpa only [neg_one_mul,neg_lt_zero] using hn⟩

private theorem barrier {R S B : ℕ} [NeZero R] (ho : Odd R)
    (hs : ∀ z : ℝ, 0 ≤ z → z ≤ 12 → 0 ≤ H a R z)
    (h : Allowed a R S B) :
    0 ≤ gap a (R*S) ∧ (0 < H a R (score a (R*S)) → 0 < gap a (R*S)) := by
  obtain ⟨⟨hs0,hos,_,ps,_,_⟩,⟨_,hot,_,pt,hl,hu⟩,hc,_⟩ := h
  let : NeZero S := ⟨hs0.ne'⟩
  have h5 (r : ℕ) (hr : r ∈ S.primeFactors) : 5 ≤ r :=
    a.hp5.trans (a.hpq.trans (ps r hr)).le
  let z := score a (R*S)
  have hz : 0 < z := lt_trans (by norm_num) hl
  have hf := block_unmarked a ho hu.le
  have hdiag (t : ℝ) (ht : 1 ≤ t) : 0 ≤ block a R z t t := by
    rw [diagonal a R z ht]
    have ht' := zero_le_one.trans ht
    exact mul_nonneg ht' (hs _ (div_nonneg hz.le ht') ((div_le_self hz.le ht).trans hu.le))
  rw [difference a hot pt hu.le,block_crt_eq a hc]
  exact ⟨mul_nonneg (mul_pos (floor_bounds _).1 (by norm_num : (0:ℝ) < 3/8)).le
      (sign_nonneg hos h5 _ hf hdiag),
    fun hpos => mul_pos (mul_pos (floor_bounds _).1 (by norm_num)) (sign_strict hos h5 _ hf hdiag hpos)⟩

theorem blocked {R : ℕ} [NeZero R] (ho : Odd R) (sr : Squarefree R)
    (pr : ∀ r ∈ R.primeFactors, a.q < r) (hF : 19/24 < floorDensity R)
    (hs : ∀ z : ℝ, 0 ≤ z → z ≤ 12 → 0 ≤ H a R z) (B : ℕ) :
    (∃ S, Allowed a R S B) ∧ ¬Reverses a R B := by
  constructor
  · have hf := (floor_bounds R).1
    have h : 19/2 / floorDensity R < 12 := (div_lt_iff₀ hf).mpr (by linarith)
    obtain ⟨z,hl,hu⟩ := exists_between h
    have hl' : 19/2 < floorDensity R * z := by rw [mul_comm,← div_lt_iff₀ hf]; exact hl
    obtain ⟨S,ha,_⟩ := approach a ho sr pr B hu hl' zero_lt_one (P:=fun _ => True)
      (Eventually.of_forall fun _ => trivial)
    exact ⟨S,ha⟩
  rintro ⟨S,ha,_,hn⟩
  exact hn.not_ge (barrier a ho hs ha).1

theorem strict_blocked {R : ℕ} [NeZero R] (ho : Odd R)
    (hs : ∀ z : ℝ, 0 ≤ z → z ≤ 12 → 0 ≤ H a R z)
    (hp : ∀ z : ℝ, 19/2 < z → z < 12 → 0 < H a R z)
    {S B : ℕ} (h : Allowed a R S B) : 0 < gap a (R*S) :=
  (barrier a ho hs h).2 (hp _ h.2.1.2.2.2.2.1 h.2.1.2.2.2.2.2)

end FareyProfile.Vary
#print axioms FareyProfile.Vary.score_eq
#print axioms FareyProfile.Vary.approach
#print axioms FareyProfile.Vary.reverses
#print axioms FareyProfile.Vary.positive_both
#print axioms FareyProfile.Vary.blocked
#print axioms FareyProfile.Vary.strict_blocked
