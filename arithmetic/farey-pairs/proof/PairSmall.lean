import PairTransfer

/-! One or two distinct primes above 17 always permit a reversal for (7,17). -/
noncomputable section
namespace FareyProfile.Vary
namespace Small

def swap : Pair := ⟨7,17,by decide,by decide,by decide,by decide⟩
def root : ℝ := 2459757457/217121952
def top : ℝ := 1199/100

private theorem formula {x : ℝ} (hx : 54/5 ≤ x) :
    H swap 1 x =
      max 0 ((34/3-x)/14521248) -
      max 0 (min (16*(x-133/12)/3271350528) ((1183/96-x)/3271350528)) := by
  have a : swapTent 7 x 1 = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have b : swapTent 17 x 1 = 0 := by
    apply max_eq_left
    apply min_le_of_right_le
    norm_num
    linarith
  have c : swapTent 7 x (17/(17-1)*1) =
      max 0 (((19/2+7/(7-1))*(17/(17-1)*1)-x)/7) := by
    unfold swapTent
    rw [min_eq_right (by norm_num; linarith)]
  rw [H_one]
  change swapArm 7 17 x 1 - swapArm 17 7 x 1 = _
  rw [swapArm,swapArm,a,b,c,mul_zero,mul_zero,zero_add,zero_add]
  unfold swapTent
  rw [← mul_assoc (1/(7^6-7^4) : ℝ) (1/(17+1)), ← mul_assoc (1/(17^6-17^4) : ℝ) (1/(7+1)),
    mul_max_of_nonneg _ _ (by norm_num),mul_max_of_nonneg _ _ (by norm_num),
    mul_zero,mul_zero,mul_min_of_nonneg _ _ (by norm_num)]
  congr 2
  · ring
  · congr 1 <;> ring

private theorem below {x : ℝ} (hx : 54/5 ≤ x) (hu : x < root) : 0 < H swap 1 x := by
  rw [formula hx, sub_pos]
  unfold root at hu
  refine lt_of_lt_of_le ?_ (le_max_right _ _)
  exact max_lt (by linarith) (min_lt_of_right_lt (by linarith))

private theorem above {x : ℝ} (hx : root < x) (hu : x ≤ 12) : H swap 1 x < 0 := by
  unfold root at hx
  rw [formula (by linarith : 54/5 ≤ x), sub_neg,
    min_eq_right (by linarith)]
  exact lt_of_lt_of_le (max_lt (by linarith) (by linarith)) (le_max_right _ _)

private theorem center : H swap 1 root = 0 := by
  rw [formula (by norm_num [root] : 54/5 ≤ root)]
  norm_num [root]

private theorem edge {x : ℝ} (hx : 34/3 ≤ x) (hu : x ≤ 12) :
    H swap 1 x ≤ -98 / 10^12 := by
  rw [formula (by linarith : 54/5 ≤ x),max_eq_left (by linarith : (34/3-x)/14521248 ≤ 0),
    min_eq_right (by linarith)]
  linarith only [hu,le_max_right (0:ℝ) ((1183/96-x)/3271350528)]

private theorem peak {x : ℝ} (hx : 217/20 ≤ x) :
    H swap 1 x ≤ 34000 / 10^12 := by
  rw [formula (by linarith : 54/5 ≤ x)]
  apply (sub_le_self _ (le_max_left _ _)).trans
  exact max_le (by norm_num) (by linarith)

private def d (r : ℕ) : ℝ := floorDensity r * flatRatio r

private theorem basic {r : ℕ} (hr : r.Prime) (hr' : 19 ≤ r) :
    1 < flatRatio r ∧ flatRatio r ≤ 19/18 ∧ 360/361 ≤ d r ∧ d r < 1 := by
  have hr0 : (19:ℝ) ≤ r := by exact_mod_cast hr'
  have hr1 : 0 < (r:ℝ)-1 := by linarith
  have hr2 : 0 < (r:ℝ) := by linarith
  have hd : d r = 1 - 1/(r:ℝ)^2 := by
    rw [d,floorDensity, hr.primeFactors, Finset.prod_singleton,baseWeight,flatRatio]
    field_simp
  rw [hd,flatRatio,lt_div_iff₀ hr1,div_le_iff₀ hr1]
  refine ⟨by linarith,by linarith,?_,sub_lt_self _ (by positivity)⟩
  have h : 1/(r:ℝ)^2 ≤ 1/19^2 := one_div_le_one_div_of_le (by norm_num)
    (pow_le_pow_left₀ (by norm_num) hr0 2)
  linarith

private theorem larger {r : ℕ} (hr : r.Prime) (hr' : 23 ≤ r) :
    flatRatio r ≤ 23/22 ∧ 528/529 ≤ d r := by
  have hr0 : (23:ℝ) ≤ r := by exact_mod_cast hr'
  have hr1 : 0 < (r:ℝ)-1 := by linarith
  have hr2 : 0 < (r:ℝ) := by linarith
  have hd : d r = 1 - 1/(r:ℝ)^2 := by
    rw [d,floorDensity, hr.primeFactors, Finset.prod_singleton,baseWeight,flatRatio]
    field_simp
  rw [hd,flatRatio,div_le_iff₀ hr1]
  refine ⟨by linarith,?_⟩
  have h : 1/(r:ℝ)^2 ≤ 1/23^2 := one_div_le_one_div_of_le (by norm_num)
    (pow_le_pow_left₀ (by norm_num) hr0 2)
  linarith

private theorem fold {r R : ℕ} [NeZero r] [NeZero R] (ho : Odd R) (hr : r.Prime)
    (h5 : 5 ≤ r) (hc : r.Coprime R) {z : ℝ} (hz : z ≤ 12) :
    H swap (r*R) z = flatMass r * flatRatio r *
      ((r-3:ℝ)*H swap R z + H swap R (z/flatRatio r)) := by
  have hr0 : (5:ℝ) ≤ r := by exact_mod_cast h5
  have he : unitMass r = flatMass r * flatRatio r * (r-3:ℝ) := by
    rw [unitMass,flatMass,flatRatio]
    rw [show (r:ℝ)^2 - 1 = (r+1)*(r-1) by ring]
    have h : 0 < (r:ℝ)-1 := by linarith
    field_simp
  rw [H_cons swap ho hr h5 hc hz,he,mul_add,mul_assoc (flatMass r * flatRatio r)]

private theorem one {r : ℕ} [NeZero r] (hr : r.Prime) (h5 : 5 ≤ r)
    {z : ℝ} (hz : z ≤ 12) :
    H swap r z = flatMass r * flatRatio r *
      ((r-3:ℝ) * H swap 1 z + H swap 1 (z/flatRatio r)) := by
  simpa only [Nat.mul_one] using fold odd_one hr h5 (Nat.coprime_one_right _) hz

theorem singleton {r : ℕ} [NeZero r] (hr : r.Prime) (hr' : 19 ≤ r) :
    ∃ z : ℝ, z < 12 ∧ 19/2 < floorDensity r * z ∧
      0 < H swap 1 (floorDensity r * z) ∧ H swap r z < 0 := by
  obtain ⟨h1,h2,h3,h4⟩ := basic hr hr'
  have hp : 0 < flatRatio r := by linarith
  have ht : root * flatRatio r < 12 := by unfold root; linarith
  have hlu : 54/5 ≤ floorDensity r * (root * flatRatio r) ∧
      floorDensity r * (root * flatRatio r) < root := by
    rw [mul_left_comm, ← d]
    unfold root
    constructor <;> linarith
  refine ⟨_,ht,by linarith only [hlu.1],below hlu.1 hlu.2,?_⟩
  have h5 : 5 ≤ r := by omega
  rw [one hr h5 ht.le,mul_div_cancel_right₀ _ hp.ne',center,add_zero]
  have hr0 : (19:ℝ) ≤ r := by exact_mod_cast hr'
  have hv := (sparse_weights h5).2.1
  exact mul_neg_of_pos_of_neg (mul_pos hv hp)
    (mul_neg_of_pos_of_neg (by linarith) (above (by unfold root; linarith) ht.le))

private theorem shifted {r s : ℕ} [NeZero r] [NeZero s]
    (hr : r.Prime) (hs : s.Prime) (hr' : 19 ≤ r) (hs' : 23 ≤ s)
    (hc : r.Coprime s) {z : ℝ} (hz : z ≤ 12) (hz0 : 0 < z)
    (hn : (r-3:ℝ) * ((s-3:ℝ)*H swap 1 z + H swap 1 (z/flatRatio s)) +
      ((s-3:ℝ)*H swap 1 (z/flatRatio r) + H swap 1 (z/flatRatio r/flatRatio s)) < 0) :
    H swap (r*s) z < 0 := by
  have h5 : 5 ≤ r := by omega
  have h5' : 5 ≤ s := by omega
  have h1 := (basic hr hr').1
  have h2 := (basic hs (by omega)).1
  have hu := (div_le_self hz0.le h1.le).trans hz
  rw [fold (hs.odd_of_ne_two (by omega)) hr h5 hc hz,one hs h5' hz,one hs h5' hu,
    mul_left_comm ((r:ℝ)-3),← mul_add]
  exact mul_neg_of_pos_of_neg (mul_pos (sparse_weights h5).2.1 (by linarith))
    (mul_neg_of_pos_of_neg (mul_pos (sparse_weights h5').2.1 (by linarith)) hn)

private theorem at_top {r s : ℕ} [NeZero r] [NeZero s]
    (hr : r.Prime) (hs : s.Prime) (hr' : 19 ≤ r) (hs' : 23 ≤ s)
    (hc : r.Coprime s) (hshift : 543/50 ≤ top / flatRatio r / flatRatio s) :
    H swap (r*s) top < 0 := by
  have ht : top ≤ 12 := by norm_num [top]
  have ht0 : 0 < top := by norm_num [top]
  apply shifted hr hs hr' hs' hc ht ht0
  have aux (n : ℕ) (hn : n.Prime) (hb : 19 ≤ n) :
      H swap 1 (top / flatRatio n) ≤ -98 / 10^12 := by
    obtain ⟨h1,h2,_⟩ := basic hn hb
    apply edge _ ((div_le_self ht0.le h1.le).trans ht)
    rw [le_div_iff₀ (by linarith : 0 < flatRatio n)]
    unfold top
    linarith
  have hr0 : (19:ℝ) ≤ r := by exact_mod_cast hr'
  have hs0 : (23:ℝ) ≤ s := by exact_mod_cast hs'
  have ea := edge (by norm_num [top] : 34/3 ≤ top) ht
  have eb := aux s hs (by omega)
  have ec := aux r hr hr'
  have ed := peak (by linarith only [hshift] : 217/20 ≤ top / flatRatio r / flatRatio s)
  have e1 := mul_le_mul_of_nonneg_left ea (by linarith : 0 ≤ (s:ℝ)-3)
  have e2 := mul_le_mul_of_nonneg_left ec (by linarith : 0 ≤ (s:ℝ)-3)
  have e3 := mul_le_mul_of_nonneg_left (add_le_add e1 eb) (by linarith : 0 ≤ (r:ℝ)-3)
  have e4 := mul_nonneg (sub_nonneg.mpr hr0) (sub_nonneg.mpr hs0)
  linarith only [hr0,hs0,e2,e3,e4,ed]

theorem double {r s : ℕ} [NeZero r] [NeZero s]
    (hr : r.Prime) (hs : s.Prime) (hr' : 19 ≤ r) (hs' : 23 ≤ s)
    (hc : r.Coprime s) :
    ∃ z : ℝ, z < 12 ∧ 19/2 < floorDensity (r*s) * z ∧
      0 < H swap 1 (floorDensity (r*s) * z) ∧ H swap (r*s) z < 0 := by
  obtain ⟨h1,h2,h3,h4⟩ := basic hr hr'
  obtain ⟨k1,_,_,k4⟩ := basic hs (by omega)
  obtain ⟨k2,k3⟩ := larger hs hs'
  have hr0 : 0 < flatRatio r := by linarith
  have hs0 : 0 < flatRatio s := by linarith
  have hp : 0 < root := by norm_num [root]
  obtain ⟨u,hu,hu',he⟩ : ∃ u : ℝ, 543/50 ≤ u ∧ u ≤ root ∧
      (u = root ∧ root * flatRatio s * flatRatio r ≤ top ∨
       u * flatRatio s * flatRatio r = top) := by
    by_cases h : root * flatRatio s * flatRatio r ≤ top
    · exact ⟨root,by norm_num [root],le_rfl,Or.inl ⟨rfl,h⟩⟩
    refine ⟨top/flatRatio r/flatRatio s,?_,?_,Or.inr ?_⟩
    · rw [le_div_iff₀ hs0,le_div_iff₀ hr0]
      have hm := mul_le_mul k2 h2 hr0.le (by norm_num)
      unfold top
      linarith only [hm]
    · rw [div_le_iff₀ hs0,div_le_iff₀ hr0]
      exact (not_le.mp h).le
    · field_simp
  let z := u * flatRatio s * flatRatio r
  have ht : z < 12 := by
    apply lt_of_le_of_lt _ (show top < 12 by norm_num [top])
    rcases he with ⟨rfl,h⟩ | h
    · exact h
    exact h.le
  have hfloor : 54/5 ≤ floorDensity (r*s) * z ∧ floorDensity (r*s) * z < root := by
    rw [block_floor hc,show floorDensity r * floorDensity s * z = d r * d s * u by
      unfold d z; ring]
    have low := mul_le_mul (mul_le_mul h3 k3 (by norm_num) (by linarith)) hu
      (by norm_num) (by have : 0 < d r := by linarith
                        have : 0 < d s := by linarith
                        positivity)
    refine ⟨by linarith only [low],?_⟩
    apply lt_of_lt_of_le _ hu'
    exact mul_lt_of_lt_one_left (by linarith)
      (by nlinarith [mul_pos (sub_pos.mpr h4) (by linarith : 0 < d s)])
  refine ⟨z,ht,by linarith only [hfloor.1],below hfloor.1 hfloor.2,?_⟩
  rcases he with ⟨hu0,_⟩ | h
  · have hz : z = root * flatRatio s * flatRatio r := by rw [← hu0]
    have hxr : z / flatRatio r = root * flatRatio s := by
      rw [hz,mul_div_cancel_right₀ _ hr0.ne']
    have hxs : z / flatRatio s = root * flatRatio r := by
      rw [hz,mul_right_comm,mul_div_cancel_right₀ _ hs0.ne']
    have hs1 : root < root * flatRatio s := lt_mul_of_one_lt_right hp k1
    have hr1 : root < root * flatRatio r := lt_mul_of_one_lt_right hp h1
    have hzr : root < z := hz.symm ▸ hs1.trans (lt_mul_of_one_lt_right (hp.trans hs1) h1)
    have hz0 := hp.trans hzr
    apply shifted hr hs hr' hs' hc ht.le hz0
    rw [hxr,mul_div_cancel_right₀ _ hs0.ne',center,add_zero]
    have hr2 : (19:ℝ) ≤ r := by exact_mod_cast hr'
    have hs2 : (23:ℝ) ≤ s := by exact_mod_cast hs'
    have hs3 : root * flatRatio s ≤ 12 :=
      hxr ▸ (div_le_self hz0.le h1.le).trans ht.le
    exact add_neg (mul_neg_of_pos_of_neg (by linarith)
      (add_neg (mul_neg_of_pos_of_neg (by linarith) (above hzr ht.le))
        (above (hxs.symm ▸ hr1) ((div_le_self hz0.le k1.le).trans ht.le))))
      (mul_neg_of_pos_of_neg (by linarith) (above hs1 hs3))
  · rw [show z = top from h]
    apply at_top hr hs hr' hs' hc
    rw [← h,mul_div_cancel_right₀ _ hr0.ne',mul_div_cancel_right₀ _ hs0.ne']
    exact hu

theorem one_reverses {r : ℕ} (hr : r.Prime) (hr' : 17 < r) (B : ℕ) :
    Reverses swap r B := by
  have : NeZero r := ⟨hr.ne_zero⟩
  have hr19 : 19 ≤ r := by
    by_contra! h
    have eq : r = 18 := by omega
    exact (by decide : ¬ Nat.Prime 18) (eq ▸ hr)
  obtain ⟨z,hu,hl,hp,hn⟩ := singleton hr hr19
  apply reverses swap (hr.odd_of_ne_two (by omega)) hr.squarefree _ hu hl hn hp B
  rw [hr.primeFactors]
  simpa only [Finset.mem_singleton,forall_eq,swap] using hr'

theorem two_reverses {r s : ℕ} (hr : r.Prime) (hs : s.Prime)
    (hr' : 17 < r) (hrs : r < s) (B : ℕ) : Reverses swap (r*s) B := by
  have : NeZero r := ⟨hr.ne_zero⟩
  have : NeZero s := ⟨hs.ne_zero⟩
  have hr19 : 19 ≤ r := by
    by_contra! h
    have eq : r = 18 := by omega
    exact (by decide : ¬ Nat.Prime 18) (eq ▸ hr)
  have hs23 : 23 ≤ s := by
    by_contra! h
    have h0 : 20 ≤ s := by omega
    interval_cases s <;> revert hs <;> decide
  have hc := (Nat.coprime_primes hr hs).mpr hrs.ne
  obtain ⟨z,hu,hl,hp,hn⟩ := double hr hs hr19 hs23 hc
  apply reverses swap ((hr.odd_of_ne_two (by omega)).mul (hs.odd_of_ne_two (by omega)))
    ((Nat.squarefree_mul hc).mpr ⟨hr.squarefree,hs.squarefree⟩) _ hu hl hn hp B
  rw [Nat.primeFactors_mul hr.ne_zero hs.ne_zero,hr.primeFactors,hs.primeFactors]
  simp only [Finset.mem_union,Finset.mem_singleton]
  change ∀ p : ℕ, p = r ∨ p = s → 17 < p
  omega

end Small
end FareyProfile.Vary
#print axioms FareyProfile.Vary.Small.one_reverses
#print axioms FareyProfile.Vary.Small.two_reverses
