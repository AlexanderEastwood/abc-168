import EqualDensity

/-!
A multiplicative net of densities that agree with their sign reversals.
At each prime power there are two usable factors. Their ratio is 1 − 1/p,
so any gap between the two scaled intervals is covered by the larger
left endpoint.
-/
noncomputable section
namespace FareyProfile

private def Covers (n : ℕ) [NeZero n] (δ x y : ℝ) :=
  ∀ t : ℝ, x ≤ t → t ≤ y → ∃ z, matched n z ∧ t ≤ z ∧ (1-δ)*z ≤ t

private theorem scale_cover {l m : ℕ} [NeZero l] [NeZero m] (hc : l.Coprime m)
    {a δ x y : ℝ} (ha : 0 < a) (hm : matched l a) (h : Covers m δ x y) :
    Covers (l*m) δ (a*x) (a*y) := by
  intro t ht ht'
  obtain ⟨z,hz,hz₁,hz₂⟩ := h (t/a)
    ((le_div_iff₀ ha).mpr (by rwa [mul_comm])) ((div_le_iff₀ ha).mpr (by rwa [mul_comm]))
  refine ⟨a*z,matched_mul hc hm hz,?_,?_⟩
  · rw [mul_comm]
    exact (div_le_iff₀ ha).mp hz₁
  · rw [mul_comm a,← mul_assoc]
    exact (le_div_iff₀ ha).mp hz₂

private theorem two_cover {l m : ℕ} [NeZero l] [NeZero m] (hc : l.Coprime m)
    {a b δ x y : ℝ} (ha : 0 < a) (hb : 0 < b) (hab : (1-δ)*b ≤ a)
    (hma : matched l a) (hmb : matched l b) (hx : 0 < x) (hxy : x ≤ y)
    (hmx : matched m x) (h : Covers m δ x y) : Covers (l*m) δ (a*x) (b*y) := by
  intro t ht ht'
  by_cases ht₁ : t ≤ a*y
  · exact scale_cover hc ha hma h t ht ht₁
  by_cases ht₂ : b*x ≤ t
  · exact scale_cover hc hb hmb h t ht₂ ht'
  refine ⟨b*x,matched_mul hc hmb hmx,(lt_of_not_ge ht₂).le,?_⟩
  calc
    (1-δ)*(b*x) = (1-δ)*b*x := (mul_assoc _ _ _).symm
    _ ≤ a*x := mul_le_mul_of_nonneg_right hab hx.le
    _ ≤ a*y := mul_le_mul_of_nonneg_left hxy ha.le
    _ ≤ t := (lt_of_not_ge ht₁).le

private theorem match_interval (n : ℕ) (hn : 0 < n) (ho : Odd n) {δ : ℝ}
    (hd : 0 < δ) (hd' : δ < 1/4) :
    ∀ [NeZero n], beta n < δ^2 → ∃ x y, 0 < x ∧ x ≤ y ∧ matched n x ∧
      x ≤ Real.exp (-alpha n) ∧ 1-beta n ≤ y ∧ Covers n δ x y := by
  refine odd_induction (P := fun m => ∀ [NeZero m], beta m < δ^2 →
    ∃ x y, 0 < x ∧ x ≤ y ∧ matched m x ∧ x ≤ Real.exp (-alpha m) ∧
      1-beta m ≤ y ∧ Covers m δ x y) ?_ ?_ n hn ho
  · intro _ _
    refine ⟨1,1,zero_lt_one,le_rfl,matched_one,by simp [alpha],by simp [beta],?_⟩
    intro t ht ht'
    exact ⟨1,matched_one,ht',by linarith⟩
  intro p e m hp _ he hm _ hc ih _ hβ
  let : NeZero p := ⟨hp.ne_zero⟩
  let : NeZero m := ⟨hm.ne'⟩
  let r : ℝ := 1/(p:ℝ)
  have hα : alpha (p^e*m) = r + alpha m := prime_sum hp he hm hc _
  have hsum : beta (p^e*m) = r^2 + beta m := prime_sum hp he hm hc _
  rw [hsum] at hβ
  have hbm : 0 ≤ beta m := Finset.sum_nonneg fun _ _ => sq_nonneg _
  have hr : 0 < r := by unfold r; positivity
  have hrd : r < δ := by nlinarith
  have hp₅ : 5 ≤ p := by
    have h4 : (4:ℝ) < p := by
      have : 1/(p:ℝ) < 1/4 := hrd.trans hd'
      rw [div_lt_iff₀ (by positivity : (0:ℝ) < p)] at this
      linarith
    exact_mod_cast h4
  obtain ⟨x,y,hx,hxy,hmatch,hlo,hhi,hcov⟩ := ih (by linarith [sq_nonneg r])
  let b := 1-r^2
  have hb : 0 < b := by unfold b; nlinarith
  have hb' : b ≤ 1 := sub_le_self _ (sq_nonneg _)
  have hr' : 0 < 1-r := by linarith
  have ha : 0 < baseWeight r := mul_pos hb hr'
  have hab : baseWeight r ≤ b := mul_le_of_le_one_right hb.le (by linarith)
  have hma : matched (p^e) (baseWeight r) := matched_base hp he hp₅
  have hmb : matched (p^e) b := matched_flat hp he
  refine ⟨baseWeight r*x,b*y,mul_pos ha hx,mul_le_mul hab hxy hx.le hb.le,
    matched_mul hc hma hmatch,?_,?_,two_cover hc ha hb ?_ hma hmb hx hxy hmatch hcov⟩
  · rw [hα,neg_add,Real.exp_add]
    refine mul_le_mul ?_ hlo hx.le (Real.exp_pos _).le
    calc
      baseWeight r ≤ 1-r := mul_le_of_le_one_left hr'.le hb'
      _ ≤ Real.exp (-r) := by linarith [Real.add_one_le_exp (-r)]
  · rw [hsum]
    refine le_trans ?_ (mul_le_mul_of_nonneg_left hhi hb.le)
    unfold b
    nlinarith [mul_nonneg (sq_nonneg r) hbm]
  · rw [mul_comm]
    exact mul_le_mul_of_nonneg_left (sub_le_sub_left hrd.le 1) hb.le

theorem match_net (n : ℕ) (hn : 0 < n) (ho : Odd n) {δ : ℝ} (hd : 0 < δ)
    (hd' : δ < 1/4) (hb : beta n < δ^2) [NeZero n] (t : ℝ)
    (hlo : Real.exp (-alpha n) ≤ t) (hhi : t ≤ 1-beta n) :
    ∃ z, matched n z ∧ t ≤ z ∧ (1-δ)*z ≤ t := by
  obtain ⟨_,_,_,_,_,hx,hy,h⟩ := match_interval n hn ho hd hd' hb
  exact h t (hx.trans hlo) (hhi.trans hy)

end FareyProfile
#print axioms FareyProfile.match_net
