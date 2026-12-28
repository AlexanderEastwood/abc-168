import PairTransfer
import SeedList
import PairSpread

/-! Reversal via a score at the farthest shifted root.
Only the branch that chooses every shift lands on the root. Any
unshifted prime in a branch puts its score strictly above the root. -/
noncomputable section
namespace FareyProfile.Vary

private theorem spread_pos_aux {l : List ℕ} (h : Seed.Valid l) : 0 < spread l := by
  unfold spread
  apply List.prod_pos
  intro y hy
  obtain ⟨p,hp,rfl⟩ := List.mem_map.mp hy
  have hp' := (h.pr p hp).2
  exact zero_lt_one.trans_le (sparse_weights (p:=p) (by omega)).2.2

/-- At or beyond the largest shifted root, all branch values are
nonpositive. For a nonempty list the unshifted branch is strictly negative. -/
theorem spread_negative {a : Pair} {ρ : ℝ}
    (hρ : 0 < ρ) (hzero : H a 1 ρ = 0)
    (hneg : ∀ x : ℝ, ρ < x → x ≤ 114/10 → H a 1 x < 0)
    {l : List ℕ} (h : Seed.Valid l) {x : ℝ}
    (hx : ρ * spread l ≤ x) (hu : x ≤ 114/10) :
    @H a l.prod ⟨h.ne⟩ x ≤ 0 ∧ (l ≠ [] ∨ ρ * spread l < x → @H a l.prod ⟨h.ne⟩ x < 0) := by
  induction l generalizing x with
  | nil =>
    simp only [spread,List.map_nil,List.prod_nil,mul_one] at hx ⊢
    constructor
    · rcases hx.eq_or_lt with rfl|hlt
      · exact hzero.le
      · exact (hneg x hlt hu).le
    exact fun hor => hneg x (hor.resolve_left (by simp)) hu
  | cons p l ih =>
    obtain ⟨hp,hp11⟩ := h.pr p List.mem_cons_self
    have hp5 : 5 ≤ p := by omega
    let : NeZero p := ⟨hp.ne_zero⟩
    let : NeZero l.prod := ⟨h.tail.ne⟩
    obtain ⟨hU,hV,hW⟩ := sparse_weights hp5
    have hw : 1 < flatRatio p := by
      have hpr : (11:ℝ) < p := by exact_mod_cast hp11
      rw [flatRatio,lt_div_iff₀ (by linarith : 0 < (p:ℝ) - 1)]
      linarith
    have hwp := zero_lt_one.trans hw
    have hL : 0 < ρ * spread l := mul_pos hρ (spread_pos_aux h.tail)
    have hshift : ρ * spread l * flatRatio p ≤ x := by
      rw [mul_assoc,mul_comm (spread l)]
      exact hx
    have hordinary := (lt_mul_of_one_lt_right hL hw).trans_le hshift
    have h1 := (ih h.tail hordinary.le hu).2 (Or.inr hordinary)
    have h2 := (ih h.tail ((le_div_iff₀ hwp).mpr hshift)
      ((div_le_self (hL.trans hordinary).le hW).trans hu)).1
    have he : @H a (p::l).prod ⟨h.ne⟩ x < 0 := by
      change H a (p*l.prod) x < 0
      rw [H_cons a h.tail.odd hp hp5 h.cop (hu.trans (by norm_num))]
      exact add_neg_of_neg_of_nonpos (mul_neg_of_pos_of_neg hU h1)
        (mul_nonpos_of_nonneg_of_nonpos (mul_pos hV hwp).le h2)
    exact ⟨he.le,fun _ => he⟩

theorem escape {a : Pair} {l : List ℕ} (h : Seed.Valid l)
    (pr : ∀ p ∈ l, a.q < p) {ρ : ℝ} (hρ : 0 < ρ) (hzero : H a 1 ρ = 0)
    (hpos : ∀ x : ℝ, 1055/100 ≤ x → x < ρ → 0 < H a 1 x)
    (hneg : ∀ x : ℝ, ρ < x → x ≤ 114/10 → H a 1 x < 0)
    (hne : l ≠ []) (hi : ρ * spread l ≤ 114/10)
    (hlo : 1055/100 ≤ floorDensity l.prod * (ρ * spread l))
    (hlt : floorDensity l.prod * (ρ * spread l) < ρ) (B : ℕ) : Reverses a l.prod B := by
  let : NeZero l.prod := ⟨h.ne⟩
  have hf (r : ℕ) (hr : r ∈ l.prod.primeFactors) : a.q < r := by
    rw [h.factors] at hr
    exact pr r (List.mem_toFinset.mp hr)
  have hn := (spread_negative hρ hzero hneg h le_rfl hi).2 (Or.inl hne)
  exact reverses a h.odd h.sq hf (hi.trans_lt (by norm_num)) (lt_of_lt_of_le (by norm_num) hlo)
    hn (hpos _ hlo hlt) B

end FareyProfile.Vary
#print axioms FareyProfile.Vary.spread_negative
#print axioms FareyProfile.Vary.escape
