import Mathlib

/-!
Arbitrary finite tails crossing a prescribed small multiplicative threshold.
The prime interval hypothesis is an explicit parameter. A postponement
raises the real threshold from r to more than 8r/5, leaving room for a
final prime above the last chosen prime and below the new threshold.
-/
noncomputable section
namespace FareyProfile
open Finset

def tailDelta (x : ℝ) : ℝ := 1 / (x^2 - 2*x - 1)

private theorem td_denom {x : ℝ} (hx : 10000000 ≤ x) : 0 < x^2-2*x-1 := by
  nlinarith

private theorem td_pos {x : ℝ} (hx : 10000000 ≤ x) : 0 < tailDelta x :=
  one_div_pos.mpr (td_denom hx)

private theorem td_strict {x y : ℝ} (hx : 10000000 ≤ x) (hxy : x < y) :
    tailDelta y < tailDelta x := by
  apply one_div_lt_one_div_of_lt (td_denom hx)
  nlinarith [mul_pos (sub_pos.mpr hxy) (show 0 < x+y-2 by linarith)]

private theorem td_root {x u : ℝ} (hx : 10000000 ≤ x) (hu : 0 < u)
    (hlt : u < tailDelta x) : ∃ r : ℝ, x < r ∧ tailDelta r = u := by
  let r := 1 + Real.sqrt (2+1/u)
  have hden : r^2-2*r-1 = 1/u := by
    unfold r
    linarith [Real.sq_sqrt (show 0 ≤ 2+1/u by positivity)]
  have he : tailDelta r = u := by rw [tailDelta,hden,one_div_one_div]
  refine ⟨r,?_,he⟩
  by_contra! h
  have hr : 1 ≤ r := by unfold r; linarith [Real.sqrt_nonneg (2+1/u)]
  have hs : r^2-2*r-1 ≤ x^2-2*x-1 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ x+r-2 by linarith)]
  have hpos : 0 < r^2-2*r-1 := hden.symm ▸ one_div_pos.mpr hu
  exact hlt.not_ge ((one_div_le_one_div_of_le hpos hs).trans_eq he)

private theorem td_next {r q : ℝ} (hr : 10000000 ≤ r) (hlo : r < q)
    (hhi : q ≤ 5*r/4) :
    ∃ s : ℝ, 8*r/5 < s ∧ (1+tailDelta q)*(1+tailDelta s) = 1+tailDelta r := by
  have ha : 10000000 ≤ 5*r/4 := by linarith
  have hb : 10000000 ≤ 8*r/5 := by linarith
  have h₁ : 63/100 * tailDelta r < tailDelta (5*r/4) := by
    rw [tailDelta,tailDelta,mul_one_div,div_lt_div_iff₀ (td_denom hr) (td_denom ha)]
    nlinarith
  have h₂ : 37/100 * tailDelta r < tailDelta (8*r/5) := by
    rw [tailDelta,tailDelta,mul_one_div,div_lt_div_iff₀ (td_denom hr) (td_denom hb)]
    nlinarith
  have hq := td_pos (hr.trans hlo.le)
  have hm : tailDelta (5*r/4) ≤ tailDelta q := by
    rcases hhi.eq_or_lt with he|hlt
    · rw [he]
    · exact (td_strict (hr.trans hlo.le) hlt).le
  have hpos := sub_pos.mpr (td_strict hr hlo)
  have hu := add_pos zero_lt_one hq
  have hlt : (tailDelta r-tailDelta q)/(1+tailDelta q) < tailDelta (8*r/5) := by
    refine (div_le_self hpos.le (by linarith only [hq])).trans_lt ?_
    linarith only [h₁,h₂,hm]
  obtain ⟨s,hs,he⟩ := td_root hb (div_pos hpos hu) hlt
  refine ⟨s,hs,?_⟩
  rw [he,mul_add,mul_one,mul_div_cancel₀ _ hu.ne']
  ring

private theorem td_sum {r q s t : ℝ} (ht : 10000000 ≤ t) (hr : 5*t/4 < r)
    (hq : r < q) (hs : 8*r/5 < s) :
    1/q + (1/q + 3/s) < 1/t + 3/r := by
  have ht' : 0 < t := by linarith
  have htr : t < r := by linarith
  have hr' := ht'.trans htr
  have h₁ := one_div_lt_one_div_of_lt hr' hq
  have h₂ := one_div_lt_one_div_of_lt ht' htr
  have h₃ : 1/s < 5/8*(1/r) := by
    rw [show 5/8*(1/r) = 1/(8*r/5) by ring]
    exact one_div_lt_one_div_of_lt (by positivity) hs
  rw [show 3/s = 3*(1/s) by ring,show 3/r = 3*(1/r) by ring]
  linarith only [h₁,h₂,h₃,one_div_pos.mpr hr']

private theorem td_erase {q : ℕ} {S : Finset ℕ} {u : ℝ}
    (hq : 10000000 ≤ (q:ℝ)) (hs : S.Nonempty) (hf : ∀ p ∈ S, (q:ℝ) < p)
    (hd : ∀ p ∈ S, (∏ a ∈ S.erase p, (1+tailDelta a)) < 1+u) :
    ∀ p ∈ insert q S, (∏ a ∈ (insert q S).erase p, (1+tailDelta a)) <
      (1+tailDelta q)*(1+u) := by
  have hnot : q ∉ S := fun h => (hf q h).false
  have hpos := add_pos zero_lt_one (td_pos hq)
  intro p hp
  rcases mem_insert.mp hp with rfl|h
  · rw [erase_insert hnot]
    obtain ⟨a,ha⟩ := hs
    rw [← mul_prod_erase S (fun b => 1+tailDelta b) ha]
    have hle := add_lt_add_right (td_strict hq (hf a ha)) 1
    have hnn : 0 < ∏ b ∈ S.erase a, (1+tailDelta b) :=
      prod_pos fun b hb => add_pos zero_lt_one
        (td_pos (hq.trans (hf b (mem_of_mem_erase hb)).le))
    exact (mul_lt_mul_of_pos_right hle hnn).trans (mul_lt_mul_of_pos_left (hd a ha) hpos)
  · have hne : q ≠ p := fun he => hnot (he.symm ▸ h)
    rw [erase_insert_of_ne hne,prod_insert (notMem_mono (erase_subset p S) hnot)]
    exact mul_lt_mul_of_pos_left (hd p h) hpos

private theorem td_build_aux
    (supply : ∀ x : ℝ, 10000000 ≤ x →
      ∃ p : ℕ, p.Prime ∧ x < (p:ℝ) ∧ (p:ℝ) ≤ 5*x/4)
    (k : ℕ) (hk : 1 ≤ k) {t r : ℝ} (ht : 10000000 ≤ t) (hr : 5*t/4 < r) :
    ∃ Q : Finset ℕ, Q.card = k ∧ (∀ q ∈ Q, q.Prime ∧ t < (q:ℝ)) ∧
      (∑ q ∈ Q, 1/(q:ℝ)) < 1/t + 3/r ∧
      1+tailDelta r < (∏ q ∈ Q, (1+tailDelta q)) ∧
      ∀ q ∈ Q, (∏ p ∈ Q.erase q, (1+tailDelta p)) < 1+tailDelta r := by
  induction k generalizing t r with
  | zero => omega
  | succ k ih =>
    have ht' : 0 < t := by linarith
    have htr : t < r := by linarith
    have hr' := ht.trans htr.le
    have hr0 := ht'.trans htr
    by_cases hk0 : k = 0
    · subst k
      obtain ⟨p,hp,hpl,hpu⟩ := supply t ht
      refine ⟨{p},card_singleton p,?_,?_,?_,?_⟩
      · simpa only [mem_singleton,forall_eq] using And.intro hp hpl
      · rw [sum_singleton]
        exact (one_div_lt_one_div_of_lt ht' hpl).trans (lt_add_of_pos_right _ (by positivity))
      · rw [prod_singleton]
        exact add_lt_add_right (td_strict (ht.trans hpl.le) (hpu.trans_lt hr)) _
      · intro q hq
        rw [mem_singleton] at hq
        subst q
        rw [erase_singleton,prod_empty]
        exact lt_add_of_pos_right _ (td_pos hr')
    obtain ⟨q,hq,hql,hqu⟩ := supply r hr'
    obtain ⟨s,hs,he⟩ := td_next hr' hql hqu
    have hqs : 5*(q:ℝ)/4 < s := by linarith
    have hq' := hr'.trans hql.le
    obtain ⟨S,hc,hf,hb,hy,hd⟩ := ih (by omega) hq' hqs
    have hnot : q ∉ S := fun h => (hf q h).2.false
    refine ⟨insert q S,by rw [card_insert_of_notMem hnot,hc],?_,?_,?_,?_⟩
    · intro p hp
      rcases mem_insert.mp hp with rfl|h
      · exact ⟨hq,htr.trans hql⟩
      · exact ⟨(hf p h).1,(htr.trans hql).trans (hf p h).2⟩
    · rw [sum_insert hnot]
      exact (add_lt_add_right hb _).trans (td_sum ht hr hql hs)
    · rw [prod_insert hnot,← he]
      exact mul_lt_mul_of_pos_left hy (add_pos zero_lt_one (td_pos hq'))
    · rw [← he]
      exact td_erase hq' (card_pos.mp (by omega)) (fun p h => (hf p h).2) hd

theorem tail_build
    (supply : ∀ x : ℝ, 10000000 ≤ x →
      ∃ p : ℕ, p.Prime ∧ x < (p:ℝ) ∧ (p:ℝ) ≤ 5*x/4)
    {ρ : ℝ} (hl : tailDelta 53000000 < ρ) (hu : ρ < tailDelta 52000000)
    (k : ℕ) (hk : 1 ≤ k) :
    ∃ Q : Finset ℕ, Q.card = k ∧ (∀ q ∈ Q, q.Prime ∧ 10000000 < q) ∧
      (∑ q ∈ Q, 1/(q:ℝ)) < 1/5000000 ∧ 1+ρ < (∏ q ∈ Q, (1+tailDelta q)) ∧
      ∀ q ∈ Q, (∏ p ∈ Q.erase q, (1+tailDelta p)) < 1+ρ := by
  have hρ := (td_pos (by norm_num : (10000000:ℝ) ≤ 53000000)).trans hl
  obtain ⟨r,hr,he⟩ := td_root (by norm_num) hρ hu
  obtain ⟨Q,hc,hp,hs,hy,hd⟩ :=
    td_build_aux supply k hk le_rfl (show 5*(10000000:ℝ)/4 < r by linarith)
  rw [he] at hy hd
  refine ⟨Q,hc,fun q h => ⟨(hp q h).1,?_⟩,hs.trans ?_,hy,hd⟩
  · exact_mod_cast (hp q h).2
  · have h : (3:ℝ)/r < 3/52000000 :=
      div_lt_div_of_pos_left (by norm_num) (by norm_num) hr
    linarith only [h]

end FareyProfile
#print axioms FareyProfile.tail_build
