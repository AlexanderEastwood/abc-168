import CapEdge
import FreshFive

/-! The three-step distance is monotone on the positive odd divisibility
order. A new factor at least five always forces a strict increase.
At modulus one the walk is stationary on its unique vertex. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Finset

theorem walk3_one : walk3 1 = 0 := by
  let : Unique (Vertex 1) :=
    ⟨⟨base 1⟩, fun _ => Subtype.ext (Subsingleton.elim _ _)⟩
  have hA : step 1 = 1 := by
    ext x y
    have hadj : adjacent x.val y.val = true := by
      rw [Subsingleton.elim x (base 1),Subsingleton.elim y (base 1)]
      decide
    rw [Subsingleton.elim x y] at hadj ⊢
    simp [step,realA,hadj]
  rw [walk3_eq,distance,hA,one_pow,tv,Fintype.card_unique,Fintype.sum_unique]
  simp [Matrix.one_apply, Subsingleton.elim (base 1) (default : Vertex 1)]

theorem walk3_prime_pos {p : ℕ} (hp : p.Prime) (ho : 2 < p) : 0 < walk3 p := by
  let : NeZero p := ⟨hp.ne_zero⟩
  have hm : matched p (1-(1/(p:ℝ))^2) := by
    simpa only [pow_one] using matched_flat hp (show 0 < 1 by decide)
  obtain ⟨u,hu,hu'⟩ := hm
  have hw : 0 < uniformWeight p := by
    have : Nonempty (Primitive p) := ⟨u⟩
    unfold uniformWeight
    positivity
  have h : pairAvg p (fun x y => min 2 (x+y)) < ∑ _ : Primitive p, uniformWeight p * 2 := by
    unfold pairAvg
    refine sum_lt_sum (fun _ _ => mul_le_mul_of_nonneg_left (min_le_left _ _) hw.le)
      ⟨u,mem_univ _,mul_lt_mul_of_pos_left ?_ hw⟩
    rw [hu,hu']
    exact lt_of_le_of_lt (min_le_right _ _) (by linarith [show 0 < (1/(p:ℝ))^2 by positivity])
  rw [pairAvg_overlap ho, ← sum_mul,stat_sum] at h
  rw [walk3_eq]
  linarith only [h]

theorem fresh_order {p n : ℕ} (hp : p.Prime) (ho : 2 < p) (hn : 0 < n)
    (hodd : Odd n) (hc : p.Coprime n) :
    walk3 n ≤ walk3 (p*n) ∧ (5 ≤ p ∨ n = 1 → walk3 n < walk3 (p*n)) := by
  by_cases h : n = 1
  · subst n
    rw [mul_one,walk3_one]
    exact ⟨(walk3_prime_pos hp ho).le,fun _ => walk3_prime_pos hp ho⟩
  have h2 : 2 < n := by
    obtain ⟨k,hk⟩ := hodd
    omega
  let : NeZero p := ⟨hp.ne_zero⟩
  let : NeZero n := ⟨hn.ne'⟩
  rw [walk3_eq,walk3_eq]
  exact ⟨fresh_mono hp ho hc h2, fun h5 => fresh_five hp (h5.resolve_right h) hc h2 hodd⟩

theorem divisor_order {d n : ℕ} (hn : 0 < n) (ho : Odd n) (hd : d ∣ n) :
    walk3 d ≤ walk3 n := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    obtain ⟨k,hk⟩ := hd
    by_cases h1 : k = 1
    · simp [hk,h1]
    obtain ⟨p,hp,l,hl⟩ := Nat.exists_prime_and_dvd h1
    have he : n = p*(d*l) := by rw [hk,hl]; ring
    rw [he] at hn ho ⊢
    have hm : 0 < d*l := (Nat.mul_pos_iff_of_pos_left hp.pos).mp hn
    have hmn : d*l < n := by
      rw [he]
      simpa using Nat.mul_lt_mul_of_pos_right hp.one_lt hm
    obtain ⟨hpo,hmo⟩ := Nat.odd_mul.mp ho
    refine (ih (d*l) hmn hm hmo (dvd_mul_right _ _)).trans ?_
    by_cases hd : p ∣ d*l
    · exact (repeated_cap hp hm hmo hd).1
    have hp' : 2 < p := by
      have := hp.two_le
      rw [Nat.odd_iff] at hpo
      omega
    exact (fresh_order hp hp' hm hmo (hp.coprime_iff_not_dvd.mpr hd)).1

theorem missing_strict {p d n : ℕ} (hn : 0 < n) (ho : Odd n) (hd : d ∣ n)
    (hp : p.Prime) (h5 : 5 ≤ p) (hpn : p ∣ n) (hpd : ¬ p ∣ d) :
    walk3 d < walk3 n := by
  have hc := hp.coprime_iff_not_dvd.mpr hpd
  have h := fresh_order hp (by omega) (Nat.pos_of_dvd_of_pos hd hn) (ho.of_dvd_nat hd) hc
  exact (h.2 (Or.inl h5)).trans_le (divisor_order hn ho (hc.mul_dvd_of_dvd_of_dvd hpn hd))

end FareyProfile
#print axioms FareyProfile.walk3_one
#print axioms FareyProfile.walk3_prime_pos
#print axioms FareyProfile.fresh_order
#print axioms FareyProfile.divisor_order
#print axioms FareyProfile.missing_strict
