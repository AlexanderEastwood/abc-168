import GapBase
import GapKinds
import GapSmall

/-! Excluding the five small forbidden divisors gives the possible starts
    of a sorted prime list and guarantees reversals through size two. -/
namespace FareyProfile.Seed

private def Covers (a : ℕ) (bs : List ℕ) : Prop :=
  ∀ ps : List ℕ, Valid ps → ps.Pairwise (· < ·) → ps.length ≤ bs.length →
    (∀ p ∈ ps, a ≤ p) → BoundedBy bs ps

private theorem covers_nil (a : ℕ) : Covers a [] := by
  rintro (_ | ⟨p,ps⟩) _ _ h _
  · exact .nil _
  · simp at h

private theorem covers_cons {a b : ℕ} {bs : List ℕ}
    (gap : ∀ p : ℕ, p.Prime → a ≤ p → b ≤ p)
    (tail : Covers (b+1) bs) : Covers a (b::bs) := by
  rintro (_ | ⟨p,ps⟩) hv ho hn hm
  · exact .nil _
  have hb := gap p (hv.pr p List.mem_cons_self).1 (hm p List.mem_cons_self)
  obtain ⟨hl,hs⟩ := List.pairwise_cons.mp ho
  refine .cons hb (tail ps hv.tail hs (by simpa using hn) ?_)
  intro q hq
  exact Nat.succ_le_of_lt (hb.trans_lt (hl q hq))

private theorem high_pattern : Covers 37 [37,41,43,47] := by
  refine covers_cons (fun _ _ h => h) (covers_cons ?_ (covers_cons ?_
      (covers_cons ?_ (covers_nil _))))
  all_goals
    intro p hp hl
    by_contra! h
    norm_num at hl
    interval_cases p <;> norm_num at hp

private theorem low_pattern : Covers 20 [23,29,31,37,41] := by
  refine covers_cons ?_ (covers_cons ?_ (covers_cons ?_
      (covers_cons ?_ (covers_cons ?_ (covers_nil _)))))
  all_goals
    intro p hp hl
    by_contra! h
    norm_num at hl
    interval_cases p <;> norm_num at hp

private theorem start_of_free {R p q : ℕ} (hf : Free R) (hdiv : p*q ∣ R)
    (pr : p.Prime) (qr : q.Prime) (pl : 11 < p) (hpq : p < q) :
    19 ≤ p ∧ (p = 19 → 37 ≤ q) := by
  obtain ⟨h13,h17,h23,h29,h31⟩ := hf
  have pd := dvd_trans (dvd_mul_right p q) hdiv
  have n13 : p ≠ 13 := fun he => h13 (he ▸ pd)
  have n17 : p ≠ 17 := fun he => h17 (he ▸ pd)
  constructor
  · by_contra! h
    interval_cases p <;> first | omega | norm_num at pr
  intro e
  subst p
  by_contra! h
  have hq : q = 23 ∨ q = 29 ∨ q = 31 := by
    interval_cases q <;> first | omega | norm_num at qr
  rcases hq with rfl | rfl | rfl
  · exact h23 hdiv
  · exact h29 hdiv
  · exact h31 hdiv

theorem free_of_proper {R : ℕ} (hc : 3 ≤ R.primeFactors.card)
    (hd : ∀ D : ℕ, 1 < D → D ∣ R → D ≠ R → Free D) : Free R := by
  have tiny {D : ℕ} (dv : D ∣ R) (hl : 1 < D) (hc' : D.primeFactors.card ≤ 2) : Free D := by
    apply hd D hl dv
    rintro rfl
    omega
  have one {p : ℕ} (h : p.Prime) : p.primeFactors.card ≤ 2 := by
    rw [h.primeFactors]
    simp
  have two {q : ℕ} (h : q.Prime) (hne : 19 ≠ q) : (19*q).primeFactors.card ≤ 2 := by
    have h19 : Nat.Prime 19 := by decide
    rw [Nat.primeFactors_mul h19.ne_zero h.ne_zero, h19.primeFactors, h.primeFactors,
      Finset.singleton_union, Finset.card_pair hne]
  refine ⟨fun h => ?_,fun h => ?_,fun h => ?_,fun h => ?_,fun h => ?_⟩
  · exact (tiny h (by decide) (one (by decide))).1 dvd_rfl
  · exact (tiny h (by decide) (one (by decide))).2.1 dvd_rfl
  · exact (tiny h (by decide) (two (by decide) (by decide))).2.2.1 dvd_rfl
  · exact (tiny h (by decide) (two (by decide) (by decide))).2.2.2.1 dvd_rfl
  · exact (tiny h (by decide) (two (by decide) (by decide))).2.2.2.2 dvd_rfl

theorem size1_free {R : ℕ} (hr : 1 < R) (hs : Squarefree R)
    (hp : ∀ p ∈ R.primeFactors, 11 < p) (hc : R.primeFactors.card = 1)
    (hf : Free R) (B : ℕ) : blockReversal R B := by
  by_contra hn
  have prime : R.Prime := by
    obtain ⟨p,he⟩ := Finset.card_eq_one.mp hc
    have h := Nat.prod_primeFactors_of_squarefree hs
    rw [he,Finset.prod_singleton] at h
    exact Nat.prime_of_mem_primeFactors (show R ∈ R.primeFactors by rw [he,h]; simp)
  have hm : MinimalAt R B := by
    refine ⟨hr,hs,hp,hn,?_⟩
    intro D hD hd hne
    rcases (Nat.dvd_prime prime).mp hd with h | h <;> omega
  rcases (minimal_at_one hc).mp hm with rfl | rfl
  · exact hf.1 dvd_rfl
  · exact hf.2.1 dvd_rfl

theorem size2_free {R : ℕ} (hr : 1 < R) (hs : Squarefree R)
    (hp : ∀ p ∈ R.primeFactors, 11 < p) (hc : R.primeFactors.card = 2)
    (hf : Free R) (B : ℕ) : blockReversal R B := by
  obtain ⟨p,q,hne,hfactors⟩ := Finset.card_eq_two.mp hc
  have pr := Nat.prime_of_mem_primeFactors (show p ∈ R.primeFactors by rw [hfactors]; simp)
  have qr := Nat.prime_of_mem_primeFactors (show q ∈ R.primeFactors by rw [hfactors]; simp)
  have he := Nat.prod_primeFactors_of_squarefree hs
  rw [hfactors,Finset.prod_insert (by simpa using hne),Finset.prod_singleton] at he
  have pair {a b : ℕ} (ha : a.Prime) (hb : b.Prime) (hlt : a < b) (heq : a*b = R) :
      blockReversal R B := by
    have haR : a ∣ R := heq ▸ dvd_mul_right a b
    have low := hp a (Nat.mem_primeFactors.mpr ⟨ha,haR,by omega⟩)
    have hcond := start_of_free hf (dvd_of_eq heq) ha hb low hlt
    rw [← heq]
    exact (pair_reversal_iff ha hb low hlt B).mpr hcond
  rcases lt_or_gt_of_ne hne with h | h
  · exact pair pr qr h he
  · exact pair qr pr h ((Nat.mul_comm q p).trans he)

theorem sorted_cases {R : ℕ} (hr : 1 < R) (hs : Squarefree R)
    (hp : ∀ p ∈ R.primeFactors, 11 < p)
    (hc : 3 ≤ R.primeFactors.card) (hu : R.primeFactors.card ≤ 5)
    (hf : Free R) :
    ∃ l : List ℕ, Valid l ∧ l.prod = R ∧
      ((∃ ps, l = 19::ps ∧ BoundedBy [37,41,43,47] ps) ∨
        BoundedBy [23,29,31,37,41] l) := by
  let l := R.primeFactors.sort (· ≤ ·)
  have hv : Valid l := by
    refine ⟨Finset.sort_nodup _ _, fun p h => ?_⟩
    have hm := (Finset.mem_sort (· ≤ ·)).mp h
    exact ⟨Nat.prime_of_mem_primeFactors hm, hp p hm⟩
  have he : l.prod = R := by
    have e := List.prod_toFinset (fun p : ℕ => p) hv.nd
    simpa [l, Finset.sort_toFinset, Nat.prod_primeFactors_of_squarefree hs] using e.symm
  have ho : l.Pairwise (· < ·) := R.primeFactors.sortedLT_sort.pairwise
  have hn : l.length = R.primeFactors.card := Finset.length_sort _
  refine ⟨l,hv,he,?_⟩
  clear_value l
  match l with
  | [] => simp at he; omega
  | [_] => simp at hn; omega
  | p::q::ps =>
    have hqp := List.pairwise_cons.mp ho
    have hpq : p < q := hqp.1 q List.mem_cons_self
    obtain ⟨pr,pl⟩ := hv.pr p List.mem_cons_self
    obtain ⟨qr,ql⟩ := hv.tail.pr q List.mem_cons_self
    have hdiv : p*q ∣ R := by
      rw [← he, List.prod_cons, List.prod_cons, ← Nat.mul_assoc]
      exact dvd_mul_right _ _
    obtain ⟨plow,h19⟩ := start_of_free hf hdiv pr qr pl hpq
    by_cases h : p = 19
    · refine Or.inl ⟨q::ps, by rw [h], high_pattern _ hv.tail hqp.2 ?_ ?_⟩
      · simp only [List.length_cons, List.length_nil] at hn ⊢
        omega
      intro s hm
      rcases List.mem_cons.mp hm with rfl | hm'
      · exact h19 h
      · exact (h19 h).trans (List.pairwise_cons.mp hqp.2 |>.1 s hm').le
    · refine Or.inr (low_pattern _ hv ho ?_ ?_)
      · simp only [List.length_cons, List.length_nil] at hn ⊢
        omega
      intro s hm
      rcases List.mem_cons.mp hm with rfl | hm'
      · omega
      · exact (show 20 ≤ p by omega).trans (hqp.1 s hm').le

end FareyProfile.Seed

#print axioms FareyProfile.Seed.free_of_proper
#print axioms FareyProfile.Seed.size1_free
#print axioms FareyProfile.Seed.size2_free
#print axioms FareyProfile.Seed.sorted_cases
