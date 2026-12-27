import CapEdge
import Reduced

/-! The last multiplication by an existing prime either leaves the
reduced integer fixed, or forces it to exceed the preceding exponent
at that same prime. -/
noncomputable section
namespace FareyProfile

theorem tie_reduced {p n : ℕ} (hp : p.Prime) (hn : 0 < n) (ho : Odd n) (hd : p ∣ n)
    (ht : walk3 n = walk3 (p*n)) : reduced (p*n) = reduced n := by
  have hcap := (repeated_cap hp hn ho hd).2.mp ht
  have htq (q : ℕ) : truncExp (p*n) q = truncExp n q := by
    rw [truncExp,truncExp,repeated_floor hp hn hd,tie_offset hp hn ho hd ht q]
    by_cases he : q = p
    · subst q
      rw [repeated_exp hp hn,min_eq_right hcap,min_eq_right (by omega)]
    rw [Nat.factorization_mul hp.ne_zero hn.ne',Finsupp.add_apply,hp.factorization,
      Finsupp.single_eq_of_ne he,zero_add]
  have hm : p ∈ n.primeFactors := Nat.mem_primeFactors.mpr ⟨hp,hd,hn.ne'⟩
  simp only [reduced,Nat.primeFactors_mul hp.ne_zero hn.ne',hp.primeFactors,
    Finset.singleton_union,Finset.insert_eq_of_mem hm,htq]

theorem strict_reduced {p n : ℕ} (hp : p.Prime) (hn : 0 < n) (ho : Odd n) (hd : p ∣ n)
    (ht : walk3 n < walk3 (p*n)) : ¬ reduced (p*n) ∣ n := by
  have hcap := lt_of_not_ge (mt (repeated_cap hp hn ho hd).2.mpr ht.ne)
  have hs : capOffset (p*n) p = capOffset n p := by
    by_cases h : p = 3
    · simp [capOffset,h]
    exact offset_stable hp (Or.inl h) p
  have hl : n.factorization p < (reduced (p*n)).factorization p := by
    rw [reduced_factor,truncExp,repeated_floor hp hn hd,hs,repeated_exp hp hn]
    exact lt_min (Nat.lt_succ_self _) hcap
  intro h
  exact (not_le_of_gt hl) (((Nat.factorization_le_iff_dvd (reduced_pos _).ne' hn.ne').mpr h) p)

end FareyProfile
#print axioms FareyProfile.tie_reduced
#print axioms FareyProfile.strict_reduced
