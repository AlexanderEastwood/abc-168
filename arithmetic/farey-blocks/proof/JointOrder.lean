import EdgeReduction

/-! Joint saturation on every positive odd level. The divisor is
arbitrary among those retaining all primes, without bounds on their
number or their exponents. -/
noncomputable section
namespace FareyProfile

theorem same_support_order {d n : ℕ} (hn : 0 < n) (ho : Odd n) (hd : d ∣ n)
    (hs : d.primeFactors = n.primeFactors) :
    walk3 d ≤ walk3 n ∧ (walk3 d = walk3 n ↔ reduced n ∣ d) ∧
      (walk3 d = walk3 n → reduced n = reduced d) := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    by_cases he : d = n
    · subst n
      exact ⟨le_rfl,⟨fun _ => reduced_dvd hn,fun _ => rfl⟩,fun _ => rfl⟩
    obtain ⟨k,hk⟩ := hd
    have hk' : k ≠ 1 := fun h => he (by simpa [h] using hk.symm)
    obtain ⟨p,hp,hpk⟩ := Nat.exists_prime_and_dvd hk'
    obtain ⟨l,rfl⟩ := hpk
    let m := d*l
    have hr : n = p*m := hk.trans (mul_left_comm d p l)
    have hpn : p ∣ n := hr.symm ▸ dvd_mul_right p m
    have hm : 0 < m := Nat.pos_of_ne_zero fun h => by simp [hr,h] at hn
    have hlt : m < n := by
      rw [hr]
      simpa using (Nat.mul_lt_mul_of_pos_right hp.one_lt hm)
    have hdm : d ∣ m := dvd_mul_right _ _
    have hmn : m ∣ n := hr.symm ▸ dvd_mul_left m p
    have hsm : d.primeFactors = m.primeFactors :=
      Finset.Subset.antisymm (Nat.primeFactors_mono hdm hm.ne')
        (hs.symm ▸ Nat.primeFactors_mono hmn hn.ne')
    have hpd : p ∣ d := Nat.dvd_of_mem_primeFactors
      (hs.symm ▸ Nat.mem_primeFactors.mpr ⟨hp,hpn,hn.ne'⟩)
    have hpm := dvd_trans hpd hdm
    have hmo := ho.of_dvd_nat hmn
    obtain ⟨hle,heq,hi⟩ := ih m hlt hm hmo hdm hsm
    rw [hr]
    have hlast := (repeated_cap hp hm hmo hpm).1
    refine ⟨hle.trans hlast,?_⟩
    rcases hlast.eq_or_lt with ht | ht
    · rw [tie_reduced hp hm hmo hpm ht,← ht]
      exact ⟨heq,hi⟩
    have hne := (hle.trans_lt ht).ne
    have hnd : ¬ reduced (p*m) ∣ d :=
      fun h => strict_reduced hp hm hmo hpm ht (dvd_trans h hdm)
    exact ⟨iff_of_false hne hnd,fun h => (hne h).elim⟩

theorem same_support_test {d n : ℕ} [NeZero d] [NeZero n] (ho : Odd n) (hd : d ∣ n)
    (hs : d.primeFactors = n.primeFactors) :
    distance d 3 = distance n 3 ↔ reduced n ∣ d := by
  simpa only [walk3_eq] using (same_support_order (NeZero.pos n) ho hd hs).2.1

theorem same_support_reduced {n : ℕ} (hn : 0 < n) (ho : Odd n) :
    walk3 (reduced n) = walk3 n ∧ reduced (reduced n) = reduced n := by
  have hh := (same_support_order hn ho (reduced_dvd hn) (reduced_support n)).2
  have he := hh.1.mpr (dvd_refl _)
  exact ⟨he,(hh.2 he).symm⟩

end FareyProfile
#print axioms FareyProfile.same_support_order
#print axioms FareyProfile.same_support_test
#print axioms FareyProfile.same_support_reduced
