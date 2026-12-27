import Reduced
import CapEdge

/-!
Adding a new factor 3 can increase offsets at the other primes.
The loss of a factor 16/27 in the density more than compensates at
every positive exponent. Once present, 9 survives every truncation.
-/
noncomputable section
namespace FareyProfile

theorem cap_three_le {N : ℕ} (hn : 0 < N) (hc : Nat.Coprime 3 N) (q : ℕ) :
    firstCap (floorDensity N) (capOffset N q) ≤
      firstCap (floorDensity (3*N)) (capOffset (3*N) q) := by
  let E := firstCap (floorDensity (3*N)) (capOffset (3*N) q)
  have he : 0 < E := firstCap_pos _ _
  have he1 : (1:ℝ) ≤ E := by exact_mod_cast he
  have h0 : 2 ≤ capOffset N q := by
    unfold capOffset
    split
    · exact le_rfl
    exact (offset_bounds N).1
  have h1 : capOffset (3*N) q ≤ 7/2 := by
    unfold capOffset
    split
    · norm_num
    exact (offset_bounds _).2
  have hf : floorDensity (3*N) = 16/27 * floorDensity N := by
    have h := floorDensity_mul Nat.prime_three (show 0 < 1 by decide) hn hc
    norm_num [baseWeight] at h
    exact h
  have ht : 2 ≤ ((E:ℝ)+capOffset (3*N) q) * floorDensity (3*N) :=
    (firstCap_le (floor_bounds _).1 he).mp le_rfl
  rw [hf,← mul_assoc] at ht
  apply (firstCap_le (floor_bounds N).1 he).mpr
  exact ht.trans (mul_le_mul_of_nonneg_right (by linarith only [he1,h0,h1])
    (floor_bounds N).1.le)

theorem reduced_three {N : ℕ} (hn : 0 < N) (hc : Nat.Coprime 3 N) :
    reduced N ∣ reduced (3*N) := by
  apply (Nat.factorization_le_iff_dvd (reduced_pos N).ne' (reduced_pos (3*N)).ne').mp
  intro q
  rw [reduced_factor,reduced_factor,truncExp,truncExp]
  refine min_le_min ?_ (cap_three_le hn hc q)
  rw [Nat.factorization_mul (by decide) hn.ne',Finsupp.add_apply]
  exact Nat.le_add_left _ _

theorem nine_kept {n : ℕ} (hn : 0 < n) (h : 9 ∣ n) : 9 ∣ reduced n := by
  have h3 : 3 ∣ n := dvd_trans (by decide : 3 ∣ 9) h
  have he : 1 < firstCap (floorDensity n) (capOffset n 3) := by
    rw [lt_firstCap (floor_bounds _).1 (by decide)]
    norm_num [capOffset]
    exact three_small hn h3
  apply (Nat.prime_three.pow_dvd_iff_le_factorization (k := 2) (reduced_pos n).ne').mpr
  rw [reduced_factor,truncExp]
  exact le_min ((Nat.prime_three.pow_dvd_iff_le_factorization (k := 2) hn.ne').mp h) he

end FareyProfile
#print axioms FareyProfile.cap_three_le
#print axioms FareyProfile.reduced_three
#print axioms FareyProfile.nine_kept
