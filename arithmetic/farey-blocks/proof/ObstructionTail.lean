import StrictWindows
import SparseOrder
import ObstructionKernel

/-!
The presence of 13 or 17 with any positive exponent forces the
strictly positive swap sign throughout the window (19/2,12].
-/
noncomputable section
namespace FareyProfile

theorem sign_obstruction {T : ℕ} {p : ℕ} (hT : 0 < T) (ho : Odd T)
    (ht : ∀ q ∈ T.primeFactors, 11 < q) (hp : p = 13 ∨ p = 17) (hd : p ∣ T)
    (hl : 19/2 < swapScore T) (hu : swapScore T ≤ 12) : 0 < swapGap T := by
  have hprime : p.Prime := by rcases hp with rfl|rfl <;> decide
  have h5 : 5 ≤ p := by omega
  obtain ⟨e,m,hnd,rfl⟩ := Nat.exists_eq_pow_mul_and_not_dvd hT.ne' p hprime.ne_one
  have he : 0 < e := Nat.pos_of_ne_zero fun hz => hnd (by simpa [hz] using hd)
  have hmdiv : m ∣ p^e*m := dvd_mul_left _ _
  have hm := Nat.pos_of_dvd_of_pos hmdiv hT
  have hom := ho.of_dvd_nat hmdiv
  have hc := (hprime.coprime_iff_not_dvd.mpr hnd).pow_left e
  have hq (q : ℕ) (hq : q ∈ m.primeFactors) : 5 ≤ q := by
    have := ht q (Nat.primeFactors_mono hmdiv hT.ne' hq)
    omega
  let : NeZero p := ⟨hprime.ne_zero⟩
  let : NeZero m := ⟨hm.ne'⟩
  rw [swapGap,swap_difference ho ht hu]
  refine mul_pos (gap_factor _).1 ?_
  change 0 < signAvg (p^e*m) (swapKernel (swapScore (p^e*m)))
  rw [sign_sparse hprime h5 he hom hc _ (kernel_zero hu)]
  refine sign_strict hom hq (foldPrime p _) (fold_no_marks h5 (kernel_zero hu)) ?_ ?_
  · intro t ht'
    rw [foldPrime,kernel_diag,kernel_diag]
    exact swap_obstruction hp ht' hu
  · rw [foldPrime,kernel_diag,kernel_diag]
    exact swap_obstruction_strict hp le_rfl hu (by simpa using hl)

end FareyProfile
#print axioms FareyProfile.sign_obstruction
