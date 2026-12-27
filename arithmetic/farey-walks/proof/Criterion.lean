import Row

/-! A proper divisor larger than two gives a nonorthogonal pair of rows. -/
noncomputable section
namespace FareyMoment
open Matrix Finset
open scoped Fin.CommRing
variable {n : ℕ} [NeZero n]

omit [NeZero n] in
theorem proper_divisor (hn : 2 < n) (h : ¬(n.Prime ∨ n = 4)) :
    ∃ d, d ∣ n ∧ 2 < d ∧ d < n := by
  obtain ⟨a,b,ha,hb,hab⟩ := (Nat.not_prime_iff_exists_mul_eq hn.le).mp (fun hp => h (.inl hp))
  by_cases l : 2 < a
  · exact ⟨a,⟨b,hab.symm⟩,l,ha⟩
  by_cases r : 2 < b
  · exact ⟨b,⟨a,by rw [mul_comm b a,hab]⟩,r,hb⟩
  have ha' : a ≠ 1 := by rintro rfl; simp at hab; omega
  have hb' : b ≠ 1 := by rintro rfl; simp at hab; omega
  have a2 : a = 2 := by
    have : a ≠ 0 := by rintro rfl; simp at hab; omega
    omega
  have b2 : b = 2 := by
    have : b ≠ 0 := by rintro rfl; simp at hab; omega
    omega
  exact (h (.inr (by rw [← hab,a2,b2]))).elim

private theorem bad_determinant (hn : 2 < n) {d : ℕ} (hd : d ∣ n) (hd2 : 2 < d)
    (x : Fin n) : 1 - (d:Fin n)*x ≠ -1 := by
  intro he
  have e : (d:Fin n)*x = 2 := by linear_combination -he
  have h := congrArg Fin.val e
  rw [Fin.val_mul] at h
  have q : d ∣ ((d:Fin n).val*x.val)%n := (Nat.dvd_mod_iff hd).mpr
    (dvd_mul_of_dvd_left (by rw [Fin.val_natCast,Nat.dvd_mod_iff hd]) _)
  rw [h] at q
  have : d ∣ 2 := by simpa [Nat.mod_eq_of_lt hn] using q
  exact (Nat.not_dvd_of_pos_of_lt (by decide : 0<2) hd2) this

theorem row_bad (hn : 2 < n) (bad : ¬(n.Prime ∨ n = 4)) :
    signedA n * (signedA n)ᵀ ≠ (n:ℝ) • (1 : Matrix (Vertex n) (Vertex n) ℝ) := by
  intro eq
  obtain ⟨d,hd,hd2,hdn⟩ := proper_divisor hn bad
  let v : Pair n := (1,0)
  let w : Pair n := (1,d)
  let u : Pair n := (0,1)
  have h : det v u = 1 := by simp [det,v,u]
  have g : det w u = 1 := by simp [det,w,u]
  have f : det v w = d := by simp [det,v,w]
  have nz : (d : Fin n) ≠ 0 := by
    intro dd
    have e := congrArg Fin.val dd
    rw [Fin.val_natCast,Nat.mod_eq_of_lt hdn,Fin.val_zero] at e
    omega
  let a : Vertex n := ⟨rep v,rep_canon ⟨u,h⟩⟩
  let b : Vertex n := ⟨rep w,rep_canon ⟨u,g⟩⟩
  have ab : a ≠ b := by
    intro hab
    have k : rep v = rep w := congrArg Subtype.val hab
    have l := congrArg (det v) k
    have z : det v v = 0 := by unfold det; ring
    rcases normalize_sign v with hv|hv <;> rcases normalize_sign w with hw|hw <;>
      simp [hv,hw,det_neg_right,f,z,nz,Ne.symm nz] at l
  have positive : 0 < innerRow v w := by
    rw [row_formula hn v u w h,g,f]
    apply Finset.sum_pos'
    · intro i _
      simp only [eps,ite_eq_right (bad_determinant hn hd hd2 i),sub_zero]
      split <;> norm_num
    · exact ⟨0,mem_univ _,by simp [eps_one hn]⟩
  have t : innerRow (rep v) (rep w) = 0 := by
    change innerRow a.val b.val = 0
    rw [inner_eq,eq,Matrix.smul_apply,Matrix.one_apply,ite_eq_right ab,smul_zero]
  rcases rep_row v w with u|u <;> linarith

theorem signed_criterion (hn : 2 < n) :
    signedA n * (signedA n)ᵀ = (n:ℝ) • (1 : Matrix (Vertex n) (Vertex n) ℝ) ↔
      n.Prime ∨ n = 4 :=
  ⟨fun e => by_contra fun h => row_bad hn h e, row_good hn⟩

end FareyMoment
#print axioms FareyMoment.row_diag
#print axioms FareyMoment.signed_criterion
