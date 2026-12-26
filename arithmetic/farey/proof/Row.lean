import Signed

/-! A signed common-neighbor sum on actual primitive pairs. -/
noncomputable section
namespace FareyMoment
open scoped Fin.CommRing
open Matrix Finset
variable {n : ℕ} [NeZero n]

def innerRow (v w : Pair n) :=
  ∑ z : Vertex n, eps (det v z.val) * eps (det w z.val)

theorem inner_eq (v w : Vertex n) :
    innerRow v.val w.val = (signedA n * (signedA n)ᵀ) v w := by
  simp [Matrix.mul_apply,innerRow,signedA]

theorem rep_row (v w : Pair n) :
    innerRow (rep v) (rep w) = innerRow v w ∨ innerRow (rep v) (rep w) = -innerRow v w := by
  rcases normalize_sign v with h|h <;> rcases normalize_sign w with g|g <;>
    simp [h,g,innerRow,det_neg_left,eps_neg,sum_neg_distrib]

private theorem coords (v u w : Pair n) (h : det v u = 1) :
    move v u (det w u, det v w) = w := by
  apply Prod.ext <;> simp only [move,det] at *
  · linear_combination w.1*h
  · linear_combination w.2*h

private theorem line_left (v u : Pair n) (h : det v u = 1) (x : Fin n) :
    det v (move v u (x,1)) = 1 := by
  simpa [move,det] using move_det h (1,0) (x,1)

private def nb (v u : Pair n) (h : det v u = 1) (x : Fin n) : Vertex n :=
  ⟨rep (move v u (x,1)),rep_canon ⟨-v, by rw [det_neg_right,det_reverse v,neg_neg,line_left _ _ h]⟩⟩

private theorem nb_sign (v u : Pair n) (h : det v u = 1) (x : Fin n) :
    (nb v u h x).val = move v u (x,1) ∨ (nb v u h x).val = -move v u (x,1) :=
  normalize_sign _

private theorem nb_inj (hn : 2 < n) (v u : Pair n) (h : det v u = 1) :
    Function.Injective (nb v u h) := by
  intro x y hxy
  have he := congrArg Subtype.val hxy
  have bad (a b : Fin n) (eq : move v u (a,1) = -move v u (b,1)) : False := by
    have c := congrArg (det v) eq
    rw [det_neg_right,line_left v u h,line_left v u h] at c
    exact signs_differ hn c
  rcases nb_sign v u h x with hx|hx <;> rcases nb_sign v u h y with hy|hy <;> rw [hx,hy] at he
  · exact congrArg Prod.fst (move_inj h he)
  · exact (bad _ _ he).elim
  · exact (bad _ _ he.symm).elim
  · exact congrArg Prod.fst (move_inj h (neg_inj.mp he))

private theorem nb_range (v u : Pair n) (h : det v u = 1) (z : Vertex n)
    (hz : adjacent v z.val = true) : ∃ x, nb v u h x = z := by
  have lift (w : Pair n) (hw : det v w = 1) : ∃ x, move v u (x,1) = w :=
    ⟨det w u,by simpa only [hw] using coords v u w h⟩
  rw [adjacent_iff] at hz
  rcases hz with hz|hz
  · obtain ⟨x,hx⟩ := lift _ hz
    refine ⟨x,unique_sign _ _ ?_⟩
    simpa only [hx] using nb_sign v u h x
  · obtain ⟨x,hx⟩ := lift (-z.val) (by rw [det_neg_right,hz,neg_neg])
    refine ⟨x,unique_sign _ _ ?_⟩
    simpa only [hx,neg_neg] using (nb_sign v u h x).symm

theorem row_formula (hn : 2 < n) (v u w : Pair n) (h : det v u = 1) :
    innerRow v w = ∑ x : Fin n, eps (det w u - det v w * x) := by
  let f := fun z : Vertex n => eps (det v z.val) * eps (det w z.val)
  let s := univ.filter (fun z : Vertex n => adjacent v z.val = true)
  have sub : (∑ z ∈ s, f z) = innerRow v w := by
    apply sum_subset (filter_subset _ _)
    intro z hz hg
    simp only [mem_filter,hz,true_and,adjacent_iff,not_or] at hg
    simp [f,eps,hg.1,hg.2]
  rw [← sub]
  symm
  apply sum_bij (fun x _ => nb v u h x)
  · intro x _
    simp only [s,mem_filter,mem_univ,true_and,adjacent_iff]
    rcases nb_sign v u h x with hx|hx <;> simp [hx,det_neg_right,line_left _ _ h]
  · exact fun _ _ _ _ he => nb_inj hn _ _ h he
  · intro z hz
    obtain ⟨x,hx⟩ := nb_range _ _ h z (mem_filter.mp hz).2
    exact ⟨x,mem_univ _,hx⟩
  · intro x _
    have d : det w (move v u (x,1)) = det w u - det v w * x := by simp [move,det]; ring
    rcases nb_sign v u h x with hx|hx <;>
      simp [f,hx,det_neg_right,eps_neg,line_left _ _ h,eps_one hn,d]
    rw [← eps_neg,neg_sub]

theorem row_diag (hn : 2 < n) (v : Vertex n) :
    (signedA n * (signedA n)ᵀ) v v = (n:ℝ) := by
  obtain ⟨u,hu⟩ := ((canon_iff _).mp v.property).1
  have d : det v.val v.val = 0 := by unfold det; ring
  rw [← inner_eq,row_formula hn _ _ _ hu]
  simp [hu,d,eps_one hn]

private theorem cancel (a b : Fin n) (h : ∃ t, b*t=2) :
    ∑ x : Fin n, eps (a - b*x) = 0 := by
  obtain ⟨t,ht⟩ := h
  have e := Equiv.sum_comp (Equiv.addRight t) (fun x => if a-b*x = -1 then (1:ℝ) else 0)
  have k (x : Fin n) : a - b*(x+t) = -1 ↔ a-b*x = 1 := by
    rw [mul_add, ht, ← sub_sub,sub_eq_iff_eq_add, show -(1:Fin n)+2 = 1 by ring]
  simp only [Equiv.coe_addRight,k] at e
  simp only [eps,sum_sub_distrib,e,sub_self]


omit [NeZero n] in
private theorem four : ∀ a : Fin 4, a ≠ 0 → ∃ t, a*t = 2 := by decide

private theorem small_divisors (h : n.Prime ∨ n = 4) (x : Fin n) (hx : x ≠ 0) :
    ∃ t : Fin n, x*t = 2 := by
  rcases h with hp | rfl
  · have hh : Nat.gcd x.val n = 1 := Nat.coprime_comm.mp
      (hp.coprime_iff_not_dvd.mpr (Nat.not_dvd_of_pos_of_lt (Nat.pos_of_ne_zero (fun hz => hx (Fin.ext (by simpa using hz)))) x.isLt))
    have unit (a : ℕ) : IsUnit (a : Fin n) ↔ Nat.gcd a n = 1 := by
      cases n with
      | zero => exact (NeZero.ne 0 rfl).elim
      | succ n => exact ZMod.isUnit_iff_coprime a (n+1)
    have hu : IsUnit x := by simpa using (unit x.val).mpr hh
    obtain ⟨u,rfl⟩ := hu
    exact ⟨u⁻¹.val*2,by simp [← mul_assoc]⟩
  · exact four x hx

theorem row_good (hn : 2 < n) (good : n.Prime ∨ n = 4) :
    signedA n * (signedA n)ᵀ = (n:ℝ) • (1 : Matrix (Vertex n) (Vertex n) ℝ) := by
  ext v w
  rw [Matrix.smul_apply,Matrix.one_apply]
  by_cases e : v=w
  · subst w
    simp [row_diag hn]
  rw [ite_eq_right e,smul_zero]
  obtain ⟨u,hu⟩ := ((canon_iff _).mp v.property).1
  rw [← inner_eq,row_formula hn v.val u w.val hu]
  by_cases h : det v.val w.val = 0
  · have hc := coords _ _ w.val hu
    rw [h] at hc
    have p : det w.val u ≠ 1 := by
      intro a
      rw [a] at hc
      exact (Ne.symm e) (unique_sign w v (Or.inl (by simpa [move] using hc.symm)))
    have m : det w.val u ≠ -1 := by
      intro a
      rw [a] at hc
      exact (Ne.symm e) (unique_sign w v (Or.inr (by rw [← hc]; apply Prod.ext <;> simp [move])))
    simp [h,eps,p,m]
  · exact cancel _ _ (small_divisors good _ h)
end FareyMoment




#print axioms FareyMoment.row_formula
