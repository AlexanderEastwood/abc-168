import FareyTrace

/-!
The fourth trace of the determinant graph. Every vertex is an actual
canonical representative. A unimodular change of basis, followed by
normalizing the sign, gives an adjacency-preserving permutation taking
the first basis vector to any prescribed vertex.
-/

namespace FareyMoment
open scoped Fin.CommRing
variable {n : ℕ} [NeZero n]

def det (v w : Pair n) : Fin n := v.1*w.2 - v.2*w.1
def Unimod (v : Pair n) : Prop := ∃ w, det v w = 1
abbrev Vertex (n : ℕ) [NeZero n] := {v : Pair n // canon v = true}

private theorem unit_gcd (a : ℕ) :
    IsUnit (a : Fin n) ↔ Nat.gcd a n = 1 := by
  cases n with
  | zero => exact (NeZero.ne 0 rfl).elim
  | succ n => exact ZMod.isUnit_iff_coprime a (n+1)

/-- The integer primitivity test is precisely the existence of a second
column of determinant one. -/
theorem unimod_iff (v : Pair n) :
    Unimod v ↔ Nat.gcd (Nat.gcd v.1.val v.2.val) n = 1 := by
  let g := Nat.gcd v.1.val v.2.val
  rw [← unit_gcd]
  constructor
  · rintro ⟨w,hw⟩
    obtain ⟨i,hi⟩ := Nat.gcd_dvd_left v.1.val v.2.val
    obtain ⟨j,hj⟩ := Nat.gcd_dvd_right v.1.val v.2.val
    have a : v.1=(g:Fin n)*i := by rw [← Nat.cast_mul, ← hi, Fin.cast_val_eq_self]
    have b : v.2=(g:Fin n)*j := by rw [← Nat.cast_mul, ← hj, Fin.cast_val_eq_self]
    apply IsUnit.of_mul_eq_one ((i:Fin n)*w.2 - (j:Fin n)*w.1)
    rw [mul_sub,← mul_assoc,← mul_assoc,← a,← b]
    exact hw
  · rintro ⟨u,hu⟩
    have e := congrArg (fun z : ℤ => (z:Fin n)) (Nat.gcd_eq_gcd_ab v.1.val v.2.val)
    push_cast at e
    let a : Fin n := ↑(Nat.gcdA v.1.val v.2.val)
    let b : Fin n := ↑(Nat.gcdB v.1.val v.2.val)
    have h : v.1*a + v.2*b = u.val := e.symm.trans hu.symm
    refine ⟨(-b*↑u⁻¹,a*↑u⁻¹),?_⟩
    simp only [det]
    linear_combination u⁻¹.val*h + u.val_inv

theorem canon_iff (v : Pair n) :
    canon v = true ↔ Unimod v ∧ idx v ≤ idx (-v) := by
  simp [canon,unimod_iff]

theorem unimod_neg {v : Pair n} (hv : Unimod v) : Unimod (-v) := by
  obtain ⟨w,hw⟩ := hv
  exact ⟨-w,by simpa [det] using hw⟩

def rep (v : Pair n) : Pair n := if idx v ≤ idx (-v) then v else -v

theorem rep_canon {v : Pair n} (h : Unimod v) : canon (rep v) = true := by
  rw [canon_iff]
  unfold rep
  split
  · exact ⟨h,by assumption⟩
  · exact ⟨unimod_neg h,by rw [neg_neg]; exact le_of_not_ge (by assumption)⟩

omit [NeZero n] in
private theorem idx_inj : Function.Injective (idx (n:=n)) := by
  intro x y h
  apply finProdFinEquiv.injective
  apply Fin.ext
  simpa [finProdFinEquiv_apply_val,add_comm,idx] using h

theorem unique_sign (v w : Vertex n) (h : v.val=w.val ∨ v.val = -w.val) : v=w := by
  apply Subtype.ext
  rcases h with h|h
  · exact h
  have hv := ((canon_iff _).mp v.property).2
  have hw := ((canon_iff _).mp w.property).2
  rw [h,neg_neg] at hv
  exact h.trans (idx_inj (le_antisymm hv hw))

def move (a b v : Pair n) : Pair n :=
  (a.1*v.1 + b.1*v.2, a.2*v.1 + b.2*v.2)

theorem move_det {a b : Pair n} (h : det a b = 1) (v w : Pair n) :
    det (move a b v) (move a b w) = det v w := by
  simp only [det,move] at *
  linear_combination (v.1*w.2 - v.2*w.1)*h

theorem move_inj {a b : Pair n} (h : det a b = 1) : Function.Injective (move a b) := by
  let inv := fun w : Pair n => (det w b,det a w)
  have hi : Function.LeftInverse inv (move a b) := by
    intro v
    apply Prod.ext <;> simp only [inv,det,move] at *
    · linear_combination v.1*h
    · linear_combination v.2*h
  exact hi.injective

theorem move_unimod {a b : Pair n} (h : det a b = 1) {v : Pair n} (hv : Unimod v) :
    Unimod (move a b v) := by
  obtain ⟨w,hw⟩ := hv
  exact ⟨move a b w,(move_det h v w).trans hw⟩

private def transform {a b : Pair n} (h : det a b = 1) (v : Vertex n) : Vertex n :=
  ⟨rep (move a b v.val),rep_canon (move_unimod h ((canon_iff _).mp v.property).1)⟩

private theorem transform_inj {a b : Pair n} (h : det a b = 1) :
    Function.Injective (transform h) := by
  intro v w e
  have he := congrArg Subtype.val e
  have neg (x : Pair n) : move a b (-x) = -move a b x := by
    apply Prod.ext <;> simp [move] <;> ring
  change rep (move a b v.val) = rep (move a b w.val) at he
  unfold rep at he
  apply unique_sign
  split at he <;> split at he
  · exact Or.inl (move_inj h he)
  · exact Or.inr (move_inj h (he.trans (neg w.val).symm))
  · exact Or.inr (move_inj h ((neg_eq_iff_eq_neg.mp he).trans (neg w.val).symm))
  · exact Or.inl (move_inj h (neg_inj.mp he))

noncomputable def action {a b : Pair n} (h : det a b = 1) : Equiv.Perm (Vertex n) :=
  Equiv.ofBijective (transform h)
    ⟨transform_inj h, Finite.injective_iff_surjective.mp (transform_inj h)⟩

theorem adjacent_iff (v w : Pair n) :
    adjacent v w = true ↔ det v w = 1 ∨ det v w = -1 := by
  simp [adjacent,det]

theorem adj_symm (v w : Pair n) : adjacent v w = adjacent w v := by
  have hs : det v w = -det w v := by unfold det; ring
  apply Bool.eq_iff_iff.mpr
  rw [adjacent_iff,adjacent_iff,hs,neg_eq_iff_eq_neg,neg_inj,or_comm]

theorem adj_rep (v w : Pair n) : adjacent (rep v) w = adjacent v w := by
  have hs : det (-v) w = -det v w := by simp only [det,Prod.fst_neg,Prod.snd_neg]; ring
  unfold rep
  split
  · rfl
  · apply Bool.eq_iff_iff.mpr
    rw [adjacent_iff,adjacent_iff,hs,neg_eq_iff_eq_neg,neg_inj,or_comm]

theorem adj_action {a b : Pair n} (h : det a b = 1) (v w : Vertex n) :
    adjacent (action h v).val (action h w).val = adjacent v.val w.val := by
  change adjacent (rep (move a b v.val)) (rep (move a b w.val)) = _
  rw [adj_rep,adj_symm,adj_rep,adj_symm]
  apply Bool.eq_iff_iff.mpr
  rw [adjacent_iff,adjacent_iff,move_det h]

def base (n : ℕ) [NeZero n] : Vertex n :=
  ⟨rep (1,0),rep_canon ⟨(0,1),by simp [det]⟩⟩

theorem transitive (v : Vertex n) : ∃ e : Equiv.Perm (Vertex n),
    e (base n) = v ∧ ∀ i j, adjacent (e i).val (e j).val = adjacent i.val j.val := by
  obtain ⟨b,h⟩ := ((canon_iff _).mp v.property).1
  refine ⟨action h,?_,adj_action h⟩
  apply unique_sign
  change rep (move v.val b (rep (1,0))) = v.val ∨
    rep (move v.val b (rep (1,0))) = -v.val
  have hp (x : Pair n) : rep x = x ∨ rep x = -x := by unfold rep; split <;> simp
  rcases hp (1,0) with u|u <;> rw [u]
  · simpa [move] using hp (move v.val b (1,0))
  · have tm : move v.val b (-(1,0)) = -v.val := by apply Prod.ext <;> simp [move]
    rw [tm,or_comm]
    simpa using hp (-v.val)


/-- The full adjacency matrix on the graph whose vertices are represented
by the canonical sign of a primitive pair. -/
def A (n : ℕ) [NeZero n] : Matrix (Vertex n) (Vertex n) ℕ :=
  Matrix.of fun v w => if adjacent v.val w.val then 1 else 0

private theorem nodup (n : ℕ) [NeZero n] : (verts n).Nodup :=
  List.Nodup.filter canon ((List.nodup_finRange n).product (List.nodup_finRange n))

theorem in_verts (v : Pair n) : v ∈ verts n ↔ canon v = true := by
  rcases v with ⟨x,y⟩
  simp [verts]

theorem vertex_sum (f : Pair n → ℕ) :
    ∑ i : Vertex n, f i.val = ((verts n).map f).sum := by
  rw [← List.sum_toFinset f (nodup n)]
  exact (Finset.sum_subtype _ (fun v => by simp [in_verts]) f).symm

theorem vertex_card (n : ℕ) [NeZero n] : Fintype.card (Vertex n) = (verts n).length := by
  simpa using vertex_sum (n:=n) (fun _ => 1)

omit [NeZero n] in
private theorem count (p q : Pair n → Bool) (l : List (Pair n)) :
    (l.map (fun i => (if p i then 1 else 0)*(if q i then 1 else 0))).sum =
      ((l.filter p).filter q).length := by
  induction l with
  | nil => rfl
  | cons i l ih =>
    rw [List.map_cons, List.sum_cons, ih]
    cases hp : p i <;> cases hq : q i <;> simp [hp,hq,Nat.add_comm]

private theorem two (a b : Vertex n) :
    (A n ^ 2) a b = (((verts n).filter (adjacent a.val)).filter (adjacent b.val)).length := by
  rw [pow_two,Matrix.mul_apply,← count,← vertex_sum]
  apply Finset.sum_congr rfl
  intro i _
  simp only [A, Matrix.of_apply,adj_symm i.val b.val]

private theorem two_symm (a b : Vertex n) : (A n ^ 2) a b = (A n ^ 2) b a := by
  rw [two,two,List.filter_filter,List.filter_filter]
  simp [Bool.and_comm]

theorem fourth_base (n : ℕ) [NeZero n] : (A n ^ 4) (base n) (base n) = diagonal n := by
  rw [show 4 = 2+2 by rfl,pow_add,Matrix.mul_apply]
  unfold diagonal
  dsimp only
  rw [← vertex_sum]
  apply Finset.sum_congr rfl
  intro i _
  rw [two_symm i (base n),← pow_two,two]
  simp only [base,funext (adj_rep (1,0) (n:=n))]

theorem fourth_diagonal (v : Vertex n) : (A n ^ 4) v v = diagonal n := by
  obtain ⟨e,he,h⟩ := transitive v
  have preserve (p : ℕ) (i j : Vertex n) : (A n ^ p) (e i) (e j) = (A n ^ p) i j := by
    induction p generalizing i j with
    | zero => simp [Matrix.one_apply]
    | succ p ih =>
      rw [pow_succ,Matrix.mul_apply,Matrix.mul_apply,← Equiv.sum_comp e]
      simp only [ih]
      simp only [A,Matrix.of_apply,h]
  rw [← he,preserve,fourth_base]

theorem fourth_trace (n : ℕ) [NeZero n] : Matrix.trace (A n ^ 4) = total n := by
  simp [Matrix.trace,Matrix.diag_apply,fourth_diagonal,vertex_card,total]

/-- The same determinant adjacency, over the reals for comparison with
claims about eigenvalues. -/
def realA (n : ℕ) [NeZero n] : Matrix (Vertex n) (Vertex n) ℝ :=
  Matrix.of fun v w => if adjacent v.val w.val then 1 else 0

theorem real_power (p : ℕ) (i j : Vertex n) :
    (realA n ^ p) i j = ((A n ^ p) i j : ℝ) := by
  induction p generalizing i j with
  | zero => simp [Matrix.one_apply]
  | succ p ih =>
    rw [pow_succ,pow_succ,Matrix.mul_apply,Matrix.mul_apply,Nat.cast_sum]
    apply Finset.sum_congr rfl
    intro k _
    rw [ih,Nat.cast_mul]
    simp [realA,A]

theorem real_trace (n : ℕ) [NeZero n] : Matrix.trace (realA n ^ 4) = (total n:ℝ) := by
  rw [← fourth_trace]
  simp only [Matrix.trace, Matrix.diag_apply, Nat.cast_sum,real_power]

theorem diagonal_twenty_four (v : Vertex 24) : (realA 24 ^ 4) v v = 2784 := by
  rw [real_power,fourth_diagonal,diag_full]
  norm_num

theorem trace_twenty_four : Matrix.trace (realA 24 ^ 4) = 534528 := by
  rw [real_trace,observed]
  norm_num

theorem trace_prediction :
    Matrix.trace (realA 8 ^ 4) * Matrix.trace (realA 3 ^ 4) +
      ((Fintype.card (Vertex 24) : ℝ) / 2) * (24:ℝ)^2 = 506880 := by
  rw [real_trace,real_trace,vertex_card,count_full]
  unfold total
  rw [count_eight,diag_eight,count_three,diag_three]
  norm_num

/-- The numeric fourth moment that follows from the proposed spectrum
disagrees with the trace of the actual determinant adjacency matrix. -/
theorem fourth_discrepancy :
    Matrix.trace (realA 24 ^ 4) ≠
      Matrix.trace (realA 8 ^ 4) * Matrix.trace (realA 3 ^ 4) +
        ((Fintype.card (Vertex 24) : ℝ) / 2) * (24:ℝ)^2 := by
  rw [trace_twenty_four,trace_prediction]
  norm_num

end FareyMoment

#print axioms FareyMoment.transitive
#print axioms FareyMoment.diagonal_twenty_four
#print axioms FareyMoment.fourth_discrepancy
