import Fourth

/-!
Digits of a negative continued fraction modulo n and the simple Farey walk.

A frame consists of the two columns of a determinant-one matrix. Right
multiplication by the digit matrix [[b, -1], [1, 0]] takes (u,v) to
(bu+v,-u). Only the first column is projected to a vertex modulo sign.
At every frame each neighbour is reached by exactly one digit. Counting
words in the full product (Fin t → Fin n) then gives the adjacency powers.
-/

namespace FareyMoment.Digits
open scoped Fin.CommRing
variable {n : ℕ} [NeZero n]

structure Frame (n : ℕ) [NeZero n] where
  u : Pair n
  v : Pair n
  unitDet : det u v = 1

def initial (n : ℕ) [NeZero n] : Frame n :=
  ⟨(1,0), (0,1), by simp [det]⟩

def Frame.vertex (f : Frame n) : Vertex n :=
  ⟨rep f.u, rep_canon ⟨f.v, f.unitDet⟩⟩

@[simp] theorem initial_vertex : (initial n).vertex = base n := rfl

/-- Every starting vertex can be realized by a determinant-one frame. -/
theorem exists_frame (x : Vertex n) : ∃ f : Frame n, f.vertex = x := by
  obtain ⟨v,hv⟩ := ((canon_iff _).mp x.property).1
  refine ⟨⟨x.val, v, hv⟩, Subtype.ext ?_⟩
  exact ite_eq_left ((canon_iff _).mp x.property).2

def Frame.column (f : Frame n) (b : Fin n) : Pair n :=
  (b*f.u.1 + f.v.1, b*f.u.2 + f.v.2)

theorem Frame.forward (f : Frame n) (b : Fin n) : det f.u (f.column b) = 1 := by
  rw [← f.unitDet]
  unfold det column
  ring

def Frame.step (f : Frame n) (b : Fin n) : Frame n :=
  ⟨f.column b, -f.u, by
    rw [← f.forward b]
    simp only [det, Prod.fst_neg, Prod.snd_neg]
    ring⟩

theorem Frame.digit (f : Frame n) (b : Fin n) : det (f.column b) f.v = b := by
  have h := f.unitDet
  simp only [det, column] at *
  linear_combination b*h

theorem Frame.recover (f : Frame n) {w : Pair n} (h : det f.u w = 1) :
    f.column (det w f.v) = w := by
  have hu := f.unitDet
  apply Prod.ext <;> simp only [det, column] at *
  · linear_combination w.1*hu - f.v.1*h
  · linear_combination w.2*hu - f.v.2*h

theorem step_adjacent (f : Frame n) (b : Fin n) :
    adjacent f.vertex.val (f.step b).vertex.val = true := by
  change adjacent (rep f.u) (rep (f.column b)) = true
  rw [adj_rep, adj_symm, adj_rep, adj_symm, adjacent_iff]
  exact Or.inl (f.forward b)

omit [NeZero n] in
private theorem rep_sign (a : Pair n) : rep a = a ∨ rep a = -a := by
  unfold rep
  split <;> simp

omit [NeZero n] in
private theorem same_rep {a b : Pair n} (h : rep a = rep b) :
    a = b ∨ a = -b := by
  unfold rep at h
  split at h <;> split at h
  · exact Or.inl h
  · exact Or.inr h
  · exact Or.inr (neg_eq_iff_eq_neg.mp h)
  · exact Or.inl (neg_inj.mp h)

private theorem one_ne_neg (hn : 2 < n) : (1 : Fin n) ≠ -1 := by
  intro h
  have hz : ((2 : ℕ) : Fin n) = 0 := by
    rw [Nat.cast_ofNat, ← one_add_one_eq_two]
    exact eq_neg_iff_add_eq_zero.mp h
  exact hn.not_ge (Nat.le_of_dvd (by decide) (Fin.natCast_eq_zero.mp hz))

private theorem det_neg_right (a b : Pair n) : det a (-b) = -det a b := by
  simp only [det, Prod.fst_neg, Prod.snd_neg]
  ring

/-- The sign quotient introduces no collisions when n > 2. -/
theorem step_injective (hn : 2 < n) (f : Frame n) :
    Function.Injective (fun b => (f.step b).vertex) := by
  intro a b h
  have he : rep (f.column a) = rep (f.column b) := congrArg Subtype.val h
  rcases same_rep he with e|e
  · exact (f.digit a).symm.trans ((congrArg (fun w => det w f.v) e).trans (f.digit b))
  · have hbad := f.forward a
    rw [e, det_neg_right, f.forward] at hbad
    exact (one_ne_neg hn hbad.symm).elim

/-- The orientation of a neighbour is chosen to have determinant +1.
The digit is then the first coordinate in the given frame. -/
theorem step_surjective (f : Frame n) (y : Vertex n)
    (h : adjacent f.vertex.val y.val = true) :
    ∃ b, (f.step b).vertex = y := by
  change adjacent (rep f.u) y.val = true at h
  rw [adj_rep, adjacent_iff] at h
  rcases h with h|h
  · refine ⟨det y.val f.v, unique_sign _ _ ?_⟩
    change rep (f.column (det y.val f.v)) = y.val ∨
      rep (f.column (det y.val f.v)) = -y.val
    rw [f.recover h]
    exact rep_sign y.val
  · have h' : det f.u (-y.val) = 1 := by rw [det_neg_right, h, neg_neg]
    refine ⟨det (-y.val) f.v, unique_sign _ _ ?_⟩
    change rep (f.column (det (-y.val) f.v)) = y.val ∨
      rep (f.column (det (-y.val) f.v)) = -y.val
    rw [f.recover h', or_comm]
    simpa only [neg_neg] using rep_sign (-y.val)

theorem neighbour_iff (hn : 2 < n) (f : Frame n) (y : Vertex n) :
    adjacent f.vertex.val y.val = true ↔ ∃! b, (f.step b).vertex = y := by
  constructor
  · intro h
    obtain ⟨b,hb⟩ := step_surjective f y h
    exact ⟨b, hb, fun _ he => step_injective hn f (he.trans hb.symm)⟩
  · rintro ⟨b,rfl,_⟩
    exact step_adjacent f b

theorem sum_digits (hn : 2 < n) (f : Frame n) (g : Vertex n → ℕ) :
    ∑ b : Fin n, g (f.step b).vertex = ∑ y, A n f.vertex y * g y := by
  have e : ∑ b : Fin n, g (f.step b).vertex =
      ∑ y : Vertex n with adjacent f.vertex.val y.val, g y := by
    refine Finset.sum_bij (fun b _ => (f.step b).vertex) ?_ ?_ ?_ (fun _ _ => rfl)
    · exact fun b _ => Finset.mem_filter.mpr ⟨Finset.mem_univ _, step_adjacent f b⟩
    · exact fun _ _ _ _ h => step_injective hn f h
    · intro y hy
      obtain ⟨b,hb⟩ := step_surjective f y (Finset.mem_filter.mp hy).2
      exact ⟨b, Finset.mem_univ _, hb⟩
  rw [e, Finset.sum_filter]
  apply Finset.sum_congr rfl
  intro y _
  simp [A, ite_mul]

/-- Each digit is read once in order. A word of length zero preserves the frame. -/
def run : {t : ℕ} → Frame n → (Fin t → Fin n) → Frame n
  | 0, f, _ => f
  | _+1, f, w => run (f.step (w 0)) (Fin.tail w)

def endpoint {t : ℕ} (f : Frame n) (w : Fin t → Fin n) : Vertex n :=
  (run f w).vertex

theorem endpoint_cons {t : ℕ} (f : Frame n) (b : Fin n) (w : Fin t → Fin n) :
    endpoint f (Fin.cons (α := fun _ => Fin n) b w) = endpoint (f.step b) w := by
  simp only [endpoint, run, Fin.cons_zero, Fin.tail_cons]

/-- Count the words themselves, including all multiplicities and backtracks. -/
theorem word_count (hn : 2 < n) (f : Frame n) (t : ℕ) (y : Vertex n) :
    (Finset.univ.filter (fun w : Fin t → Fin n => endpoint f w = y)).card =
      (A n ^ t) f.vertex y := by
  simp only [Finset.card_filter]
  induction t generalizing f with
  | zero =>
    rw [Fintype.sum_unique, pow_zero, Matrix.one_apply]
    by_cases h : f.vertex = y <;> simp [endpoint, run, h]
  | succ t ih =>
    let e := Fin.consEquiv (n := t) (fun _ => Fin n)
    rw [← Equiv.sum_comp e, Fintype.sum_prod_type, pow_succ', Matrix.mul_apply]
    calc
      _ = ∑ b : Fin n, (A n ^ t) (f.step b).vertex y := by
        apply Finset.sum_congr rfl
        intro b _
        rw [← ih]
        apply Finset.sum_congr rfl
        intro w _
        have h : endpoint f (e (b,w)) = endpoint (f.step b) w := endpoint_cons f b w
        rw [h]
      _ = _ := sum_digits hn f (fun x => (A n ^ t) x y)

/-- Independent uniform digits give each word equal weight. The denominator
is the actual cardinality of the product sample space. -/
theorem probability_eq_walk (hn : 2 < n) (f : Frame n) (t : ℕ) (y : Vertex n) :
    ((Finset.univ.filter (fun w : Fin t → Fin n => endpoint f w = y)).card : ℝ) /
        (Fintype.card (Fin t → Fin n) : ℝ) =
      (((n : ℝ)⁻¹ • realA n)^t) f.vertex y := by
  rw [word_count hn, Fintype.card_fun, Fintype.card_fin, Fintype.card_fin,
    Nat.cast_pow, smul_pow, Matrix.smul_apply, smul_eq_mul, real_power,
    inv_pow, div_eq_mul_inv, mul_comm]

def Frame.matrix (f : Frame n) : Matrix (Fin 2) (Fin 2) (Fin n) :=
  !![f.u.1, f.v.1; f.u.2, f.v.2]

def digitMatrix (b : Fin n) : Matrix (Fin 2) (Fin 2) (Fin n) :=
  !![b, -1; 1, 0]

theorem step_matrix (f : Frame n) (b : Fin n) :
    (f.step b).matrix = f.matrix * digitMatrix b := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Frame.matrix, Frame.step, Frame.column, digitMatrix,
      Matrix.mul_apply, Fin.sum_univ_two, mul_comm]

/-- Ordered matrix product, with the first digit on the left. -/
def digitProduct {t : ℕ} (w : Fin t → Fin n) : Matrix (Fin 2) (Fin 2) (Fin n) :=
  (List.ofFn (fun i => digitMatrix (w i))).prod

theorem run_matrix {t : ℕ} (f : Frame n) (w : Fin t → Fin n) :
    (run f w).matrix = f.matrix * digitProduct w := by
  induction t generalizing f with
  | zero => simp [run, digitProduct]
  | succ t ih =>
    rw [run, ih, step_matrix, mul_assoc]
    simp only [digitProduct, List.ofFn_succ, List.prod_cons, Fin.tail]

/-- From the identity frame the endpoint is the first column of the product,
normalized to the canonical representative modulo sign. -/
theorem endpoint_initial {t : ℕ} (w : Fin t → Fin n) :
    (endpoint (initial n) w).val =
      rep ((digitProduct w) 0 0, (digitProduct w) 1 0) := by
  have hid : (initial n).matrix = 1 := by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [initial, Frame.matrix]
  have he := run_matrix (initial n) w
  rw [hid, one_mul] at he
  rw [← he]
  rfl

end FareyMoment.Digits

#print axioms FareyMoment.Digits.neighbour_iff
#print axioms FareyMoment.Digits.word_count
#print axioms FareyMoment.Digits.probability_eq_walk
#print axioms FareyMoment.Digits.endpoint_initial
