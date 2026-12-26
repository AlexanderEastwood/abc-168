import General

/-!
# Two records determine any finite family, with a sharp cost for every family size

Components may have different label types. Each component must retain the
mod-p triple and update under each branch without consulting the others.
A family of size r+2 must pay the two-component optimum plus r base tables.
-/
namespace ABC168.Power

private theorem maxList {I : Type} (A : I → Nat) (seed : I) (l : List I) :
    ∃ i, ∀ j ∈ l, A j ≤ A i := by
  induction l with
  | nil => exact ⟨seed,by simp⟩
  | cons x xs ih =>
    obtain ⟨i,bound⟩ := ih
    rcases Nat.le_total (A x) (A i) with le|le
    · refine ⟨i,?_⟩
      intro j hj
      rcases List.mem_cons.mp hj with rfl|rest
      · exact le
      · exact bound j rest
    · refine ⟨x,?_⟩
      intro j hj
      rcases List.mem_cons.mp hj with rfl|rest
      · exact Nat.le_refl _
      · exact Nat.le_trans (bound j rest) le

private theorem peak {r : Nat} (A : Fin (r+2) → Nat) :
    ∃ i, ∀ j, A j ≤ A i := by
  obtain ⟨i,hi⟩ := maxList A 0 (List.finRange (r+2))
  exact ⟨i,fun j => hi j (List.mem_finRange j)⟩

private theorem twoPeaks {r : Nat} (A B : Fin (r+2) → Nat) :
    ∃ i j, i ≠ j ∧ (∀ e, A e ≤ A i) ∧ (∀ e, B e ≤ max (B i) (B j)) := by
  obtain ⟨i,hi⟩ := peak A
  obtain ⟨j,hj⟩ := peak B
  by_cases eq : i=j
  · subst j
    have alt : ∃ j : Fin (r+2), i≠j := by
      by_cases z : i=0
      · exact ⟨(⟨1,by omega⟩ : Fin (r+2)),by rw [z]; intro h; have b := congrArg Fin.val h; simp at b⟩
      · exact ⟨0,z⟩
    obtain ⟨j,ne⟩ := alt
    exact ⟨i,j,ne,hi,fun e => Nat.le_trans (hj e) (Nat.le_max_left _ _)⟩
  · exact ⟨i,j,eq,hi,fun e => Nat.le_trans (hj e) (Nat.le_max_right _ _)⟩

private theorem takeOut {I : Type} (m : I → Nat) (l : List I) {i : I} (h : i ∈ l) :
    ∃ l' : List I, (l.map m).sum = m i + (l'.map m).sum ∧
      l.length = l'.length+1 ∧ ∀ j : I, j ≠ i → j ∈ l → j ∈ l' := by
  obtain ⟨x,y,rfl⟩ := List.mem_iff_append.mp h
  refine ⟨x ++ y,?_,?_,?_⟩
  · simp only [List.map_append,List.map_cons,List.sum_append,List.sum_cons]
    omega
  · simp only [List.length_append,List.length_cons]
    omega
  · intro j ne hj
    rcases List.mem_append.mp hj with left|right
    · exact List.mem_append.mpr (.inl left)
    · exact List.mem_append.mpr (.inr ((List.mem_cons.mp right).resolve_left ne))

private theorem listFloor {I : Type} (m : I → Nat) {b : Nat} (small : ∀ i, b ≤ m i)
    (l : List I) : l.length*b ≤ (l.map m).sum := by
  induction l with
  | nil => simp
  | cons i l ih =>
    rw [List.length_cons,Nat.succ_mul,List.map_cons,List.sum_cons]
    have le := small i
    omega

/-- The total number of independently stored table rows. -/
def totalRows {l : Nat} (m : Fin l → Nat) := ((List.finRange l).map m).sum

private theorem twoCosts {r b : Nat} {i j : Fin (r+2)} (m : Fin (r+2) → Nat)
    (ne : i≠j) (small : ∀ a, b ≤ m a) : m i + m j + r*b ≤ totalRows m := by
  obtain ⟨l,H,L,M⟩ := takeOut m _ (List.mem_finRange i)
  obtain ⟨s,h,k,_⟩ := takeOut m l (M j (Ne.symm ne) (List.mem_finRange j))
  rw [List.length_finRange] at L
  have hs := listFloor m small s
  rw [show s.length=r by omega] at hs
  unfold totalRows
  omega

variable {n p k u v r : Nat} [NeZero n] {t : Fin n}
variable {X : Fin (r+2) → Type} {f : (i : Fin (r+2)) → Point n → X i}
variable {Z : Type} {h : Point n → Z}

/-- Some two distinct original components recover the whole family. -/
theorem twoSuffice (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    (cf : ∀ i, Compatible p (f i)) :
    ∃ i j : Fin (r+2), i ≠ j ∧
      Finer (fun z => (f i z,f j z)) (fun z i => f i z) := by
  classical
  let A (i : Fin (r+2)) := Classical.choose (completeABC odd ht pr hn (cf i))
  have rest (i : Fin (r+2)) : ∃ d, A i ≤ d ∧ d ≤ k ∧
      Reads p (A i+1) (d+1) t (f i) := by
    obtain ⟨d,lo,hi,R,_⟩ := Classical.choose_spec (completeABC odd ht pr hn (cf i))
    exact ⟨d,lo,hi,R⟩
  let B (i : Fin (r+2)) := Classical.choose (rest i)
  have spec (i : Fin (r+2)) : A i ≤ B i ∧ B i ≤ k ∧ Reads p (A i+1) (B i+1) t (f i) :=
    Classical.choose_spec (rest i)
  obtain ⟨i,j,ne,ha,hb⟩ := twoPeaks A B
  obtain ⟨ai,bi,ri⟩ := spec i
  obtain ⟨aj,bj,rj⟩ := spec j
  refine ⟨i,j,ne,?_⟩
  intro x y hx hy eq
  funext e
  obtain ⟨ae,be,re⟩ := spec e
  have a := ha e
  have b := hb e
  have ref := (orderABC odd ht pr hn (by omega) (by omega) (by omega) (by omega)
    (by omega) (joinReads ri rj) re).mpr ⟨by omega,by omega⟩
  exact ref x y hx hy eq

/-- Each compulsory extra record costs at least one base table. -/
theorem familyLower (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    (uv : u ≤ v) (vk : v ≤ k) (target : Reads p (u+1) (v+1) t h)
    {m : Fin (r+2) → Nat} (cf : ∀ i, Compatible p (f i)) (nf : ∀ i, Count (f i) (m i))
    (recover : Finer (fun z i => f i z) h) :
    minimum p u v + r * base p ≤ totalRows m := by
  obtain ⟨i,j,ne,ref⟩ := twoSuffice odd ht pr hn cf
  have pair := minimumRows odd ht pr hn uv vk target (cf i) (cf j) (nf i) (nf j)
    (fun x y hx hy eq => recover x y hx hy (ref x y hx hy eq))
  have low (a : Fin (r+2)) : base p ≤ m a := by
    obtain ⟨s,d,_,_,_,N,_⟩ := completeABC odd ht pr hn (cf a)
    have e : labelCount p 0 0 ≤ labelCount p s d := rows_mono pr (by omega)
    rw [rows (a:=0) (b:=0),Nat.zero_add,Nat.pow_zero,Nat.mul_one] at e
    exact Nat.le_trans e (count_le N (nf a))
  exact Nat.le_trans (Nat.add_le_add_right pair _) (twoCosts m ne low)

end ABC168.Power

namespace ABC168.Power
variable {n p k u v r : Nat} [NeZero n] {t : Fin n}
variable {Z : Type} {h : Point n → Z}

private def cons {T : Type} {j : Nat} (x : T) (xs : Fin j → T) : Fin (j+1) → T :=
  Fin.cases x xs

private theorem consTotal {j : Nat} (x : Nat) (xs : Fin j → Nat) :
    totalRows (cons x xs) = x + totalRows xs := by
  unfold totalRows
  rw [List.finRange_succ,List.map_cons,List.sum_cons,List.map_map]
  have h : cons x xs ∘ Fin.succ = xs := by
    funext i
    simp [cons,Function.comp]
  rw [h]
  rfl

private theorem constantTotal (b : Nat) (j : Nat) :
    totalRows (fun _ : Fin j => b) = j*b := by
  induction j with
  | zero => simp [totalRows]
  | succ j ih =>
    have e : (fun _ : Fin (j+1) => b) = cons b (fun _ : Fin j => b) := by
      funext i
      cases i using Fin.cases <;> simp [cons]
    rw [e,consTotal,ih,Nat.succ_mul,Nat.add_comm]

/-- A family attaining the minimum is obtained by appending copies of
    the minimal record. No independence of the recorded data is assumed. -/
theorem familyAttained (r : Nat) (odd : n%2=1) (ht : t*2=1) (pr : Prime p)
    (hn : n=p^(k+1)) (uv : u ≤ v) (vk : v ≤ k) (target : Reads p (u+1) (v+1) t h) :
    ∃ (f : Fin (r+2) → Point n → Fin n → Fin n → Prop) (m : Fin (r+2) → Nat),
      (∀ i, Compatible p (f i)) ∧ (∀ i, Count (f i) (m i)) ∧
      Finer (fun z i => f i z) h ∧ totalRows m = minimum p u v + r * base p := by
  obtain ⟨f,g,m,l,cf,cg,N,M,ref,S⟩ := attained odd ht pr hn uv vk target
  obtain ⟨cc,R⟩ := allDepths (s:=1) (d:=1) ht pr hn (by omega) (by omega) (by omega)
  have count := countABC (s:=0) (d:=0) odd ht pr hn (by omega) (by omega) R
  rw [rows,Nat.zero_add,Nat.pow_zero,Nat.mul_one] at count
  let F := cons f (cons g (fun _ : Fin r => cell p 1 1 t))
  let sizes := cons m (cons l (fun _ : Fin r => base p))
  refine ⟨F,sizes,?_,?_,?_,?_⟩
  · intro i
    cases i using Fin.cases with
    | zero => exact cf
    | succ i =>
      cases i using Fin.cases with
      | zero => exact cg
      | succ i => exact cc
  · intro i
    cases i using Fin.cases with
    | zero => exact N
    | succ i =>
      cases i using Fin.cases with
      | zero => exact M
      | succ i => exact count
  · intro x y hx hy eq
    exact ref x y hx hy (Prod.ext (congrFun eq 0) (congrFun eq (Fin.succ 0)))
  · unfold sizes
    rw [consTotal,consTotal,constantTotal,← Nat.add_assoc,S]

#print axioms twoSuffice
#print axioms familyLower
#print axioms familyAttained
end ABC168.Power
