import Compression

/-!
# Minimum size of two compatible triangle records over odd prime powers

Use zero-based extra depths u,v, corresponding to Reads p (u+1) (v+1).
The component row counts are attained labels on visited triples. The
combined record must recover the target on that orbit. Both component
records individually retain the mod-p triple and admit deterministic
updates under each of the three Berggren moves.

The first part works for any target, not just the maximal proper one.
-/
namespace ABC168.Power

variable {n p k u v a b c d : Nat} [NeZero n] {t : Fin n}
variable {X Y Z : Type} {f : Point n → X} {g : Point n → Y} {h : Point n → Z}

/-- For odd p, this is (p²-1)/2. -/
def base (p : Nat) := (p/2)*(p+1)

theorem rows (p a b : Nat) : labelCount p a b = base p * p^(a+b) := by
  unfold labelCount base
  rw [Nat.pow_succ,Nat.pow_add, show p^b*p+p^b = (p+1)*p^b by
    rw [Nat.add_mul, Nat.one_mul, Nat.mul_comm p (p^b)]]
  ac_rfl

theorem rows_mono (pr : Prime p) (le : a+b ≤ c+d) :
    labelCount p a b ≤ labelCount p c d := by
  rw [rows,rows]
  exact Nat.mul_le_mul_left _ (Nat.pow_le_pow_of_le pr.gt le)

/-- Pairing any two records takes the coordinatewise maxima of their depths. -/
theorem joinReads
    (rf : Reads p (a+1) (b+1) t f) (rg : Reads p (c+1) (d+1) t g) :
    Reads p (max a c + 1) (max b d + 1) t (fun z => (f z,g z)) := by
  intro x y i j hx hi
  rw [Prod.mk.injEq,rf x y i j hx hi,rg x y i j hx hi]
  constructor
  · rintro ⟨⟨e₁,e₂,e₃,e₄⟩,⟨w₁,w₂,w₃,w₄⟩⟩
    unfold FLine
    constructor
    · cases Nat.le_total a c with
      | inl l => rw [Nat.max_eq_right l]; exact w₁
      | inr l => rw [Nat.max_eq_left l]; exact e₁
    constructor
    · cases Nat.le_total a c with
      | inl l => rw [Nat.max_eq_right l]; exact w₂
      | inr l => rw [Nat.max_eq_left l]; exact e₂
    constructor
    · cases Nat.le_total a c with
      | inl l => rw [Nat.max_eq_right l]; exact w₃
      | inr l => rw [Nat.max_eq_left l]; exact e₃
    · cases Nat.le_total b d with
      | inl l => rw [Nat.max_eq_right l]; exact w₄
      | inr l => rw [Nat.max_eq_left l]; exact e₄
  · rintro ⟨e₁,e₂,e₃,e₄⟩
    have l₁ : p^(a+1) ∣ p^(max a c+1) := Nat.pow_dvd_pow p (by omega)
    have l₂ : p^(b+1) ∣ p^(max b d+1) := Nat.pow_dvd_pow p (by omega)
    have r₁ : p^(c+1) ∣ p^(max a c+1) := Nat.pow_dvd_pow p (by omega)
    have r₂ : p^(d+1) ∣ p^(max b d+1) := Nat.pow_dvd_pow p (by omega)
    exact ⟨⟨Nat.dvd_trans l₁ e₁, Nat.dvd_trans l₁ e₂, Nat.dvd_trans l₁ e₃, Nat.dvd_trans l₂ e₄⟩,
      ⟨Nat.dvd_trans r₁ e₁, Nat.dvd_trans r₁ e₂, Nat.dvd_trans r₁ e₃, Nat.dvd_trans r₂ e₄⟩⟩

/-- Either one component recovers the target or the triple and
    direction requirements are met by separate components. -/
def minimum (p u v : Nat) :=
  min (labelCount p u v + labelCount p 0 0) (labelCount p u u + labelCount p 0 v)

theorem minimumRows (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    (uv : u ≤ v) (vk : v ≤ k) (target : Reads p (u+1) (v+1) t h)
    {m r : Nat} (cf : Compatible p f) (cg : Compatible p g)
    (nf : Count f m) (ng : Count g r)
    (recover : Finer (fun z => (f z,g z)) h) :
    minimum p u v ≤ m+r := by
  obtain ⟨i,j,ij,jk,R,N,_⟩ := completeABC odd ht pr hn cf
  obtain ⟨l,w,lw,wk,S,M,_⟩ := completeABC odd ht pr hn cg
  obtain ⟨left,right⟩ := (orderABC odd ht pr hn (by omega) (by omega) (by omega)
    (by omega) (by omega) (joinReads R S) target).mp recover
  have fBound {x y : Nat} (e : x+y ≤ i+j) : labelCount p x y ≤ m :=
    Nat.le_trans (rows_mono pr e) (count_le N nf)
  have gBound {x y : Nat} (e : x+y ≤ l+w) : labelCount p x y ≤ r :=
    Nat.le_trans (rows_mono pr e) (count_le M ng)
  unfold minimum
  rcases (show u ≤ i ∨ u ≤ l by omega) with t₁|t₁ <;>
    rcases (show v ≤ j ∨ v ≤ w by omega) with t₂|t₂
  · exact Nat.le_trans (Nat.min_le_left _ _)
      (Nat.add_le_add (fBound (by omega)) (gBound (by omega)))
  · exact Nat.le_trans (Nat.min_le_right _ _)
      (Nat.add_le_add (fBound (by omega)) (gBound (by omega)))
  · rw [Nat.add_comm m r]
    exact Nat.le_trans (Nat.min_le_right _ _)
      (Nat.add_le_add (gBound (by omega)) (fBound (by omega)))
  · rw [Nat.add_comm m r]
    exact Nat.le_trans (Nat.min_le_left _ _)
      (Nat.add_le_add (gBound (by omega)) (fBound (by omega)))

end ABC168.Power

namespace ABC168.Power
variable {n p k u v : Nat} [NeZero n] {t : Fin n}
variable {Z : Type} {h : Point n → Z}

/-- cost of the two independently updated records (u,u) and (0,v). -/
def splitRows (p u v : Nat) := labelCount p u u + labelCount p 0 v

theorem factorization (p u v : Nat) :
    splitRows p u v = base p * (p^(2*u)+p^v) := by
  unfold splitRows
  rw [rows,rows,Nat.zero_add,Nat.two_mul,Nat.mul_add]

theorem split_attained (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    (uv : u ≤ v) (vk : v ≤ k) :
    let f := cell p (u+1) (u+1) t
    let g := cell p 1 (v+1) t
    Compatible p f ∧ Compatible p g ∧
    Count f (labelCount p u u) ∧ Count g (labelCount p 0 v) ∧
    Reads p (u+1) (v+1) t (fun z => (f z,g z)) ∧
    Count (fun z => (f z,g z)) (labelCount p u v) := by
  obtain ⟨cf,R⟩ := allDepths (s:=u+1) (d:=u+1) ht pr hn (by omega) (by omega) (by omega)
  obtain ⟨cg,S⟩ := allDepths (s:=0+1) (d:=v+1) ht pr hn (by omega) (by omega) (by omega)
  have T := joinReads R S
  rw [Nat.max_eq_left (Nat.zero_le u),Nat.max_eq_right uv] at T
  exact ⟨cf,cg,countABC odd ht pr hn (by omega) (by omega) R,
    countABC (s:=0) odd ht pr hn (by omega) (by omega) S,
    T,countABC odd ht pr hn (by omega) (by omega) T⟩

theorem attained (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    (uv : u ≤ v) (vk : v ≤ k) (target : Reads p (u+1) (v+1) t h) :
    ∃ (f g : Point n → Fin n → Fin n → Prop) (m r : Nat),
    Compatible p f ∧ Compatible p g ∧ Count f m ∧ Count g r ∧
    Finer (fun z => (f z,g z)) h ∧ m+r = minimum p u v := by
  unfold minimum
  rcases Nat.le_total (labelCount p u v + labelCount p 0 0)
    (labelCount p u u + labelCount p 0 v) with a|b
  · obtain ⟨cf,R⟩ := allDepths (s:=u+1) (d:=v+1) ht pr hn (by omega) (by omega) (by omega)
    obtain ⟨cg,S⟩ := allDepths (s:=0+1) (d:=0+1) ht pr hn (by omega) (by omega) (by omega)
    refine ⟨_,_,_,_,cf,cg,countABC odd ht pr hn (by omega) (by omega) R,
      countABC (s:=0) (d:=0) odd ht pr hn (by omega) (by omega) S,?_,(Nat.min_eq_left a).symm⟩
    have T := joinReads (c:=0) (d:=0) R S
    exact (orderABC odd ht pr hn (by omega) (by omega) (by omega)
      (by omega) (by omega) T target).mpr ⟨by omega,by omega⟩
  · obtain ⟨cf,cg,N,M,T,_⟩ := split_attained odd ht pr hn uv vk
    exact ⟨_,_,_,_,cf,cg,N,M,(orderABC odd ht pr hn (by omega) (by omega)
      (by omega) (by omega) (by omega) T target).mpr ⟨by omega,by omega⟩,
      (Nat.min_eq_right b).symm⟩

omit [NeZero n] in
theorem three_le (odd : n%2=1) (pr : Prime p) (hn : n=p^(k+1)) : 3 ≤ p := by
  have d : p ∣ n := by rw [hn,Nat.pow_succ]; exact Nat.dvd_mul_left _ _
  have gt := pr.gt
  by_cases e : p = 2
  · subst p
    omega
  · omega

theorem cost_positive (pr : Prime p) (i j : Nat) : 0 < labelCount p i j := by
  rw [rows]
  have gt := pr.gt
  exact Nat.mul_pos (Nat.mul_pos (Nat.div_pos gt (by decide)) (by omega)) (Nat.pow_pos (by omega))

omit [NeZero n] in
/-- When 0 < u < v the two-table construction is strictly smaller
    than a single table with one row for every attained target label. -/
theorem saving (odd : n%2=1) (pr : Prime p) (hn : n=p^(k+1))
    (hu : 0 < u) (uv : u < v) : splitRows p u v < labelCount p u v := by
  have h₁ : labelCount p u u ≤ labelCount p u (v-1) := rows_mono pr (by omega)
  have h₂ : labelCount p 0 v ≤ labelCount p u (v-1) := rows_mono pr (by omega)
  have h₃ : labelCount p u (v-1)*2 < labelCount p u (v-1)*p :=
    Nat.mul_lt_mul_of_pos_left (three_le odd pr hn) (cost_positive pr _ _)
  have h₄ : labelCount p u v = labelCount p u (v-1)*p := by
    rw [rows,rows,show u+v=u+(v-1)+1 by omega,Nat.pow_succ,Nat.mul_assoc]
  unfold splitRows
  omega

omit [NeZero n] in
theorem minimum_interior (odd : n%2=1) (pr : Prime p) (hn : n=p^(k+1))
    (hu : 0 < u) (uv : u < v) : minimum p u v = splitRows p u v := by
  have e := saving odd pr hn hu uv
  unfold splitRows at e
  exact Nat.min_eq_right (by omega)

theorem minimum_boundary (pr : Prime p) (edge : u=0 ∨ u=v) :
    minimum p u v = labelCount p u v + labelCount p 0 0 := by
  unfold minimum
  rcases edge with rfl | rfl
  · rw [Nat.add_comm (labelCount p 0 0),Nat.min_self]
  · exact Nat.min_eq_left (Nat.add_le_add_left (rows_mono pr (by omega)) _)
end ABC168.Power

namespace ABC168.Power
variable {n p k : Nat} [NeZero n] {t : Fin n}
variable {X Z : Type} {f : Point n → X} {h : Point n → Z}

/-- Identity on the reachable residue triples has full precision. -/
theorem identityReads (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1)) :
    Reads p (k+1) (k+1) t (fun z : Point n => z) := by
  intro x y u v hx hu
  have q := realizes (s:=k+1) (d:=k+1) ht pr hn (by omega) (by omega) x y u v hx hu
  constructor
  · intro eq
    exact q.mp (congrArg _ eq)
  · rintro ⟨a,b,c,_⟩
    have e : ∀ i j : Fin n, p^(k+1) ∣ (i-j).val → i=j := by
      intro i j hij
      rw [← hn] at hij
      have z : (i-j).val = 0 := Nat.eq_zero_of_dvd_of_lt hij (i-j).isLt
      have eq : i-j = 0 := Fin.ext z
      grind
    unfold F
    exact Prod.ext (e _ _ a) (Prod.ext (e _ _ b) (e _ _ c))

theorem allPositions (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1)) :
    Count (fun z : Point n => z) (labelCount p k k) :=
  countABC odd ht pr hn (by omega) (by omega) (identityReads ht pr hn)

/-- The (k−1,k) target covers every strictly smaller than full compatible record.
    Its own label count is exactly a factor p below the full count. -/
theorem saturated (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    (hk : 1 ≤ k) (target : Reads p k (k+1) t h) {m : Nat}
    (cf : Compatible p f) (size : Count f m) (small : m < labelCount p k k) :
    Finer h f := by
  obtain ⟨s,d,sd,hi,R,C,_⟩ := completeABC odd ht pr hn cf
  have bound := count_le C size
  have low : s < k := by
    apply Classical.byContradiction
    intro bad
    rw [show s=k by omega, show d=k by omega] at bound
    omega
  exact (orderABC odd ht pr hn hk (by omega) (by omega) (by omega)
    (by omega) target R).mpr ⟨by omega,by omega⟩

/-- Equivalently, each compatible record either factors through this
    proper target or determines every reachable triple. -/
theorem dichotomy (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    (hk : 1 ≤ k) (target : Reads p k (k+1) t h) (cf : Compatible p f) :
    Finer h f ∨ Finer f (fun z : Point n => z) := by
  obtain ⟨s,d,sd,hi,R,_,_⟩ := completeABC odd ht pr hn cf
  by_cases low : s < k
  · exact .inl ((orderABC odd ht pr hn hk (by omega) (by omega) (by omega)
      (by omega) target R).mpr ⟨by omega,by omega⟩)
  · exact .inr ((orderABC odd ht pr hn (by omega) (by omega) (by omega)
      (by omega) (by omega) R (identityReads ht pr hn)).mpr ⟨by omega,by omega⟩)

theorem factor_p {k p : Nat} (hk : 1 ≤ k) :
    labelCount p k k = labelCount p (k-1) k * p := by
  rw [rows,rows,show k+k=(k-1+k)+1 by omega, Nat.pow_succ, Nat.mul_assoc]

/-- The single maximal proper target and the best split, using k≥2.
    Depths here count *all* digits in Reads, and *extra* digits in labelCount. -/
theorem topProper (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    (hk : 2 ≤ k) :
    let left := cell p k k t
    let right := cell p 1 (k+1) t
    let joint := fun z => (left z, right z)
    Compatible p left ∧ Compatible p right ∧
    Count left (base p * p^(2*(k-1))) ∧ Count right (base p * p^k) ∧
    Reads p k (k+1) t joint ∧ Count joint (base p * p^(2*k-1)) ∧
    (∀ {Y W : Type} {g : Point n → Y} {r : Point n → W} {m l : Nat},
      Compatible p g → Compatible p r → Count g m → Count r l →
      Finer (fun z => (g z,r z)) joint →
      base p * (p^(2*(k-1)) + p^k) ≤ m+l) ∧
    (∀ {Y : Type} {g : Point n → Y} {m : Nat},
      Compatible p g → Count g m → m < base p * p^(2*k) → Finer joint g) := by
  have cut : k-1+1=k := by omega
  have split := split_attained (u:=k-1) (v:=k) odd ht pr hn (by omega) (by omega)
  rw [cut] at split
  obtain ⟨cl,cr,L,R,T,J⟩ := split
  rw [rows,← Nat.two_mul] at L
  rw [rows,Nat.zero_add] at R
  rw [rows,show k-1+k=2*k-1 by omega] at J
  refine ⟨cl,cr,L,R,T,J,?_,?_⟩
  · intro Y W g r m l cg ca ng na recover
    have rel := minimumRows (u:=k-1) (v:=k) odd ht pr hn (by omega)
      (by omega) (by rw [cut]; exact T) cg ca ng na recover
    rw [minimum_interior odd pr hn (by omega) (by omega),factorization] at rel
    exact rel
  · intro Y g m cg ng small
    apply saturated odd ht pr hn (by omega) T cg ng
    rw [rows,← Nat.two_mul]
    exact small

#print axioms rows
#print axioms joinReads
#print axioms minimumRows
#print axioms split_attained
#print axioms attained
#print axioms saving
#print axioms minimum_interior
#print axioms minimum_boundary
#print axioms allPositions
#print axioms saturated
#print axioms dichotomy
#print axioms factor_p
#print axioms topProper
end ABC168.Power
