import PrimeABC

namespace ABC168
open Fin.NatCast

/-- Remove the image of the last index, then use induction. -/
private theorem finite_bound {m n : Nat} (f : Fin m → Fin n)
    (h : ∀ i j, f i = f j → i = j) : m ≤ n := by
  induction m generalizing n with
  | zero => omega
  | succ m ih =>
    cases n with
    | zero => exact Fin.elim0 (f 0)
    | succ n =>
      let last : Fin (m+1) := ⟨m, by omega⟩
      let a := (f last).val
      let v (i : Fin m) := (f i.castSucc).val
      have neq (i : Fin m) : v i ≠ a := by
        intro e
        have eq := h i.castSucc last (Fin.ext e)
        have lt := i.isLt
        have bad : i.val = m := congrArg Fin.val eq
        omega
      let g : Fin m → Fin n := fun i =>
        ⟨if v i < a then v i else v i - 1, by
          have hv : v i < n+1 := (f i.castSucc).isLt
          have ha : a < n+1 := (f last).isLt
          have hn := neq i
          split <;> omega⟩
      have inj : ∀ i j, g i = g j → i = j := by
        intro i j e
        have eq := congrArg Fin.val e
        change (if v i < a then v i else v i - 1) =
          (if v j < a then v j else v j - 1) at eq
        have hi := neq i
        have hj := neq j
        have heq : v i = v j := by split at eq <;> split at eq <;> omega
        have e2 := congrArg Fin.val (h i.castSucc j.castSucc (Fin.ext heq))
        exact Fin.ext e2
      exact Nat.succ_le_succ (ih g inj)

theorem count_le {n m k : Nat} [NeZero n] {Y : Type} {f : Point n → Y}
    (h : Count f m) (r : Count f k) : m ≤ k := by
  classical
  obtain ⟨g,inj,_,back⟩ := h
  obtain ⟨g',_,onto,_⟩ := r
  have t (i : Fin m) : ∃ j, g' j = g i := by
    obtain ⟨a,ha,e⟩ := back i
    rw [e]
    exact onto a ha
  exact finite_bound (fun i => Classical.choose (t i))
    (fun i j e => inj i j ((Classical.choose_spec (t i)).symm.trans
      ((congrArg g' e).trans (Classical.choose_spec (t j)))))

theorem noHundred {Y : Type} {f : Point 49 → Y} (cf : Compatible 7 f) :
    ¬ Count f 100 := by
  intro h
  rcases only49 cf with ⟨_,c⟩ | ⟨_,c⟩ | ⟨_,c⟩
  · have := count_le h c
    omega
  · have := count_le c h
    omega
  · have := count_le c h
    omega

/-- Each record admits a deterministic transition under every move and
    identifies the triple mod 7. Neither record determines the other. -/
theorem equalSizeDifferentData :
    ∃ f g : Point 343 → (Fin 343 → Fin 343 → Prop),
    Compatible 7 f ∧ Compatible 7 g ∧ Count f 1176 ∧ Count g 1176 ∧
    ¬ Finer f g ∧ ¬ Finer g f := by
  have ht : (172 : Fin 343)*2=1 := by decide
  have hn : 343 = 7^(2+1) := by decide
  have odd : 343%2=1 := by decide
  obtain ⟨cf,rf⟩ := allDepths (s:=1) (d:=3) ht prime7 hn (by decide) (by decide) (by decide)
  obtain ⟨cg,rg⟩ := allDepths (s:=2) (d:=2) ht prime7 hn (by decide) (by decide) (by decide)
  refine ⟨_,_,cf,cg,?_,?_,?_,?_⟩
  · exact countABC (s:=0) (d:=2) odd ht prime7 hn (by decide) (by decide) rf
  · exact countABC (s:=1) (d:=1) odd ht prime7 hn (by decide) (by decide) rg
  · intro h
    have bad := (orderABC odd ht prime7 hn (by decide) (by decide) (by decide)
      (by decide) (by decide) rf rg).mp h
    omega
  · intro h
    have bad := (orderABC odd ht prime7 hn (by decide) (by decide) (by decide)
      (by decide) (by decide) rg rf).mp h
    omega

/-- A and B alone suffice to preserve equality under C on all pairs
    modulo an odd integer. This does not say that C equals A or B. -/
theorem twoMovesForceThird {n : Nat} [NeZero n] {Y : Type}
    {f : Fin n → Fin n → Y} (r : Stable f) {x y u v : Fin n}
    (h : f x y = f u v) : f y (2*y-x) = f v (2*v-u) := by
  have e := r.A (r.flip (r.swap h))
  grind

#print axioms noHundred
#print axioms equalSizeDifferentData
#print axioms twoMovesForceThird
end ABC168

namespace ABC168
/-- No restriction to prime powers and no retention assumption.
    With the seed (3,4,5), the two transition tests imply the third
    for any label set on visited residue triples. -/
theorem thirdTestRedundant {n : Nat} [NeZero n] {Y : Type} (odd : n%2=1)
    (f : Point n → Y)
    (moves : ∀ {a b}, Visit a → Visit b → f a=f b →
      f (A₃ a)=f (A₃ b) ∧ f (B₃ a)=f (B₃ b))
    {z w : Point n} (hz : Visit z) (hw : Visit w) (eq : f z=f w) :
    f (C₃ z)=f (C₃ w) := by
  obtain ⟨t,ht⟩ := twiceInverse odd
  have ab {x y u v : Fin n} (h : extended f t x y=extended f t u v) :
      extended f t x (2*x+y)=extended f t u (2*u+v) ∧
      extended f t y (x+2*y)=extended f t v (u+2*v) := by
    by_cases xy : Reach x y <;> by_cases uv : Reach u v
    · rw [onReach f t xy,onReach f t uv] at h
      obtain ⟨a,b⟩ := moves (xy.visit ht) (uv.visit ht) (Option.some.inj h)
      rw [stepA ht,stepA ht] at a
      rw [stepB ht,stepB ht] at b
      rw [onReach f t xy.A,onReach f t uv.A,onReach f t xy.B,onReach f t uv.B,a,b]
      exact ⟨rfl,rfl⟩
    · rw [onReach f t xy,offReach f t uv] at h
      contradiction
    · rw [offReach f t xy,onReach f t uv] at h
      contradiction
    · exact ⟨(offReach f t (fun h => xy (h.undoA odd))).trans
              (offReach f t (fun h => uv (h.undoA odd))).symm,
             (offReach f t (fun h => xy (h.undoB odd))).trans
              (offReach f t (fun h => uv (h.undoB odd))).symm⟩
  have stable : Stable (extended f t) := ⟨odd,fun h => (ab h).1,fun h => (ab h).2⟩
  obtain ⟨x,y,hxy,rfl⟩ := hz.lift ht
  obtain ⟨u,v,huv,rfl⟩ := hw.lift ht
  have lift : extended f t x y = extended f t u v := by
    rw [onReach f t hxy,onReach f t huv,eq]
  have hit := twoMovesForceThird stable lift
  rw [onReach f t hxy.C,onReach f t huv.C] at hit
  rw [stepC ht,stepC ht]
  exact Option.some.inj hit

#print axioms thirdTestRedundant
end ABC168

namespace ABC168
/-- Two equally large summaries can distinguish seven times as many
    possibilities together. This counts only pairs that actually occur. -/
theorem sevenfold :
    ∃ f g : Point 343 → (Fin 343 → Fin 343 → Prop),
    Compatible 7 f ∧ Compatible 7 g ∧ Count f 1176 ∧ Count g 1176 ∧
    ¬ Finer f g ∧ ¬ Finer g f ∧ Count (fun z => (f z, g z)) 8232 := by
  have ht : (172 : Fin 343)*2=1 := by decide
  have hn : 343 = 7^(2+1) := by decide
  have odd : 343%2=1 := by decide
  obtain ⟨cf,rf⟩ := allDepths (s:=1) (d:=3) ht prime7 hn (by decide) (by decide) (by decide)
  obtain ⟨cg,rg⟩ := allDepths (s:=2) (d:=2) ht prime7 hn (by decide) (by decide) (by decide)
  refine ⟨_,_,cf,cg,?_,?_,?_,?_,?_⟩
  · exact countABC (s:=0) (d:=2) odd ht prime7 hn (by decide) (by decide) rf
  · exact countABC (s:=1) (d:=1) odd ht prime7 hn (by decide) (by decide) rg
  · intro h
    have bad := (orderABC odd ht prime7 hn (by decide) (by decide) (by decide)
      (by decide) (by decide) rf rg).mp h
    omega
  · intro h
    have bad := (orderABC odd ht prime7 hn (by decide) (by decide) (by decide)
      (by decide) (by decide) rg rf).mp h
    omega
  · apply countABC (s:=1) (d:=2) odd ht prime7 hn (by decide) (by decide)
    intro x y u v hx hu
    rw [Prod.mk.injEq,rf x y u v hx hu,rg x y u v hx hu]
    constructor
    · rintro ⟨⟨_,_,_,r⟩,⟨a,b,c,_⟩⟩
      exact ⟨a,b,c,r⟩
    · rintro ⟨a,b,c,r⟩
      have lo : (7:Nat)^1 ∣ 7^2 := by decide
      have hi : (7:Nat)^2 ∣ 7^3 := by decide
      exact ⟨⟨Nat.dvd_trans lo a,Nat.dvd_trans lo b,Nat.dvd_trans lo c,r⟩,
        ⟨a,b,c,Nat.dvd_trans hi r⟩⟩
#print axioms sevenfold
end ABC168
