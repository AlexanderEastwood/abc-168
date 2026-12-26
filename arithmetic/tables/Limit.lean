import Compression

namespace ABC168

def scale343 := cell 7 2 2 (172 : Fin 343)
def bearing343 := cell 7 1 3 (172 : Fin 343)
def both343 (z : Point 343) := (scale343 z, bearing343 z)

theorem jointReading : Reads 7 2 3 (172 : Fin 343) both343 := by
  have ht : (172 : Fin 343)*2=1 := by decide
  have hn : 343 = 7^(2+1) := by decide
  have r := realizes (s:=2) (d:=2) ht prime7 hn (by decide) (by decide)
  have b := realizes (s:=1) (d:=3) ht prime7 hn (by decide) (by decide)
  intro x y u v hx hu
  unfold both343 scale343 bearing343
  rw [Prod.mk.injEq, r x y u v hx hu,b x y u v hx hu]
  constructor
  · rintro ⟨⟨a,c,e,_⟩,⟨_,_,_,l⟩⟩
    exact ⟨a,c,e,l⟩
  · rintro ⟨a,c,e,l⟩
    have lo : (7:Nat)^1 ∣ 7^2 := by decide
    have hi : (7:Nat)^2 ∣ 7^3 := by decide
    exact ⟨⟨a,c,e,Nat.dvd_trans hi l⟩,
      ⟨Nat.dvd_trans lo a,Nat.dvd_trans lo c,Nat.dvd_trans lo e,l⟩⟩

theorem jointSize : Count both343 8232 := by
  exact countABC (s:=1) (d:=2) (k:=2) (by decide) (t:=(172 : Fin 343))
    (by decide) prime7 (by decide) (by decide) (by decide) jointReading

/-- A third compatible label cannot further distinguish the visited states
    unless it has at least 57,624 attained values. This bound applies
    to every finite candidate below full size. -/
theorem saturated {Y : Type} {f : Point 343 → Y} {m : Nat}
    (cf : Compatible 7 f) (size : Count f m) (small : m < 57624) : Finer both343 f := by
  have ht : (172 : Fin 343)*2=1 := by decide
  have hn : 343 = 7^(2+1) := by decide
  have odd : 343%2=1 := by decide
  obtain ⟨s,d,sd,hi,R,C,_⟩ := completeABC odd ht prime7 hn cf
  have bound := count_le C size
  have low : s ≤ 1 := by
    apply Classical.byContradiction
    intro bad
    have es : s = 2 := by omega
    have ed : d = 2 := by omega
    rw [es,ed] at bound
    change 57624 ≤ m at bound
    omega
  exact (orderABC odd ht prime7 hn (by decide) (by decide) (by decide)
    (by omega) (by omega) jointReading R).mpr ⟨by omega,by omega⟩

theorem allPositions : Count (fun x : Point 343 => x) 57624 := by
  apply countABC (p:=7) (s:=2) (d:=2) (k:=2) (t:=(172 : Fin 343)) (by decide) (by decide) prime7 (by decide) (by decide) (by decide)
  intro x y u v hx hu
  have h := realizes (p:=7) (k:=2) (s:=3) (d:=3) (t:=(172 : Fin 343))
    (by decide) prime7 (by decide) (by decide) (by decide) x y u v hx hu
  constructor
  · intro eq
    exact h.mp (congrArg _ eq)
  · rintro ⟨h₁,h₂,h₃,_⟩
    have e : ∀ a b : Fin 343, 7^3 ∣ (a-b).val → a=b := by
      intro a b hab
      have hlt := (a-b).isLt
      have z : (a-b).val = 0 := by omega
      have eq : a-b = 0 := Fin.ext z
      grind
    unfold F
    exact Prod.ext (e _ _ h₁) (Prod.ext (e _ _ h₂) (e _ _ h₃))

#print axioms jointReading
#print axioms jointSize
#print axioms saturated
#print axioms allPositions
end ABC168
