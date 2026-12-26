import Limit
namespace ABC168

/-- A component with fewer than 2352 states cannot have more than
two extra digits of precision in total. Fewer than 1176 permits only one. -/
private theorem component {Y : Type} {f : Point 343 → Y} {m : Nat}
    (cf : Compatible 7 f) (size : Count f m) (small : m < 2352) :
    (Finer scale343 f ∨ Finer bearing343 f) ∧
    (m < 1176 → Finer scale343 f ∧ Finer bearing343 f) := by
  have ht : (172 : Fin 343)*2=1 := by decide
  have hn : 343 = 7^(2+1) := by decide
  have odd : 343%2=1 := by decide
  obtain ⟨s,d,sd,hi,R,C,_⟩ := completeABC odd ht prime7 hn cf
  have bound := count_le C size
  have sr : Reads 7 2 2 (172 : Fin 343) scale343 :=
    realizes ht prime7 hn (by decide) (by decide)
  have br : Reads 7 1 3 (172 : Fin 343) bearing343 :=
    realizes ht prime7 hn (by decide) (by decide)
  have hs := orderABC odd ht prime7 hn (by decide) (by decide) (by decide)
    (by omega) (by omega) sr R
  have hb := orderABC odd ht prime7 hn (by decide) (by decide) (by decide)
    (by omega) (by omega) br R
  rw [hs,hb]
  have cases : (s=0 ∧ d=0) ∨ (s=0 ∧ d=1) ∨ (s=0 ∧ d=2) ∨
    (s=1 ∧ d=1) ∨ (s=1 ∧ d=2) ∨ (s=2 ∧ d=2) := by omega
  rcases cases with ⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;>
    simp [labelCount] at bound ⊢ <;> omega

private theorem directionalLoss : ¬ Finer scale343 both343 ∧ ¬ Finer bearing343 both343 := by
  have ht : (172 : Fin 343)*2=1 := by decide
  have hn : 343 = 7^(2+1) := by decide
  have odd : 343%2=1 := by decide
  have sr : Reads 7 2 2 (172 : Fin 343) scale343 :=
    realizes ht prime7 hn (by decide) (by decide)
  have br : Reads 7 1 3 (172 : Fin 343) bearing343 :=
    realizes ht prime7 hn (by decide) (by decide)
  rw [orderABC odd ht prime7 hn (by decide) (by decide) (by decide)
        (by decide) (by decide) sr jointReading,
      orderABC odd ht prime7 hn (by decide) (by decide) (by decide)
        (by decide) (by decide) br jointReading]
  decide

private theorem pairFiner {Y Z T : Type} {f : Point 343 → Y} {g : Point 343 → Z}
    {a : Point 343 → T} (af : Finer a f) (ag : Finer a g)
    (sufficesPair : Finer (fun z => (f z,g z)) both343) : Finer a both343 :=
  fun x y u v h => sufficesPair x y u v (Prod.ext (af x y u v h) (ag x y u v h))

/-- Any two deterministic readouts, each retaining the base triple mod 7,
    that together recover both343 must have at least 2352 attained labels
    in total. Cross-coupled or arithmetic implementations are outside this model. -/
theorem minimumRows {Y Z : Type} {f : Point 343 → Y} {g : Point 343 → Z} {m n : Nat}
    (cf : Compatible 7 f) (cg : Compatible 7 g)
    (nf : Count f m) (ng : Count g n)
    (recover : Finer (fun z => (f z,g z)) both343) : 2352 ≤ m+n := by
  apply Classical.byContradiction
  intro bad
  obtain ⟨a,b⟩ := component cf nf (by omega)
  obtain ⟨c,d⟩ := component cg ng (by omega)
  obtain ⟨s,t⟩ := directionalLoss
  rcases (show m < 1176 ∨ n < 1176 by omega) with h|h
  · rcases c with l|r
    · exact s (pairFiner (b h).1 l recover)
    · exact t (pairFiner (b h).2 r recover)
  · rcases a with l|r
    · exact s (pairFiner l (d h).1 recover)
    · exact t (pairFiner r (d h).2 recover)

theorem attained :
    Compatible 7 scale343 ∧ Compatible 7 bearing343 ∧
    Count scale343 1176 ∧ Count bearing343 1176 ∧
    Finer (fun z => (scale343 z, bearing343 z)) both343 := by
  have ht : (172 : Fin 343)*2=1 := by decide
  have hn : 343 = 7^(2+1) := by decide
  have odd : 343%2=1 := by decide
  obtain ⟨cf,rf⟩ := allDepths (s:=2) (d:=2) ht prime7 hn (by decide) (by decide) (by decide)
  obtain ⟨cg,rg⟩ := allDepths (s:=1) (d:=3) ht prime7 hn (by decide) (by decide) (by decide)
  exact ⟨cf,cg,countABC (s:=1) (d:=1) odd ht prime7 hn (by decide) (by decide) rf,
    countABC (s:=0) (d:=2) odd ht prime7 hn (by decide) (by decide) rg,fun _ _ _ _ h => h⟩

/-- One row per attained label. Against the single joint table, the
    compatible split saves exactly five sevenths of its rows. -/
theorem savings343 :
    Count both343 8232 ∧ Count scale343 1176 ∧ Count bearing343 1176 ∧
    1176 + 1176 = 2352 ∧ (8232 - 2352) * 7 = 8232 * 5 :=
  ⟨jointSize, attained.2.2.1, attained.2.2.2.1, rfl, rfl⟩

#print axioms savings343
#print axioms minimumRows
#print axioms attained
end ABC168
