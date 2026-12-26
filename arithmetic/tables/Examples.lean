import PrimeABC

namespace ABC168
theorem threeMoves : Reach (7 : Fin 49) 15 := by
  exact Reach.B (Reach.A (Reach.A (Reach.seed (n := 49))))

theorem impossiblePair : ¬ Reach (7 : Fin 49) 14 := by
  rw [reach_iff (p:=7) (k:=1) (by decide) prime7 (by decide)]
  decide

theorem fullPositions : Count (fun x : Point 49 => x) 1176 := by
  apply countABC (p:=7) (s:=1) (d:=1) (k:=1) (t:=(25 : Fin 49)) (by decide) (by decide) prime7 (by decide) (by decide) (by decide)
  intro x y u v hx hu
  have h := realizes (p:=7) (k:=1) (s:=2) (d:=2) (t:=(25 : Fin 49))
    (by decide) prime7 (by decide) (by decide) (by decide) x y u v hx hu
  constructor
  · intro eq
    exact h.mp (congrArg _ eq)
  · rintro ⟨h₁,h₂,h₃,_⟩
    have e : ∀ a b : Fin 49, 7^2 ∣ (a-b).val → a=b := by
      intro a b hab
      have hlt := (a-b).isLt
      have z : (a-b).val = 0 := by omega
      have eq : a-b = 0 := Fin.ext z
      grind
    unfold F
    exact Prod.ext (e _ _ h₁) (Prod.ext (e _ _ h₂) (e _ _ h₃))

#print axioms threeMoves
#print axioms impossiblePair
#print axioms fullPositions
end ABC168
