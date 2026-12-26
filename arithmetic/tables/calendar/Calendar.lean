import Std

/-!
Year residues for a 400-year cycle. These statements cover decimal updates
and the size of two ordinary residue tables. They assume a target period of
400. Calendar conventions, real data and a parser are separate checks.
-/
namespace Calendar

def recovers (a b : Nat) :=
  ∀ x y : Nat, x % a = y % a → x % b = y % b → x % 400 = y % 400

abbrev period (a : Nat) := a ∣ 400

theorem digit (x m d : Nat) : ((x%m)*10+d)%m = (x*10+d)%m := by
  rw [Nat.add_mod, Nat.mul_mod, Nat.mod_mod]
  rw [Nat.add_mod (x*10) d m,Nat.mul_mod x 10 m]

theorem shared (x : Nat) : x % 16 % 4 = x % 4 ∧ x % 100 % 4 = x % 4 := by
  omega

theorem exact16_100 : recovers 16 100 := by
  intro x y u v
  omega

theorem exact16_25 : recovers 16 25 := by
  intro x y u v
  omega

/- The only possible divisors are those of 400. The split below distinguishes
    which of the necessary factors 16 and 25 are supplied by one register. -/
set_option maxRecDepth 8000 in
set_option maxHeartbeats 3000000 in
private theorem cases400 (a : Nat) (ha : period a) :
    (a ∣ 200 ∨ 16 ≤ a) ∧ (a ∣ 80 ∨ (25 ≤ a ∧ (4 ∣ a → 100 ≤ a))) ∧
    (a ∣ 200 ∨ a ∣ 80 ∨ 400 ≤ a) := by
  have check : ∀ i : Fin 401, i.val ∣ 400 →
      (i.val ∣ 200 ∨ 16 ≤ i.val) ∧
      (i.val ∣ 80 ∨ (25 ≤ i.val ∧ (4 ∣ i.val → 100 ≤ i.val))) ∧
      (i.val ∣ 200 ∨ i.val ∣ 80 ∨ 400 ≤ i.val) := by decide
  have small : a ≤ 400 := Nat.le_of_dvd (by decide) ha
  exact check ⟨a,by omega⟩ ha

private theorem witness {a b z : Nat} (works : recovers a b) (hz : 0 < z) (lt : z < 400) :
    ¬ (a ∣ z ∧ b ∣ z) := by
  rintro ⟨l,r⟩
  have bad := works z 0 (by rw [Nat.zero_mod]; exact Nat.mod_eq_zero_of_dvd l)
    (by rw [Nat.zero_mod]; exact Nat.mod_eq_zero_of_dvd r)
  rw [Nat.mod_eq_of_lt lt, Nat.zero_mod] at bad
  omega

theorem minima {a b : Nat} (ha : period a) (hb : period b) (works : recovers a b) :
    41 ≤ a+b ∧ (4 ∣ a → 4 ∣ b → 116 ≤ a+b) := by
  have n200 := witness (z:=200) works (by decide) (by decide)
  have n80 := witness (z:=80) works (by decide) (by decide)
  have u := cases400 a ha
  have v := cases400 b hb
  grind

theorem attained :
    period 16 ∧ period 25 ∧ period 100 ∧
    recovers 16 25 ∧ 16+25=41 ∧
    recovers 16 100 ∧ 4 ∣ (16:Nat) ∧ 4 ∣ (100:Nat) ∧ 16+100=116 :=
  ⟨by decide,by decide,by decide,exact16_25,rfl,exact16_100,by decide,by decide,rfl⟩

#print axioms digit
#print axioms shared
#print axioms exact16_100
#print axioms exact16_25
#print axioms minima
#print axioms attained
end Calendar
