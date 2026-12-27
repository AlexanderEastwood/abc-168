import Plateau

/-! The least positive exponent at which the distance stops increasing.
Equality in the real threshold belongs to the plateau. -/
noncomputable section
namespace FareyProfile

def firstCap (F h : ℝ) : ℕ := max 1 ⌈2/F-h⌉₊

theorem firstCap_pos (F h : ℝ) : 0 < firstCap F h :=
  lt_of_lt_of_le Nat.zero_lt_one (le_max_left _ _)

theorem firstCap_le {F h : ℝ} {e : ℕ} (hf : 0 < F) (he : 0 < e) :
    firstCap F h ≤ e ↔ 2 ≤ ((e:ℝ)+h)*F := by
  rw [firstCap,max_le_iff,and_iff_right (show 1 ≤ e from he),Nat.ceil_le,
    sub_le_iff_le_add,div_le_iff₀ hf]

theorem lt_firstCap {F h : ℝ} {e : ℕ} (hf : 0 < F) (he : 0 < e) :
    e < firstCap F h ↔ ((e:ℝ)+h)*F < 2 :=
  lt_iff_lt_of_le_iff_le (firstCap_le hf he)

theorem firstCap_round {F h : ℝ} (hpos : 0 < 2/F-h) :
    2/F-h ≤ (firstCap F h:ℝ) ∧ (firstCap F h:ℝ) < 2/F-h+1 := by
  have hceil : 1 ≤ ⌈2/F-h⌉₊ := Nat.ceil_pos.mpr hpos
  rw [firstCap,max_eq_right hceil]
  exact ⟨Nat.le_ceil _, Nat.ceil_lt_add_one hpos.le⟩

variable {p N e : ℕ} [NeZero p] [NeZero N]

theorem product_strict_firstCap (hp : p.Prime) (ho : 2 < p) (he : 0 < e)
    (cop : p.Coprime N) (hN : Odd N) :
    distance (p^e*N) 3 < distance (p^(e+1)*N) 3 ↔
      e < firstCap (floorDensity (p*N)) (liftOffset N) := by
  rw [product_test hp ho he cop hN,lt_firstCap (floor_bounds _).1 he]

theorem product_tie_firstCap (hp : p.Prime) (ho : 2 < p) (he : 0 < e)
    (cop : p.Coprime N) (hN : Odd N) :
    distance (p^e*N) 3 = distance (p^(e+1)*N) 3 ↔
      firstCap (floorDensity (p*N)) (liftOffset N) ≤ e := by
  rw [product_tie hp ho he cop hN,firstCap_le (floor_bounds _).1 he]

theorem firstCap_plateau (hp : p.Prime) (ho : 2 < p) (cop : p.Coprime N) (hN : Odd N) :
    let E := firstCap (floorDensity (p*N)) (liftOffset N)
    ∀ j : ℕ, distance (p^E*N) 3 = distance (p^(E+j)*N) 3 := by
  intro E
  have hE : 0 < E := firstCap_pos _ _
  exact first_tie_permanent hp ho hE cop hN
    ((product_tie_firstCap hp ho hE cop hN).mpr le_rfl)

end FareyProfile
#print axioms FareyProfile.firstCap_pos
#print axioms FareyProfile.firstCap_le
#print axioms FareyProfile.lt_firstCap
#print axioms FareyProfile.firstCap_round
#print axioms FareyProfile.product_strict_firstCap
#print axioms FareyProfile.product_tie_firstCap
#print axioms FareyProfile.firstCap_plateau
