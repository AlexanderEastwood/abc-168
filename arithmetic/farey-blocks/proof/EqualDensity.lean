import LayerDensity
import LayerStep

/-!
Two specific local choices have equal densities in the two orientations.
A simultaneous sign flip respects their products over coprime moduli.
-/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits
open scoped Fin.CommRing

def matched (N : ℕ) [NeZero N] (x : ℝ) : Prop :=
  ∃ z : Primitive N, countDensity z = x ∧ countDensity (primitiveNeg z) = x

theorem matched_one : matched 1 1 := by
  let z : Primitive 1 := wordColumn ![0,0,0]
  have hz (x : Primitive 1) : x = z := Subtype.ext (Subsingleton.elim _ _)
  let : Unique (Primitive 1) := ⟨⟨z⟩,hz⟩
  have h := localCount_sum 1
  rw [Fintype.sum_unique] at h
  change localCount z = 1^3 at h
  refine ⟨z,?_⟩
  rw [hz (primitiveNeg z)]
  simp [countDensity,h]

variable {l m : ℕ} [NeZero l] [NeZero m]

private theorem density_mul (c : l.Coprime m) (z : Primitive (l*m)) :
    countDensity z = countDensity (primitiveCRT c z).1 * countDensity (primitiveCRT c z).2 := by
  have h : localCount z = localCount (primitiveCRT c z).1 * localCount (primitiveCRT c z).2 :=
    orientedCRT c z
  unfold countDensity
  rw [Fintype.card_congr (primitiveCRT c),Fintype.card_prod,h]
  push_cast
  ring

theorem matched_mul {x y : ℝ} (c : l.Coprime m) (hx : matched l x) (hy : matched m y) :
    matched (l*m) (x*y) := by
  obtain ⟨a,ha,ha'⟩ := hx
  obtain ⟨b,hb,hb'⟩ := hy
  refine ⟨(primitiveCRT c).symm (a,b),?_,?_⟩
  · rw [density_mul c,Equiv.apply_symm_apply]
    exact congrArg₂ (· * ·) ha hb
  · rw [density_mul c,fourNegCRT c,Equiv.apply_symm_apply]
    exact congrArg₂ (· * ·) ha' hb'

variable {p e : ℕ} [NeZero p]

theorem matched_flat (hp : p.Prime) (he : 0 < e) :
    matched (p^e) (1-(1/(p:ℝ))^2) := by
  let z : Primitive (p^e) := ⟨(1,0),(0,1),by simp [det]⟩
  refine ⟨z,?_,?_⟩ <;> simp [layer_density hp he,z,primitiveNeg]

private theorem density_generic (hp : p.Prime) (he : 0 < e) (z : Primitive (p^e))
    (hu : IsUnit z.val.2) (hv : IsUnit (z.val.2 + 1)) :
    countDensity z = baseWeight (1/(p:ℝ)) := by
  have hd : ¬ p ∣ z.val.2.val := (prime_power_unit hp he _).mp (by
    rw [Fin.cast_val_eq_self]
    exact hu)
  have hd' : ¬ p ∣ z.val.2.val + 1 := (prime_power_unit hp he _).mp (by
    rw [Nat.cast_add,Nat.cast_one,Fin.cast_val_eq_self]
    exact hv)
  rw [layer_density hp he,ite_eq_right hd,layer_ordinary he hd']

theorem matched_base (hp : p.Prime) (he : 0 < e) (h5 : 5 ≤ p) :
    matched (p^e) (baseWeight (1/(p:ℝ))) := by
  let z : Primitive (p^e) := ⟨(1,2),(0,1),by simp [det]⟩
  have hu : IsUnit (2 : Fin (p^e)) := by
    rw [← Nat.cast_ofNat,prime_power_unit hp he]
    intro hd
    have := Nat.le_of_dvd (by decide : 0 < 2) hd
    omega
  have hv : IsUnit (3 : Fin (p^e)) := by
    rw [← Nat.cast_ofNat,prime_power_unit hp he]
    intro hd
    have := Nat.le_of_dvd (by decide : 0 < 3) hd
    omega
  refine ⟨z,density_generic hp he z hu ?_,density_generic hp he (primitiveNeg z) hu.neg ?_⟩
  · change IsUnit ((2 : Fin (p^e))+1)
    rwa [show (2 : Fin (p^e)) + 1 = 3 by ring]
  · change IsUnit (-(2 : Fin (p^e))+1)
    rw [show -(2 : Fin (p^e))+1 = -1 by ring]
    exact isUnit_one.neg

end FareyProfile
#print axioms FareyProfile.matched_one
#print axioms FareyProfile.matched_mul
#print axioms FareyProfile.matched_flat
#print axioms FareyProfile.matched_base
