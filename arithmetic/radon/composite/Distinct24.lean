import Combine
import LocalTrace

/-!
# Distinct measurements at unit lag

Two primitive normals yield identical functions exactly when they differ
by a simultaneous sign. One- and two-pixel binary images suffice to test
the equality. The general result applies whenever 1 and -1 differ.
-/

namespace CR
open Matrix Finset
variable {n : ℕ} [NeZero n]

theorem binary_row_eq {h : ZMod n} {w v : Normal n}
    (eq : binaryEnergy h w = binaryEnergy h v) :
    (kernels h).row w = (kernels h).row v := by
  apply sub_eq_zero.mp
  apply recover_binary
  · intro z
    simp only [Pi.sub_apply,row_even]
  · intro x
    rw [map_sub,Pi.sub_apply,← energy_expansion,← energy_expansion,sub_eq_zero]
    exact congrFun eq x

theorem row_unit_sign (hs : (1 : ZMod n) ≠ -1) {w v : Normal n}
    (eq : (kernels (1:ZMod n)).row w = (kernels 1).row v) :
    w = v ∨ w = act (-1) v := by
  have h1 : (1 : ZMod n) ≠ 0 := by
    intro h
    exact hs (by rw [h,neg_zero])
  have h2 : (0 : ZMod n) ≠ -1 := (neg_ne_zero.mpr h1).symm
  have hk (z : Grid n) : K 1 w.val z = K 1 v.val z := congrFun eq z
  let z : Grid n := (-v.val.2,v.val.1)
  have hv : dot v.val z = 0 := by dsimp [dot,z]; ring
  have hw : dot w.val z = 0 := by
    have hz := hk z
    by_contra h
    simp only [K,hit,hv,h,h1.symm,h2,ite_true,ite_false] at hz
    split_ifs at hz <;> norm_num at hz
  have hd : det v.val w.val = 0 := by
    dsimp [dot,z] at hw
    unfold det
    linear_combination hw
  obtain ⟨u,hu⟩ := (det_iff v.property w.property).mp hd
  have he : w = act u v := Subtype.ext hu
  obtain ⟨a,b,hab⟩ := v.property
  have ha : dot v.val (a,b) = 1 := by
    dsimp [dot]
    linear_combination hab
  have hu1 : u.val = 1 ∨ u.val = -1 := by
    have ht := hk (a,b)
    rw [he] at ht
    change K 1 (scale u v.val) (a,b) = _ at ht
    simp only [K,hit,dot_scale,ha,mul_one,h1,hs,ite_true,ite_false] at ht
    by_contra! t
    rw [ite_eq_right t.1,ite_eq_right t.2] at ht
    split_ifs at ht <;> norm_num at ht
  rcases hu1 with hp | hm
  · have e : u = 1 := Units.ext hp
    left
    rw [he,e,act_one]
  · have e : u = -1 := Units.ext (by rw [Units.val_neg,Units.val_one]; exact hm)
    right
    rw [he,e]

theorem energy_neg (h : ZMod n) (v : Normal n) : energy h (act (-1) v) = energy h v := by
  rw [energy_expansion,energy_expansion]
  congr 1
  funext z
  change K h (scale (-1) v.val) z = K h v.val z
  simp only [K,hit,dot_scale,Units.val_neg,Units.val_one,neg_one_mul,neg_eq_iff_eq_neg,
    neg_neg,neg_zero]
  ring

theorem energy_unit_iff (hs : (1 : ZMod n) ≠ -1) (w v : Normal n) :
    energy 1 w = energy 1 v ↔ w = v ∨ w = act (-1) v := by
  constructor
  · intro h
    apply row_unit_sign hs
    apply binary_row_eq
    funext x
    exact congrFun h x.val
  · rintro (rfl|rfl)
    · rfl
    · exact energy_neg _ _

theorem binaryEnergy_unit_iff (hs : (1 : ZMod n) ≠ -1) (w v : Normal n) :
    binaryEnergy 1 w = binaryEnergy 1 v ↔ w = v ∨ w = act (-1) v := by
  constructor
  · exact fun h => row_unit_sign hs (binary_row_eq h)
  · intro h
    funext x
    exact congrFun ((energy_unit_iff hs w v).mpr h) x.val

theorem unit_fiber_count (hs : (1 : ZMod n) ≠ -1) {X : Type*} (f : Normal n → X)
    (eq : ∀ w v, f w = f v ↔ w = v ∨ w = act (-1) v) :
    Fintype.card (Normal n) = (Set.range f).ncard * 2 := by
  classical
  have pair (b : X) (hb : b ∈ univ.image f) :
      (univ.filter fun w => f w = b).card = 2 := by
    obtain ⟨v,_,rfl⟩ := mem_image.mp hb
    have e : (univ.filter fun w => f w = f v) = {v,act (-1) v} := by
      ext w
      simp only [mem_filter,mem_univ,true_and,eq,mem_insert,mem_singleton]
    rw [e]
    apply Finset.card_pair
    intro h
    have hu : (1 : (ZMod n)ˣ) = -1 :=
      free_action v ((act_one v).trans h)
    exact hs (by simpa only [Units.val_neg,Units.val_one] using congrArg Units.val hu)
  have count := Finset.card_eq_sum_card_image f univ
  rw [card_univ,Finset.sum_congr rfl pair,Finset.sum_const,smul_eq_mul] at count
  have nr : (Set.range f).ncard = (univ.image f).card := by
    rw [← Set.ncard_coe_finset,Finset.coe_image,Finset.coe_univ,Set.image_univ]
  rw [nr,count]

theorem normal24 : Fintype.card (Normal 24) = 384 := by
  have a := normal_card (by decide : Nat.Prime 2) (by decide : 1 ≤ 3)
  have b := normal_card (by decide : Nat.Prime 3) (by decide : 1 ≤ 1)
  norm_num [size] at a b
  have h8 : Fintype.card (Normal 8) = 48 := by exact_mod_cast a
  have h3 : Fintype.card (Normal 3) = 8 := by exact_mod_cast b
  change Fintype.card (Normal (8*3)) = 384
  rw [Fintype.card_congr (normEq (by decide : Nat.Coprime 8 3)),Fintype.card_prod,h8,h3]

theorem distinct24 : (Set.range (energy (1 : ZMod 24))).ncard = 192 := by
  have h := unit_fiber_count (by decide : (1:ZMod 24) ≠ -1)
    (energy 1) (energy_unit_iff (by decide))
  rw [normal24] at h
  omega

theorem binary_distinct24 : (Set.range (binaryEnergy (1 : ZMod 24))).ncard = 192 := by
  have h := unit_fiber_count (by decide : (1:ZMod 24) ≠ -1)
    (binaryEnergy 1) (binaryEnergy_unit_iff (by decide))
  rw [normal24] at h
  omega

end CR

#print axioms CR.distinct24
#print axioms CR.binary_distinct24
