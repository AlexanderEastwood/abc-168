import Isolate

/-! Folding identities and an explicit linear decoder for integer or real intensities. -/
namespace Radon343
open Spatial
def red : Z →+* ZMod 49 := ZMod.castHom (by decide : 49 ∣ 343) (ZMod 49)
def small (b : Fin 3) := (↑(7*(b.val+1)) : ZMod 49)

private theorem redlag (b : Fin 3) (j : Fin 7) : red (lag b j) = small b := by
  simp only [lag, Nat.cast_add, Nat.cast_mul, map_add, map_mul, map_natCast, small]
  rw [show (↑(49:ℕ) : ZMod 49) = 0 by decide]
  simp

private theorem which (t : Z) (b : Fin 3) (hh : red t = small b) :
    ∃ j : Fin 7, t = lag b j := by
  have htv : red t = (↑t.val : ZMod 49) := by
    rw [← map_natCast red, ZMod.natCast_zmod_val]
  rw [htv, small] at hh
  have eq := congrArg ZMod.val hh
  rw [ZMod.val_natCast, ZMod.val_natCast] at eq
  have ht : t.val < 343 := ZMod.val_lt t
  refine ⟨⟨t.val / 49, by omega⟩, ?_⟩
  apply ZMod.val_injective
  rw [lagval]
  dsimp
  omega

private theorem sumHit (t : Z) (b : Fin 3) :
    ∑ j, δ (t - lag b j) = if red t = small b then 1 else 0 := by
  by_cases h : red t = small b
  · obtain ⟨j,rfl⟩ := which t b h
    rw [ite_eq_left h]
    simp [δ, sub_eq_zero, lag_inj]
  · rw [ite_eq_right h]
    apply Finset.sum_eq_zero
    intro j _
    have ne : t ≠ lag b j := by
      rintro rfl
      exact h (redlag b j)
    simp [δ, sub_eq_zero, ne]

private def F (r : ZMod 49) (b : Fin 3) : ℝ :=
  (if r = small b then 1 else 0) + (if -r = small b then 1 else 0)

private theorem sumK (b : Fin 3) (t : Z) :
    ∑ j, K (lag b j) t = 14 * δ t - F (red t) b := by
  have e (j : Fin 7) : δ (t + lag b j) = δ ((-t) - lag b j) := by
    rw [show -t-lag b j = -(t+lag b j) by abel]
    simp only [δ, neg_eq_zero]
  simp only [K, Finset.sum_sub_distrib, e, sumHit, map_neg, Finset.sum_const,
    Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, F]
  push_cast
  ring

private theorem redproj (d : Dir) (l : Fin 7) (z : G) :
    red (proj d l z) = red (proj d 0 z) := by
  have h : red 49 = 0 := by
    have m := map_natCast red 49
    rw [show (↑(49:ℕ) : ZMod 49) = 0 by decide] at m
    exact m
  cases d <;> simp only [proj,dot,map_add,map_mul,h,zero_mul,add_zero]

theorem folded (d : Dir) (l : Fin 7) (b : Fin 3) :
    (∑ j, row (d,l,b,j)) - (∑ j, row (d,l,0,j)) =
    (∑ j, row (d,0,b,j)) - (∑ j, row (d,0,0,j)) := by
  funext z
  simp only [Pi.sub_apply, Finset.sum_apply, row, sumK, redproj d l]
  ring

theorem energy_contrast (d : Dir) (l : Fin 7) (b : Fin 3) :
    (∑ j, energy (d,l,b,j)) - (∑ j, energy (d,l,0,j)) =
    (∑ j, energy (d,0,b,j)) - (∑ j, energy (d,0,0,j)) := by
  simpa only [map_sub, map_sum, ← expansion] using congrArg liftK (folded d l b)

theorem restore (d : Dir) (l : Fin 7) (b : Fin 3) :
    energy (d,l,b,6) =
    (∑ j, energy (d,l,0,j)) + (∑ j, energy (d,0,b,j)) -
    (∑ j, energy (d,0,0,j)) -
    ∑ j ∈ Finset.univ.erase (6 : Fin 7), energy (d,l,b,j) := by
  have eq := energy_contrast d l b
  rw [← Finset.sum_erase_add _ _ (Finset.mem_univ (6 : Fin 7))] at eq
  rw [sub_eq_iff_eq_add] at eq
  rw [eq_sub_iff_add_eq,add_comm,eq]
  abel
end Radon343
