import LayerModel

/-! The change in the mean of an arbitrary nonlinear test is confined to
the last divisibility layer. The two new branches have weights 1-r and r. -/
noncomputable section
namespace FareyProfile
open Finset

theorem layer_ordinary {p z e : ℕ} (he : 0 < e) (h : ¬ p ∣ z) (b c : ℝ) :
    layer p z e b c = b := by
  have hn (j : ℕ) (hj : j ≠ 0) : ¬ p^j ∣ z :=
    fun hd => h ((dvd_pow_self p hj).trans hd)
  rw [layer,ite_eq_right (hn e he.ne'),add_zero,sum_eq_single_of_mem 0 (mem_range.mpr he)]
  · simp
  · intro k _ hk
    exact ite_eq_right (hn k hk)

theorem layer_change (g : ℝ → ℝ) (r b c : ℝ) {e : ℕ} (he : 0 < e) :
    layerMean g r b c e - layerMean g r b c (e+1) =
    r^e/(1-r^2) * (g ((e:ℝ)*b+c) -
      ((1-r)*g (((e:ℝ)+1)*b) + r*g (((e:ℝ)+1)*b+c))) := by
  have h : ((e:ℝ)+1)*b = (e:ℝ)*b+b := by ring
  rw [layerMean,layerMean,sum_range_succ,layerWeight,ite_eq_right he.ne',
    layerWeight,ite_eq_right (Nat.succ_ne_zero _)]
  simp only [deltaTest,Nat.cast_add,Nat.cast_one,h,pow_succ]
  ring

def layerPair (F : ℝ → ℝ → ℝ) (r b c : ℝ) (e : ℕ) :=
  F b b + r/(1+r)*(F c c-F b b) +
    layerMean (fun t => F t b) r b c e + layerMean (F b) r b c e

theorem layer_pair_change (F : ℝ → ℝ → ℝ) (r b c : ℝ) {e : ℕ} (he : 0 < e) :
    let L := ((e:ℝ)+1)*b
    let M := (e:ℝ)*b+c
    let H := L+c
    layerPair F r b c e - layerPair F r b c (e+1) =
      r^e/(1-r^2) * (F M b - ((1-r)*F L b+r*F H b) +
       (F b M - ((1-r)*F b L+r*F b H))) := by
  dsimp only [layerPair]
  rw [mul_add (r^e/(1-r^2)) (F _ b - _),← layer_change (fun t => F t b) r b c he,
    ← layer_change (F b) r b c he]
  ring

end FareyProfile
#print axioms FareyProfile.layer_ordinary
#print axioms FareyProfile.layer_change
#print axioms FareyProfile.layer_pair_change
