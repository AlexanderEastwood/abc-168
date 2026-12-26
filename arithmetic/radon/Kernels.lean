import Spatial
import Mathlib

/-!
Periodic projections on the 343 by 343 torus.
All sums, including the lag and direction indices, are finite.
-/
namespace Radon343
open Spatial
abbrev Z := ZMod 343
abbrev G := Z × Z
abbrev I := G → ℝ
abbrev Key := Dir × Fin 7 × Fin 3 × Fin 7

def lag (b : Fin 3) (j : Fin 7) : Z := ↑(7*(b.val+1)+49*j.val)
def δ (t : Z) : ℝ := if t = 0 then 1 else 0
def K (h t : Z) : ℝ := 2 * δ t - δ (t-h) - δ (t+h)
def proj (d : Dir) (l : Fin 7) (z : G) : Z := dot d l z.1 z.2
def row (i : Key) (z : G) : ℝ := K (lag i.2.2.1 i.2.2.2) (proj i.1 i.2.1 z)
def bin (d : Dir) (l : Fin 7) (x : I) (s : Z) : ℝ :=
  ∑ z, x z * δ (s - proj d l z)
def energy (i : Key) (x : I) : ℝ :=
  ∑ s, (bin i.1 i.2.1 x (s + lag i.2.2.1 i.2.2.2) - bin i.1 i.2.1 x s)^2

def liftK : I →ₗ[ℝ] (I → ℝ) where
  toFun k x := ∑ z : G, ∑ w : G, x z * x w * k (z-w)
  map_add' := by intros; ext; simp only [Pi.add_apply, mul_add, Finset.sum_add_distrib]
  map_smul' := by
    intros a k
    ext x
    simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro z _
    apply Finset.sum_congr rfl
    intro w _
    ring

private theorem proj_sub (d : Dir) (l : Fin 7) (z w : G) :
    proj d l (z-w) = proj d l z - proj d l w := by
  cases d <;> simp only [proj, dot, Prod.fst_sub, Prod.snd_sub] <;> ring

def diff (h a s : Z) := δ (s - (a-h)) - δ (s-a)

private theorem sample (a : Z) (f : Z → ℝ) : ∑ s, δ (s-a) * f s = f a := by
  simp [δ, sub_eq_zero, ite_mul]

private theorem diff_dot (h a b : Z) :
    ∑ s, diff h a s * diff h b s = K h (a-b) := by
  change (∑ s, (δ (s - (a-h)) - δ (s-a)) * diff h b s) = _
  simp only [sub_mul, Finset.sum_sub_distrib, sample]
  unfold diff K
  rw [show a-h-(b-h) = a-b by abel, show a-h-b = a-b-h by abel,
      show a-(b-h)=a-b+h by abel]
  ring

private theorem bin_diff (d : Dir) (l : Fin 7) (x : I) (h s : Z) :
    bin d l x (s+h) - bin d l x s = ∑ z, x z * diff h (proj d l z) s := by
  unfold bin
  rw [← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro z _
  rw [diff, mul_sub, show s+h-proj d l z = s-(proj d l z-h) by abel]

theorem expansion (i : Key) : energy i = liftK (row i) := by
  funext x
  rcases i with ⟨d,l,b,j⟩
  simp only [energy, bin_diff, sq, Finset.sum_mul, Finset.mul_sum]
  simp only [liftK, LinearMap.coe_mk, AddHom.coe_mk, row]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro z _
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro w _
  rw [proj_sub, ← diff_dot, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro s _
  ring

theorem row_even (i : Key) (z : G) : row i (-z) = row i z := by
  rcases i with ⟨d,l,b,j⟩
  have e : proj d l (-z) = -proj d l z := by
    cases d <;> simp only [proj, dot, Prod.fst_neg, Prod.snd_neg] <;> ring
  simp only [row,K,e]
  have hn (t : Z) : δ (-t) = δ t := by simp [δ]
  rw [hn, show -proj d l z - lag b j = -(proj d l z + lag b j) by abel,
    show -proj d l z + lag b j = -(proj d l z - lag b j) by abel, hn, hn]
  ring

def spike (a : G) : I := fun z => if z=a then 1 else 0

private theorem one (k : I) : liftK k (spike 0) = k 0 := by
  simp only [liftK, LinearMap.coe_mk, AddHom.coe_mk]
  simp [spike, ite_mul, mul_ite]

private theorem two (k : I) (a : G) :
    liftK k (spike a + spike 0) = k 0 + k a + (k (-a)+k 0) := by
  simp only [liftK, LinearMap.coe_mk, AddHom.coe_mk, Pi.add_apply]
  simp [spike, add_mul, mul_add, Finset.sum_add_distrib, ite_mul, mul_ite]; ring

theorem recover_even (k : I) (e : ∀ z, k (-z) = k z) (h : liftK k = 0) : k = 0 := by
  have h0 := one k
  rw [h] at h0
  funext a
  have ha := two k a
  rw [h, e] at ha
  simp only [Pi.zero_apply] at h0 ha ⊢
  linarith
end Radon343
