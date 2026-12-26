import ChartDefs

/-! Primitive normals on a square periodic grid, with no prime hypothesis. -/
noncomputable section
namespace CR
open Matrix Finset
open scoped Classical
instance {n : ℕ} : DecidablePred (@Primitive n) := fun _ => Classical.propDecidable _
abbrev Normal (n : ℕ) := {v : Grid n // Primitive v}
abbrev Bank (n : ℕ) := Matrix (Normal n) (Grid n) ℝ
abbrev Operator (n : ℕ) := Matrix (Normal n) (Normal n) ℝ
variable {n : ℕ}

def scale (u : (ZMod n)ˣ) (x : Grid n) : Grid n := (u.val*x.1,u.val*x.2)

def act (u : (ZMod n)ˣ) (v : Normal n) : Normal n :=
  ⟨scale u v.val, by
    obtain ⟨x,y,h⟩ := v.property
    refine ⟨↑u⁻¹*x,↑u⁻¹*y,?_⟩
    simp only [scale]
    linear_combination (u.val * ↑u⁻¹) * h + u.val_inv⟩

theorem scale_mul (u v : (ZMod n)ˣ) (x : Grid n) : scale u (scale v x) = scale (u*v) x := by
  simp [scale,mul_assoc]

theorem act_mul (u v : (ZMod n)ˣ) (x : Normal n) : act u (act v x) = act (u*v) x :=
  Subtype.ext (scale_mul _ _ _)

@[simp] theorem act_one (x : Normal n) : act 1 x = x := by
  apply Subtype.ext
  simp [act, scale]

theorem dot_scale (u : (ZMod n)ˣ) (v z : Grid n) :
    dot (scale u v) z = (u:ZMod n) * dot v z := by
  simp only [scale,dot]
  ring

def B (h : ZMod n) : Bank n := Matrix.of fun v z => hit h (dot v.val z)
def kernels (h : ZMod n) : Bank n := Matrix.of fun v z => K h v.val z
def perm (u : (ZMod n)ˣ) : Operator n :=
  Matrix.of fun x y => if act u x = y then 1 else 0
def side (u : (ZMod n)ˣ) : Matrix (Grid n) (Grid n) ℝ :=
  Matrix.of fun z w => if z = scale u w then 1 else 0
def flip (n : ℕ) := perm (-1 : (ZMod n)ˣ)
def symBank (h : ZMod n) : Bank n := (1/2:ℝ) • (B h + B (-h))

variable [NeZero n]
def mean (n : ℕ) [NeZero n] : Operator n :=
  (Fintype.card (ZMod n)ˣ : ℝ)⁻¹ • ∑ u, perm u
def center (h : ZMod n) : Bank n := mean n * B h

theorem perm_apply {X : Type} (u : (ZMod n)ˣ) (A : Matrix (Normal n) X ℝ)
    (v : Normal n) (z : X) : (perm u * A) v z = A (act u v) z := by
  simp [perm,mul_apply,ite_mul]

theorem perm_mul (u v : (ZMod n)ˣ) : perm u * perm v = perm (v*u) := by
  ext x y
  rw [perm_apply]
  simp only [perm,of_apply,act_mul]

theorem flip_invol (n : ℕ) [NeZero n] : flip n * flip n = 1 := by
  unfold flip
  rw [perm_mul,neg_mul_neg,one_mul]
  ext x y
  simp [perm,Matrix.one_apply]

theorem perm_B (u : (ZMod n)ˣ) (h : ZMod n) : perm u * B h = B h * side u := by
  ext v z
  rw [perm_apply]
  have eq : dot v.val (scale u z) = dot (scale u v.val) z := by simp [dot,scale]; ring
  simp [side,B,mul_apply,mul_ite,eq,act]

theorem flip_B (h : ZMod n) : flip n * B h = B (-h) := by
  ext v z
  rw [flip,perm_apply]
  simp [B,act,dot_scale,hit,neg_eq_iff_eq_neg]
end CR
