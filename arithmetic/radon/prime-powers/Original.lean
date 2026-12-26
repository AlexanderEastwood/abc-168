import Images
import Normalize

/-!
The original bank has one fixed lag, p^r times any prescribed unit.
Both normalizations preserve the entire family of measurement functions.
-/
namespace PPR
variable {p r s : ℕ} [NeZero p]
abbrev Primitive (p r s : ℕ) := {v : Grid p r s // IsUnit v.1 ∨ IsUnit v.2}

def line (v : Grid p r s) (x : Image p r s) (t : RingN p r s) : ℝ :=
  ∑ z, x z * hit (v.1*z.1 + v.2*z.2) t

def raw (v : Grid p r s) (h : RingN p r s) (x : Image p r s) : ℝ :=
  ∑ t, (line v x (t+h) - line v x t)^2

def original (c : (RingN p r s)ˣ) (v : Primitive p r s) : Image p r s → ℝ :=
  raw v.val ((c : RingN p r s) * (p : RingN p r s)^r)

theorem raw_neg (v : Grid p r s) (h : RingN p r s) : raw v (-h) = raw v h := by
  funext x
  unfold raw
  apply Fintype.sum_equiv (Equiv.addRight (-h))
  intro t
  change _ = (line v x (t + -h + h) - line v x (t + -h))^2
  rw [add_assoc,neg_add_cancel,add_zero]
  ring
private theorem scale (u : (RingN p r s)ˣ) (v : Grid p r s)
    (f : Grid p r s → RingN p r s)
    (hv : ∀ z : Grid p r s, v.1*z.1+v.2*z.2 = (u : RingN p r s)*f z)
    (h : RingN p r s) (x : Image p r s) :
    raw v ((u : RingN p r s)*h) x =
      ∑ t, ((∑ z, x z * hit (f z) (t+h)) - (∑ z, x z * hit (f z) t))^2 := by
  have he (t : RingN p r s) : line v x (↑u*t) = ∑ z, x z * hit (f z) t := by
    unfold line
    apply Finset.sum_congr rfl
    intro z _
    have hu : (u:RingN p r s)*t=↑u*f z ↔ t=f z :=
      ⟨u.isUnit.mul_left_cancel,fun eq => congrArg _ eq⟩
    simp only [hv,hit,hu]
  unfold raw
  symm
  apply Fintype.sum_equiv u.mulLeft
  intro t
  rw [Units.mulLeft_apply,←mul_add,he,he]

private def timesUnit (c : (RingN p r s)ˣ) (v : Primitive p r s) : Primitive p r s :=
  ⟨(c.val*v.val.1,c.val*v.val.2),v.property.imp (c.isUnit.mul ·) (c.isUnit.mul ·)⟩
private theorem times_energy (c : (RingN p r s)ˣ) (v : Primitive p r s) :
    original c (timesUnit c v) = original 1 v := by
  funext x
  simp only [original, Units.val_one,one_mul]
  exact scale c (timesUnit c v).val (fun z => v.val.1*z.1+v.val.2*z.2)
    (by intro z; simp only [timesUnit]; ring) _ x

theorem unit_range (c : (RingN p r s)ˣ) :
    Set.range (original c) = Set.range (original (1 : (RingN p r s)ˣ)) := by
  ext f
  constructor
  · rintro ⟨v,rfl⟩
    refine ⟨timesUnit c⁻¹ v, ?_⟩
    rw [← times_energy c]
    simp [timesUnit]
  · rintro ⟨v,rfl⟩
    exact ⟨timesUnit c v, times_energy c v⟩

theorem original_range (hp : p.Prime) (ho : 2 < p) (hs : 1 ≤ s)
    (c : (RingN p r s)ˣ) :
    Set.range (original c) = Set.range (energy (p:=p) (r:=r) (s:=s)) := by
  rw [unit_range c]
  ext f
  constructor
  · rintro ⟨⟨v,hv⟩,rfl⟩
    obtain ⟨i,u,h,h'⟩ := normal_of_primitive hp ho hs v hv
    refine ⟨i,?_⟩
    have e : raw v (↑u * ↑(shift r i.2)) = energy i :=
      funext (scale u v (dot i.1) h _)
    simp only [original,Units.val_one,one_mul]
    rcases h' with ha|ha
    · rw [ha] at e
      exact e.symm
    rw [ha,raw_neg] at e
    exact e.symm
  · rintro ⟨i,rfl⟩
    obtain ⟨v,u,hv,h,h'⟩ := primitive_of_normal hp ho hs i
    refine ⟨⟨v,hv⟩,?_⟩
    simp only [original,Units.val_one,one_mul,←h']
    exact funext (scale u v (dot i.1) h _)
end PPR
