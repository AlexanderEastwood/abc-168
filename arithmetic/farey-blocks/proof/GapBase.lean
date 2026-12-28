import SeedList
noncomputable section
namespace FareyProfile.Seed

/-- Lower bounds in order. Unused entries on the left are allowed. -/
inductive BoundedBy : List ℕ → List ℕ → Prop
  | nil (bs : List ℕ) : BoundedBy bs []
  | cons {b p : ℕ} {bs ps : List ℕ} (h : b ≤ p) (ht : BoundedBy bs ps) :
      BoundedBy (b::bs) (p::ps)

def prob (p : ℕ) : ℝ := ((p:ℝ)-1)/((p:ℝ)^2-2*p-1)
def mean (f : ℝ → ℝ) : List ℕ → ℝ → ℝ
  | [], t => f t
  | p::ps, t => (1-prob p) * mean f ps t + prob p * mean f ps (t*flatRatio p)

end FareyProfile.Seed
