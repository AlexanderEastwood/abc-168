import SeedList

/-! The largest shift of a profile under the prime factors in a list. -/
noncomputable section
namespace FareyProfile.Vary

def spread (l : List ℕ) := (l.map flatRatio).prod

end FareyProfile.Vary
