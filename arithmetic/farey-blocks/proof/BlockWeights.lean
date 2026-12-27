import BlockMoment

noncomputable section
namespace FareyProfile

def diagMass (n : ℕ) := ∏ p ∈ n.primeFactors, (unitMass p + flatMass p)

theorem diagMass_pos {n : ℕ} (ht : ∀ p ∈ n.primeFactors, 5 ≤ p) :
    0 < diagMass n := by
  refine Finset.prod_pos fun p hp => ?_
  obtain ⟨hu,hv,_⟩ := sparse_weights (ht p hp)
  exact add_pos hu hv

theorem diagMass_mul {p e m : ℕ} (hp : p.Prime) (he : 0 < e) (hm : 0 < m)
    (hc : Nat.Coprime (p^e) m) :
    diagMass (p^e*m) = (unitMass p + flatMass p) * diagMass m :=
  prime_prod hp he hm hc _

end FareyProfile
#print axioms FareyProfile.diagMass_pos
#print axioms FareyProfile.diagMass_mul
