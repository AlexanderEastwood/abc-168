import SeedList

/-! Exhausting the divisors of a squarefree product, and evaluating its density. -/
noncomputable section
namespace FareyProfile.Vary

theorem all_divisors {l : List ℕ} (h : Seed.Valid l) {D : ℕ} (hd : D ∣ l.prod) :
    ∃ s : List ℕ, s ∈ l.sublists ∧ s.prod = D := by
  let test := fun p => decide (p ∈ D.primeFactors)
  refine ⟨l.filter test, List.mem_sublists.mpr List.filter_sublist, ?_⟩
  have sub : D.primeFactors ⊆ l.toFinset := by
    rw [← h.factors]
    exact Nat.primeFactors_mono hd h.ne
  have eq : (l.filter test).toFinset = D.primeFactors := by
    ext p
    rw [List.toFinset_filter, Finset.mem_filter]
    simp only [test, decide_eq_true_eq]
    exact ⟨And.right, fun hp => ⟨sub hp,hp⟩⟩
  have prod := List.prod_toFinset (fun p : ℕ => p) (h.nd.filter test)
  rw [eq, Nat.prod_primeFactors_of_squarefree (h.sq.squarefree_of_dvd hd)] at prod
  simpa using prod.symm

def numF (l : List ℕ) : ℕ := (l.map fun p => (p-1)^2*(p+1)).prod
def denF (l : List ℕ) : ℕ := (l.map fun p => p^3).prod

theorem den_pos {l : List ℕ} (h : Seed.Valid l) : 0 < denF l := by
  apply List.prod_pos
  intro a ha
  obtain ⟨p,hp,rfl⟩ := List.mem_map.mp ha
  exact pow_pos (h.pr p hp).1.pos 3

theorem floor_eq {l : List ℕ} (h : Seed.Valid l) :
    floorDensity l.prod = (numF l : ℝ) / denF l := by
  induction l with
  | nil => simp [floorDensity,numF,denF]
  | cons p l ih =>
    have hp := (h.pr p List.mem_cons_self).1
    have hp0 : 0 < (p : ℝ) := by exact_mod_cast hp.pos
    have : NeZero p := ⟨hp.ne_zero⟩
    have : NeZero l.prod := ⟨h.tail.ne⟩
    have hf : floorDensity p = ((p:ℝ)-1)^2*(p+1)/p^3 := by
      rw [floorDensity,hp.primeFactors,Finset.prod_singleton,baseWeight]
      field_simp
      ring
    rw [List.prod_cons,block_floor h.cop,hf,ih h.tail,div_mul_div_comm]
    simp only [numF,denF,List.map_cons,List.prod_cons,Nat.cast_mul,Nat.cast_pow,
      Nat.cast_add,Nat.cast_sub hp.one_lt.le,Nat.cast_one]

end FareyProfile.Vary
#print axioms FareyProfile.Vary.all_divisors
#print axioms FareyProfile.Vary.den_pos
#print axioms FareyProfile.Vary.floor_eq
