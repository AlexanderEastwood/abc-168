import PairChange
import PairEscape
import PairLinear
import PairExistence
import PairRoot

/-! A growing range of sizes in which every multiplier permits a reversal. -/
namespace FareyProfile.Vary

/-- No bound on the auxiliary primes or cutoff. The bound 127 is sufficient. -/
theorem large_reverses {q R : ℕ} (hq : q.Prime) (hl : 127 ≤ q)
    (hr : 1 < R) (hs : Squarefree R) (hp : ∀ p ∈ R.primeFactors, q < p)
    (hc : 20 * R.primeFactors.card ≤ q) (B : ℕ) : Reverses (largePair q hq hl) R B := by
  let l := R.primeFactors.sort (· ≤ ·)
  have pr (p : ℕ) (h : p ∈ l) : q < p := hp p ((Finset.mem_sort (· ≤ ·)).mp h)
  have hv : Seed.Valid l := by
    refine ⟨Finset.sort_nodup _ _,fun p h => ?_⟩
    have hm := (Finset.mem_sort (· ≤ ·)).mp h
    exact ⟨Nat.prime_of_mem_primeFactors hm,by have := hp p hm; omega⟩
  have he : l.prod = R := by
    have e := List.prod_toFinset (fun p : ℕ => p) hv.nd
    simpa [l, Finset.sort_toFinset, Nat.prod_primeFactors_of_squarefree hs] using e.symm
  have hn : l.length = R.primeFactors.card := Finset.length_sort _
  have hne : l ≠ [] := by
    intro he'
    rw [he',List.prod_nil] at he
    omega
  obtain ⟨ρ,hlow,hhigh,hzero,hpos,hneg⟩ := large_root hq hl
  obtain ⟨hi,hlo,hlt⟩ := linear_budget hl hv pr hne (by omega) hlow hhigh
  rw [← he]
  exact escape (a:=largePair q hq hl) hv pr (by linarith : 0 < ρ)
    hzero hpos hneg hne hi hlo hlt B

theorem large_exclusion {q : ℕ} (hq : q.Prime) (hl : 127 ≤ q) (B R : ℕ)
    (h : MinimalAt (largePair q hq hl) R B) : q < 20 * R.primeFactors.card := by
  by_contra! ht
  exact h.2.2.2.1 (large_reverses hq hl h.1 h.2.1 h.2.2.1 (by omega) B)

/-- The ordinary minimum exists and can exceed any fixed integer.
This conclusion allows blocks with no comparisons inside the window. -/
theorem unbounded_minimum (N : ℕ) :
    ∃ a : Pair, a.p = 11 ∧ ∀ B : ℕ, (∃ R : ℕ, MinimalAt a R B) ∧
      ∀ R : ℕ, MinimalAt a R B → N < R.primeFactors.card := by
  obtain ⟨q,hq,hprime⟩ := Nat.exists_infinite_primes (max 127 (20*N))
  have h₁ := (max_le_iff.mp hq).1
  have h₂ := (max_le_iff.mp hq).2
  refine ⟨largePair q hprime h₁,rfl,fun B => ⟨minimal_exists _ B,?_⟩⟩
  intro R h
  have := large_exclusion hprime h₁ B R h
  omega

end FareyProfile.Vary
#print axioms FareyProfile.Vary.large_reverses
#print axioms FareyProfile.Vary.large_exclusion
#print axioms FareyProfile.Vary.unbounded_minimum
