import FourProduct
import FourEvent

/-! Combine the invariant events before forgetting the global sign. -/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk Fourth Finset
open scoped Fin.CommRing

theorem witness_one : Witness 1 1 1 0 := by
  let z : Primitive 1 := wordColumn ![0,0,0]
  have eq (x : Primitive 1) : x = z := Subtype.ext (Subsingleton.elim _ _)
  let : Unique (Primitive 1) := ⟨⟨z⟩,eq⟩
  have e := four_sum 1
  have f := stat_sum 1
  rw [Fintype.sum_unique] at e f
  refine ⟨?_, fun _ => True, fun _ => isTrue trivial,fun _ => Iff.rfl, ?_, ?_⟩
  · rw [tv,Fintype.sum_unique,e,f]
    norm_num
  · simpa only [Fourth.mass,ite_true] using stat_sum 1
  · simpa only [Fourth.mass,ite_true] using four_sum 1

theorem prime_prod {p e m : ℕ} (hp : p.Prime) (he : 0 < e) (hm : 0 < m)
    (hc : Nat.Coprime (p^e) m) (f : ℕ → ℝ) :
    (∏ k ∈ (p^e*m).primeFactors, f k) = f p * ∏ k ∈ m.primeFactors, f k := by
  have hnd := hp.coprime_iff_not_dvd.mp ((Nat.coprime_pow_left_iff he p m).mp hc)
  have hnot : p ∉ m.primeFactors := fun h => hnd (Nat.mem_primeFactors.mp h).2.1
  rw [Nat.primeFactors_mul (pow_ne_zero e hp.ne_zero) hm.ne',
    Nat.primeFactors_pow p he.ne', hp.primeFactors, Finset.singleton_union,
    Finset.prod_insert hnot]

def HasEvent (n : ℕ) := ∀ [NeZero n], Witness n (∏ p ∈ n.primeFactors, stay p)
  (∏ p ∈ n.primeFactors, moved p) (beta n)

theorem has_event (n : ℕ) (hn : 0 < n) (ho : Odd n) : HasEvent n := by
  refine odd_induction (P:=HasEvent) ?_ ?_ n hn ho
  · intro _
    simpa [beta] using witness_one
  · intro p e m hp ho he hm _ hc ih _
    let : NeZero p := ⟨hp.ne_zero⟩
    let : NeZero m := ⟨hm.ne'⟩
    rw [prime_prod hp he hm hc,prime_prod hp he hm hc,beta,prime_sum hp he hm hc]
    have hl : Witness (p^e) (stay p) (moved p) ((1/(p:ℝ))^2) := local_event hp he ho
    exact witness_join hc hl (@ih ‹NeZero m›)

def distance (n : ℕ) [NeZero n] (t : ℕ) : ℝ :=
  tv (fun y => (step n ^ t) (base n) y) (fun _ => 1/(Fintype.card (Vertex n):ℝ))

variable {n : ℕ} [NeZero n]

theorem odd_farey_four (hn : 2 < n) (ho : Odd n) :
    (∏ p ∈ n.primeFactors, stay p) - (∏ p ∈ n.primeFactors, moved p) ≤ distance n 4 ∧
    distance n 4 ≤ beta n := by
  obtain ⟨hi,g,dg,hg,hu,hv⟩ := @has_event n (by omega) ho ‹NeZero n›
  exact @four_projection n _ hn _ _ _ hi g dg hg hu hv

theorem odd_farey_four_error (hn : 2 < n) (ho : Odd n) :
    |distance n 4 - beta n| ≤ (9/2)*beta n^2 + 3*∑ p ∈ n.primeFactors, (1/(p:ℝ))^3 := by
  obtain ⟨l,h⟩ := odd_farey_four hn ho
  refine product_error n.primeFactors (fun p => 1 / (p:ℝ)) ?_ (distance n 4) l h
  intro p hp
  obtain ⟨hp,hd,_⟩ := Nat.mem_primeFactors.mp hp
  have h3 : (3:ℝ) ≤ p := by
    have : 2 < p := lt_of_le_of_ne hp.two_le (fun e => by
      subst p
      exact (by decide : ¬Odd 2) (ho.of_dvd_nat hd))
    exact_mod_cast this
  exact ⟨by positivity,one_div_le_one_div_of_le (by norm_num) h3⟩

end FareyProfile
#print axioms FareyProfile.has_event
#print axioms FareyProfile.odd_farey_four
#print axioms FareyProfile.odd_farey_four_error
