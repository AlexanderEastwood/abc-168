import Kernels

/-!
# Exact range of the lag-seven bank

The original problem takes any primitive normal on the 343-square torus
and one lag, 7. The rank calculation uses two charts and 21 lags for each
normalized direction. Both ranges of real-image energy functions coincide.
-/

namespace Radon343
open Spatial

def primitiveNormal (v : G) : Prop := IsUnit v.1 ∨ IsUnit v.2

def originalBin (v : G) (x : I) (s : Z) : ℝ :=
  ∑ z : G, x z * δ (s - (v.1*z.1 + v.2*z.2))

def originalEnergy (v : G) (x : I) : ℝ :=
  ∑ s : Z, (originalBin v x (s+7) - originalBin v x s)^2

def scaledNormal (d : Dir) (l : Fin 7) (a : Zˣ) : G :=
  (↑a * dot d l 1 0, ↑a * dot d l 0 1)

theorem unit_coord (a : Z) : IsUnit a ↔ a.val % 7 ≠ 0 := by
  have h := ZMod.isUnit_iff_coprime a.val 343
  rw [ZMod.natCast_zmod_val] at h
  rw [h]
  change Nat.Coprime a.val (7^3) ↔ _
  rw [Nat.coprime_pow_right_iff (by decide),
    Nat.coprime_comm,Nat.Prime.coprime_iff_not_dvd (by decide : Nat.Prime 7),
    Nat.dvd_iff_mod_eq_zero]

theorem primitive_iff (v : G) :
    primitiveNormal v ↔ v.1.val % 7 ≠ 0 ∨ v.2.val % 7 ≠ 0 := by
  simp only [primitiveNormal,unit_coord]

theorem primitive_scaled (d : Dir) (l : Fin 7) (a : Zˣ) :
    primitiveNormal (scaledNormal d l a) := by
  cases d with
  | inl i => left; simp [scaledNormal,dot]
  | inr j => right; simp [scaledNormal,dot]

private theorem delta_mul (a : Zˣ) (z w : Z) : δ (↑a*z - ↑a*w) = δ (z-w) := by
  have e : (a:Z)*z=(a:Z)*w ↔ z=w := ⟨a.isUnit.mul_left_cancel,fun h => congrArg _ h⟩
  simp only [δ,sub_eq_zero,e]

theorem bin_permutation (d : Dir) (l : Fin 7) (a : Zˣ) (x : I) (s : Z) :
    originalBin (scaledNormal d l a) x (↑a*s) = bin d l x s := by
  unfold originalBin bin
  apply Finset.sum_congr rfl
  intro z _
  have dot_prod : (scaledNormal d l a).1*z.1+(scaledNormal d l a).2*z.2 =
      (a:Z) * proj d l z := by
    cases d <;> simp only [scaledNormal,dot,proj] <;> ring
  rw [dot_prod,delta_mul]

private def score (d : Dir) (l : Fin 7) (h : Z) (x : I) : ℝ :=
  ∑ s : Z, (bin d l x (s+h) - bin d l x s)^2

private theorem score_neg (d : Dir) (l : Fin 7) (h : Z) :
    score d l (-h) = score d l h := by
  funext x
  unfold score
  apply Fintype.sum_equiv (Equiv.addRight (-h))
  intro s
  change _ = (bin d l x (s + -h + h) - bin d l x (s + -h))^2
  rw [add_assoc,neg_add_cancel,add_zero]
  ring

private theorem normalized (d : Dir) (l : Fin 7) (a : Zˣ) :
    originalEnergy (scaledNormal d l a) = score d l (↑a⁻¹ * 7) := by
  funext x
  unfold originalEnergy score
  symm
  apply Fintype.sum_equiv a.mulLeft
  intro s
  rw [Units.mulLeft_apply,←bin_permutation d l a x (s + _),←bin_permutation d l a x s]
  rw [mul_add,Units.mul_inv_cancel_left]

private theorem lag_unit (b : Fin 3) (j : Fin 7) :
    ∃ a : Zˣ, (a:Z)*7=lag b j := by
  let k := b.val+1+7*j.val
  have bound : k < 343 := by unfold k;omega
  have unit : IsUnit (k : Z) := by
    rw [unit_coord,ZMod.val_natCast,Nat.mod_eq_of_lt bound]
    unfold k
    omega
  obtain ⟨a,ha⟩ := unit
  refine ⟨a, ?_⟩
  rw [ha,lag,show 7*(b.val+1)+49*j.val=k*7 by unfold k;ring,Nat.cast_mul]
  norm_num

/-- Every normalized key occurs for at least one primitive lag-seven normal. -/
theorem key_realized (i : Key) :
    ∃ v : G, primitiveNormal v ∧ originalEnergy v = energy i := by
  rcases i with ⟨d,l,b,j⟩
  obtain ⟨a,h⟩ := lag_unit b j
  refine ⟨scaledNormal d l a⁻¹, primitive_scaled _ _ _, ?_⟩
  rw [normalized,inv_inv,h]
  rfl

private theorem split_first (a : Z) :
    ∃ i : Fin 49, ∃ l : Fin 7, a = i.val + 49*(l.val:Z) := by
  have ha := a.val_lt
  let i : Fin 49 := ⟨a.val % 49, by omega⟩
  let l : Fin 7 := ⟨a.val / 49, by omega⟩
  have e : a.val=i.val + 49*l.val := by unfold i l;simp only;omega
  refine ⟨i,l,?_⟩
  calc
    a = (a.val:Z) := (ZMod.natCast_zmod_val a).symm
    _ = _ := by rw [e];push_cast;rfl

private theorem split_second (a : Z) (h : ¬IsUnit a) :
    ∃ i l : Fin 7, a = 7*(i.val:Z) + 49*(l.val:Z) := by
  have ha := a.val_lt
  rw [unit_coord,not_not] at h
  let i : Fin 7 := ⟨a.val % 49 / 7, by omega⟩
  let l : Fin 7 := ⟨a.val / 49, by omega⟩
  have e : a.val=7*i.val + 49*l.val := by unfold i l;simp only;omega
  refine ⟨i,l,?_⟩
  calc
    a = (a.val:Z) := (ZMod.natCast_zmod_val a).symm
    _ = _ := by rw [e];push_cast;rfl

/-- The two charts cover every primitive normal, using the first
coordinate as pivot whenever it is a unit. -/
theorem normalized_charts (v : G) (h : primitiveNormal v) :
    ∃ d : Dir, ∃ l : Fin 7, ∃ a : Zˣ, v=scaledNormal d l a := by
  rcases v with ⟨x,y⟩
  change IsUnit x ∨ IsUnit y at h
  by_cases hx : IsUnit x
  · obtain ⟨a,rfl⟩ := hx
    obtain ⟨i,l,hi⟩ := split_first (↑a⁻¹*y)
    exact ⟨.inl i,l,a,by simp [scaledNormal,dot,←hi]⟩
  · obtain ⟨a,rfl⟩ := h.resolve_left hx
    have head : ¬ IsUnit (↑a⁻¹*x) := by
      intro unit
      exact hx (by simpa using a.isUnit.mul unit)
    obtain ⟨i,l,hi⟩ := split_second (↑a⁻¹*x) head
    exact ⟨.inr i,l,a,by simp [scaledNormal,dot,←hi]⟩

private theorem positive_lag (a : Z) (positive : 1 ≤ a.val % 7) (small : a.val % 7 ≤ 3) :
    ∃ b : Fin 3, ∃ j : Fin 7, a*7 = lag b j := by
  let b : Fin 3 := ⟨a.val % 7 - 1, by omega⟩
  let j : Fin 7 := ⟨(a.val % 49)/7, by omega⟩
  have e : a.val*7 = 7*(b.val+1) + 49*j.val + 343*(a.val/49) := by
    unfold b j;simp only;omega
  refine ⟨b,j,?_⟩
  calc
    a*7 = ((a.val*7:ℕ):Z) := by simp
    _ = _ := by
      rw [e,lag,Nat.cast_add,Nat.cast_mul,ZMod.natCast_self,zero_mul,add_zero]

private theorem all_lags (a : Zˣ) :
    ∃ b : Fin 3, ∃ j : Fin 7, (a:Z)*7 = lag b j ∨ (a:Z)*7 = -lag b j := by
  have nz := (unit_coord _).mp a.isUnit
  by_cases small : (a:Z).val % 7 ≤ 3
  · obtain ⟨b,j,h⟩ := positive_lag a (by omega) small
    exact ⟨b,j,.inl h⟩
  · have ne : NeZero (a:Z) := ⟨by intro e; rw [e] at nz; exact nz rfl⟩
    have hv := ZMod.val_neg_of_ne_zero (a:Z)
    have lt := (a:Z).val_lt
    obtain ⟨b,j,h⟩ := positive_lag (-(a:Z)) (by omega) (by omega)
    exact ⟨b,j,.inr (by rw [←h];ring)⟩

/-- Conversely, every primitive normal has a normalized representative,
including when the first coordinate is a nonunit. -/
theorem all_primitive (v : G) (h : primitiveNormal v) :
    ∃ i : Key, energy i = originalEnergy v := by
  obtain ⟨d,l,a,rfl⟩ := normalized_charts v h
  obtain ⟨b,j,hb⟩ := all_lags a⁻¹
  refine ⟨(d,l,b,j), ?_⟩
  rw [normalized]
  rcases hb with h|h
  · rw [h];rfl
  · rw [h,score_neg];rfl

theorem range_eq_original :
    Set.range energy = originalEnergy '' {v : G | primitiveNormal v} := by
  ext e
  constructor
  · rintro ⟨i,rfl⟩
    exact key_realized i
  · rintro ⟨v,hv,rfl⟩
    exact all_primitive v hv


/-- A simultaneous sign change only reverses bin order. -/
theorem sign_blind (v : G) : originalEnergy (-v) = originalEnergy v := by
  have reflect (x : I) (s : Z) : originalBin (-v) x s = originalBin v x (-s) := by
    unfold originalBin
    apply Finset.sum_congr rfl
    intro z _
    have eq : s - ((-v).1*z.1 + (-v).2*z.2) = -(-s-(v.1*z.1+v.2*z.2)) := by
      simp only [Prod.fst_neg,Prod.snd_neg];ring
    rw [eq]
    simp only [δ, neg_eq_zero]
  funext x
  unfold originalEnergy
  apply Fintype.sum_equiv ((Equiv.neg Z).trans (Equiv.addRight (-7)))
  intro s
  rw [reflect,reflect]
  change _ = (originalBin v x (-s + -7 + 7) - originalBin v x (-s + -7))^2
  rw [show -s + -7 + (7:Z) = -s by abel,show -(s+7) = -s + -7 by abel]
  ring

/-- Uncompressed output layout. The 147 unit indices choose one sign,
following the ascending representatives 1 through 171 coprime to 7. -/
abbrev Query := Dir × Fin 7 × Fin 147

def scalarAt (r : Fin 147) : Z := ↑(r.val+1+r.val/6)

def queryNormal (q : Query) : G :=
  (scalarAt q.2.2 * dot q.1 q.2.1 1 0, scalarAt q.2.2 * dot q.1 q.2.1 0 1)

theorem card_queries : Fintype.card Query = 57624 := by simp [Query,Dir]

private theorem scalar_val (r : Fin 147) : (scalarAt r).val = r.val+1+r.val/6 := by
  rw [scalarAt,ZMod.val_natCast,Nat.mod_eq_of_lt (by omega)]

private theorem scalar_unit (r : Fin 147) : IsUnit (scalarAt r) := by
  rw [unit_coord,scalar_val]
  omega

private theorem scalar_index (x : Z) (unit : IsUnit x) (small : x.val ≤ 171) :
    ∃ r : Fin 147, scalarAt r=x := by
  rw [unit_coord] at unit
  refine ⟨⟨x.val-1-x.val/7,by omega⟩,ZMod.val_injective 343 ?_⟩
  rw [scalar_val]
  dsimp
  omega

theorem query_primitive (q : Query) : primitiveNormal (queryNormal q) := by
  rcases q with ⟨d,l,r⟩
  cases d with
  | inl i => left; simpa [queryNormal,dot] using scalar_unit r
  | inr j => right; simpa [queryNormal,dot] using scalar_unit r

theorem query_represents (v : G) (h : primitiveNormal v) :
    ∃ q : Query, queryNormal q = v ∨ queryNormal q = -v := by
  obtain ⟨d,l,a,rfl⟩ := normalized_charts v h
  by_cases small : (a:Z).val ≤ 171
  · obtain ⟨r,hr⟩ := scalar_index a a.isUnit small
    exact ⟨(d,l,r),.inl (by simp [queryNormal,scaledNormal,hr])⟩
  · have ne : NeZero (a:Z) := ⟨by intro e; rw [e,ZMod.val_zero] at small;omega⟩
    have opp : (-(a:Z)).val ≤ 171 := by rw [ZMod.val_neg_of_ne_zero];omega
    obtain ⟨r,hr⟩ := scalar_index _ a.isUnit.neg opp
    exact ⟨(d,l,r),.inr (by simp [queryNormal,scaledNormal,hr])⟩

/-- Equality of sets of real-valued functions on the image space. -/
theorem range_eq_queries :
    Set.range energy = Set.range (fun q : Query => originalEnergy (queryNormal q)) := by
  rw [range_eq_original]
  ext e
  constructor
  · rintro ⟨v,hv,rfl⟩
    obtain ⟨q,hq⟩ := query_represents v hv
    exact ⟨q,by rcases hq with h|h <;> simp [h,sign_blind]⟩
  · rintro ⟨q,rfl⟩
    exact ⟨queryNormal q,query_primitive q,rfl⟩

#print axioms key_realized
#print axioms all_primitive
#print axioms range_eq_original
#print axioms sign_blind
#print axioms card_queries
#print axioms range_eq_queries
end Radon343
