import GapGlue

/-! Averaging a clipped score over a new coprime factor cannot increase
overlap. Strictness requires a single old column admitting extensions
strictly on both sides of the clipping threshold. -/
noncomputable section
namespace FareyProfile
open FareyMoment.Digits Finset

private theorem avg_order (n : ℕ) [NeZero n] (F G : ℝ → ℝ → ℝ)
    (h : ∀ a b, F a b ≤ G a b) :
    pairAvg n F ≤ pairAvg n G ∧
      (pairAvg n F < pairAvg n G ↔ ∃ z : Primitive n,
        F (countDensity z) (countDensity (primitiveNeg z)) <
        G (countDensity z) (countDensity (primitiveNeg z))) := by
  have hw : 0 < uniformWeight n := by
    have : Nonempty (Primitive n) := ⟨wordColumn ![0,0,0]⟩
    unfold uniformWeight
    positivity
  unfold pairAvg
  constructor
  · exact sum_le_sum fun _ _ => mul_le_mul_of_nonneg_left (h _ _) hw.le
  rw [← sub_pos,← sum_sub_distrib,sum_pos_iff_of_nonneg
    (fun z _ => sub_nonneg.mpr (mul_le_mul_of_nonneg_left (h _ _) hw.le))]
  simp only [mem_univ,true_and,sub_pos,mul_lt_mul_iff_of_pos_left hw]

private theorem clipped_order (p : ℕ) [NeZero p] (x y : ℝ) :
    pairAvg p (fun a b => min 2 (a*x+b*y)) ≤ min 2 (x+y) ∧
      (pairAvg p (fun a b => min 2 (a*x+b*y)) < min 2 (x+y) ↔
        ∃ u v : Primitive p, countDensity u*x + countDensity (primitiveNeg u)*y < 2 ∧
          2 < countDensity v*x + countDensity (primitiveNeg v)*y) := by
  have hc : pairAvg p (fun _ _ => 2) = 2 := by
    rw [pairAvg,← sum_mul,stat_sum,one_mul]
  have hl : pairAvg p (fun a b => a*x+b*y) = x+y := by
    have h₁ : (∑ z : Primitive p, uniformWeight p * countDensity z) = 1 :=
      norm_density true p
    have h₂ : (∑ z : Primitive p, uniformWeight p * countDensity (primitiveNeg z)) = 1 :=
      norm_density false p
    simp only [pairAvg,mul_add,← mul_assoc,sum_add_distrib,← sum_mul,h₁,h₂,one_mul]
  have h1 := avg_order p (fun a b => min 2 (a*x+b*y)) (fun _ _ => 2)
    (fun _ _ => min_le_left _ _)
  have h2 := avg_order p (fun a b => min 2 (a*x+b*y)) (fun a b => a*x+b*y)
    (fun _ _ => min_le_right _ _)
  rw [hc] at h1
  rw [hl] at h2
  refine ⟨le_min h1.1 h2.1,?_⟩
  rw [lt_min_iff,h1.2,h2.2]
  simp only [min_lt_iff,lt_self_iff_false,false_or,or_false]
  exact ⟨fun ⟨⟨u,hu⟩,⟨v,hv⟩⟩ => ⟨u,v,hu,hv⟩, fun ⟨u,v,hu,hv⟩ => ⟨⟨u,hu⟩,⟨v,hv⟩⟩⟩

variable {p N : ℕ} [NeZero p] [NeZero N]

theorem coprime_order (cop : p.Coprime N) (hn : 2 < N) (hpn : 2 < p*N) :
    distance N 3 ≤ distance (p*N) 3 ∧
      (distance N 3 < distance (p*N) 3 ↔ ∃ z : Primitive N, ∃ u v : Primitive p,
        countDensity u*countDensity z + countDensity (primitiveNeg u)*countDensity (primitiveNeg z) < 2 ∧
        2 < countDensity v*countDensity z + countDensity (primitiveNeg v)*countDensity (primitiveNeg z)) := by
  have h := avg_order N (fun x y => pairAvg p (fun a b => min 2 (a*x+b*y)))
    (fun x y => min 2 (x+y)) (fun x y => (clipped_order p x y).1)
  rw [← pairAvg_crt cop (fun x y => min 2 (x+y)),pairAvg_overlap hpn,pairAvg_overlap hn] at h
  refine ⟨by linarith only [h.1],?_⟩
  refine Iff.trans ?_ (h.2.trans ?_)
  · constructor <;> intro h' <;> linarith only [h']
  · exact exists_congr fun z => (clipped_order p _ _).2

theorem fresh_mono (hp : p.Prime) (ho : 2 < p) (cop : p.Coprime N) (hn : 2 < N) :
    distance N 3 ≤ distance (p*N) 3 := by
  have hpn : 2 < p*N := ho.le.trans_lt (by
    simpa using Nat.mul_lt_mul_of_pos_left (show 1 < N by omega) hp.pos)
  exact (coprime_order cop hn hpn).1

theorem fresh_iff (hp : p.Prime) (ho : 2 < p) (cop : p.Coprime N) (hn : 2 < N) :
    distance N 3 < distance (p*N) 3 ↔ ∃ z : Primitive N, ∃ u v : Primitive p,
      countDensity u*countDensity z + countDensity (primitiveNeg u)*countDensity (primitiveNeg z) < 2 ∧
      2 < countDensity v*countDensity z + countDensity (primitiveNeg v)*countDensity (primitiveNeg z) := by
  have hpn : 2 < p*N := ho.le.trans_lt (by
    simpa using Nat.mul_lt_mul_of_pos_left (show 1 < N by omega) hp.pos)
  exact (coprime_order cop hn hpn).2

end FareyProfile
#print axioms FareyProfile.coprime_order
#print axioms FareyProfile.fresh_mono
#print axioms FareyProfile.fresh_iff
