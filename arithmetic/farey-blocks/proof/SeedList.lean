import MinimalBlock
import SeedInt

/-! List form of the prime recursion. -/
noncomputable section
namespace FareyProfile.Seed

structure Valid (l : List ℕ) : Prop where
  nd : l.Nodup
  pr : ∀ p ∈ l, Nat.Prime p ∧ 11 < p

variable {l : List ℕ} {p : ℕ}

theorem Valid.ne (h : Valid l) : l.prod ≠ 0 :=
  (List.prod_pos fun p hp => (h.pr p hp).1.pos).ne'

theorem Valid.tail (h : Valid (p::l)) : Valid l :=
  ⟨(List.nodup_cons.mp h.nd).2,fun q hq => h.pr q (List.mem_cons_of_mem _ hq)⟩

theorem Valid.erase (h : Valid l) (p : ℕ) : Valid (l.erase p) :=
  ⟨h.nd.erase p,fun q hq => h.pr q (List.mem_of_mem_erase hq)⟩

theorem Valid.factors (h : Valid l) : l.prod.primeFactors = l.toFinset := by
  have ht : ∏ p ∈ l.toFinset, p = l.prod := by
    simpa using List.prod_toFinset (fun p : ℕ => p) h.nd
  rw [← ht]
  exact Nat.primeFactors_prod fun p hp => (h.pr p (List.mem_toFinset.mp hp)).1

theorem Valid.odd (h : Valid l) : Odd l.prod := by
  induction l with
  | nil => exact odd_one
  | cons p l ih =>
    obtain ⟨hp,hh⟩ := h.pr p List.mem_cons_self
    exact (hp.odd_of_ne_two (by omega)).mul (ih h.tail)

theorem Valid.cop (h : Valid (p::l)) : p.Coprime l.prod := by
  have hp := (h.pr p List.mem_cons_self).1
  apply hp.coprime_iff_not_dvd.mpr
  intro hd
  have hm := Nat.mem_primeFactors.mpr ⟨hp,hd,h.tail.ne⟩
  rw [h.tail.factors] at hm
  exact (List.nodup_cons.mp h.nd).1 (List.mem_toFinset.mp hm)

theorem Valid.sq (h : Valid l) : Squarefree l.prod := by
  induction l with
  | nil => exact squarefree_one
  | cons p l ih =>
    exact (Nat.squarefree_mul h.cop).mpr
      ⟨(Nat.prime_iff.mp (h.pr p List.mem_cons_self).1).squarefree, ih h.tail⟩

def H (r : ℕ) (z : ℝ) : ℝ :=
  if h : r = 0 then 0 else
    letI : NeZero r := ⟨h⟩
    blockKernel r z 1 1

theorem H_eq (r : ℕ) [NeZero r] (z : ℝ) : H r z = blockKernel r z 1 1 := by
  simp [H,NeZero.ne r]

theorem H_one (z : ℝ) : H 1 z = coreGap z 1 := by
  simp [H_eq,blockKernel,sign_one,kernel_diag,coreGap]

theorem H_cons (h : Valid (p::l)) {z : ℝ} (hz : z ≤ 12) :
    H (p::l).prod z =
      unitMass p * H l.prod z + flatMass p * flatRatio p * H l.prod (z/flatRatio p) := by
  have hl := h.tail
  obtain ⟨hp,hh⟩ := h.pr p List.mem_cons_self
  let : NeZero p := ⟨hp.ne_zero⟩
  let : NeZero l.prod := ⟨hl.ne⟩
  rw [List.prod_cons,Nat.mul_comm,← pow_one p,H_eq,H_eq,H_eq]
  simpa only [pow_one] using block_fold hl.odd hp (by omega) (e:=1) (by decide)
    (by simpa using h.cop.symm) hz

def scale (l : List ℕ) : ℝ := (l.map fun p : ℕ => (p:ℝ)^2-1).prod * 233866151164800

theorem scale_pos (h : Valid l) : 0 < scale l := by
  apply mul_pos _ (by norm_num)
  apply List.prod_pos
  intro a ha
  obtain ⟨p,hp,rfl⟩ := List.mem_map.mp ha
  have : (11:ℝ) < p := by exact_mod_cast (h.pr p hp).2
  nlinarith

end FareyProfile.Seed
#print axioms FareyProfile.Seed.H_cons
