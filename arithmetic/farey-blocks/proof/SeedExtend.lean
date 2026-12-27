import SeedList
import SeedTail

noncomputable section
namespace FareyProfile.Seed
open Finset

def Ready (l : List ℕ) : Prop :=
  Valid l ∧ 23 ∈ l ∧ 29 ∈ l ∧ 19/24 < floorDensity l.prod ∧
    (827:ℝ)/1000 ≤ (∏ p ∈ l.prod.primeFactors, (1-1/(p:ℝ))) ∧
    0 < H l.prod 12 ∧ ∀ p ∈ l, H (l.erase p).prod 12 < 0

private theorem aux_valid {u : List ℕ} (hn : u.Nodup) (h : Rich u.toFinset) : Valid u := by
  refine ⟨hn,fun q hq => ?_⟩
  obtain ⟨hp,hg⟩ := h.1 q (List.mem_toFinset.mpr hq)
  exact ⟨hp,by omega⟩

private theorem aux_cop {l u : List ℕ} (hl : Valid l) (hb : ∀ p ∈ l, p < 10000000)
    (hu : Valid u) (h : Rich u.toFinset) : l.prod.Coprime u.prod := by
  rw [← Nat.disjoint_primeFactors hl.ne hu.ne,hl.factors,hu.factors,disjoint_left]
  intro p hp hpu
  exact (hb p (List.mem_toFinset.mp hp)).not_ge (h.1 p hpu).2.le

private theorem aux_fold {l u : List ℕ} (hl : Valid l) (hb : ∀ p ∈ l, p < 10000000)
    (hu : Valid u) (h : Rich u.toFinset) {A C : ℝ}
    (ha : ∀ z : ℝ, 2999999/250000 ≤ z → z ≤ 12 → H l.prod z = A-C*z) :
    H (l++u).prod 12 = diagMass u.prod * (A*yieldQ u.toFinset - 12*C) := by
  let : NeZero l.prod := ⟨hl.ne⟩
  let : NeZero u.prod := ⟨hu.ne⟩
  have h' : Rich u.prod.primeFactors := by rw [hu.factors]; exact h
  have hs := rich_fold hl.odd hu.odd (aux_cop hl hb hu h) h' (A:=A) (C:=C)
    (fun z hz hz' => by rw [← H_eq]; exact ha z hz hz')
  rw [List.prod_append,H_eq,hs,hu.factors]

private theorem aux_mass {u : List ℕ} (hu : Valid u) : 0 < diagMass u.prod := by
  apply diagMass_pos
  rw [hu.factors]
  intro p hp
  have := (hu.pr p (List.mem_toFinset.mp hp)).2
  omega

private theorem aux_bounds {l u : List ℕ} (hl : Valid l) (hb : ∀ p ∈ l, p < 10000000)
    (hu : Valid u) (h : Rich u.toFinset)
    (hf : 82/100 ≤ floorDensity l.prod)
    (hw : (83:ℝ)/100 ≤ (∏ p ∈ l.prod.primeFactors, (1-1/(p:ℝ)))) :
    19/24 < floorDensity (l++u).prod ∧
    (827:ℝ)/1000 ≤ (∏ p ∈ (l++u).prod.primeFactors, (1-1/(p:ℝ))) := by
  let : NeZero l.prod := ⟨hl.ne⟩
  let : NeZero u.prod := ⟨hu.ne⟩
  have h' : Rich u.prod.primeFactors := by rw [hu.factors]; exact h
  obtain ⟨hu₁,hu₂⟩ := rich_floor h'
  have hf' : 999/1000 ≤ floorDensity u.prod := by linarith only [hu₁]
  have hc := aux_cop hl hb hu h
  rw [List.prod_append,block_floor hc,Nat.primeFactors_mul hl.ne hu.ne,
    prod_union ((Nat.disjoint_primeFactors hl.ne hu.ne).mpr hc)]
  constructor
  · exact lt_of_lt_of_le (by norm_num)
      (mul_le_mul hf hf' (by norm_num) (by linarith only [hf]))
  · exact le_trans (by norm_num)
      (mul_le_mul hw hu₂ (by norm_num) (by linarith only [hw]))

private theorem aux_erase {u : List ℕ} (hu : Valid u) (p : ℕ) :
    (u.erase p).toFinset = u.toFinset.erase p := by
  ext q
  rw [List.mem_toFinset,hu.nd.mem_erase_iff,mem_erase,List.mem_toFinset]

private theorem aux_short {Q : Finset ℕ} (h : Rich Q) {a c : ℝ}
    (ha : 0 < a) (hc : a < 12*c*(1-2/(5000000:ℝ)^2)) :
    a * yieldQ Q < 12*c := by
  have hb : 0 < 1-2/(5000000:ℝ)^2 := by norm_num
  apply lt_of_mul_lt_mul_right _ hb.le
  rw [mul_assoc a]
  exact (mul_le_of_le_one_right ha.le (rich_upper h)).trans_lt hc

theorem extend_seed (supply : ∀ x : ℝ, 10000000 ≤ x →
    ∃ p : ℕ, p.Prime ∧ x < (p:ℝ) ∧ (p:ℝ) ≤ 5*x/4)
    {l : List ℕ} (hl : Valid l) (hb : ∀ p ∈ l, p < 10000000)
    (h23 : 23 ∈ l) (h29 : 29 ∈ l)
    (hf : 82/100 ≤ floorDensity l.prod)
    (hw : (83:ℝ)/100 ≤ (∏ p ∈ l.prod.primeFactors, (1-1/(p:ℝ))))
    {A C : ℝ} (ha : 0 < A)
    (ht : tailDelta 53000000 < 12*C/A - 1 ∧ 12*C/A - 1 < tailDelta 52000000)
    (hs : ∀ z : ℝ, 2999999/250000 ≤ z → z ≤ 12 → H l.prod z = A-C*z)
    (hd : ∀ p ∈ l, ∃ a c : ℝ, 0 < a ∧ a < 12*c*(1-2/(5000000:ℝ)^2) ∧
      ∀ z : ℝ, 2999999/250000 ≤ z → z ≤ 12 → H (l.erase p).prod z = a-c*z)
    (k : ℕ) (hk : 1 ≤ k) :
    ∃ m : List ℕ, m.length = l.length + k ∧ Ready m := by
  obtain ⟨Q,hcard,hp,hq,hy,hdq⟩ := tail_build supply ht.1 ht.2 k hk
  let u := Q.toList
  have huf : u.toFinset = Q := Q.toList_toFinset
  have h : Rich u.toFinset := by rw [huf]; exact ⟨hp,hq⟩
  have hu := aux_valid (show u.Nodup from Q.nodup_toList) h
  have hdis : l.Disjoint u := by
    apply List.disjoint_left.mpr
    intro p hp₁ hp₂
    exact (hb p hp₁).not_ge (h.1 p (List.mem_toFinset.mpr hp₂)).2.le
  have hv : Valid (l++u) := by
    refine ⟨hl.nd.append hu.nd hdis,fun p hp' => ?_⟩
    exact (List.mem_append.mp hp').elim (hl.pr p) (hu.pr p)
  obtain ⟨hf',hw'⟩ := aux_bounds hl hb hu h hf hw
  have hratio : 1+(12*C/A-1) = 12*C/A := by ring
  rw [hratio] at hy
  refine ⟨l++u,by rw [List.length_append,show u.length = k from Q.length_toList.trans hcard],
    hv,List.mem_append_left u h23,List.mem_append_left u h29,hf',hw',?_,?_⟩
  · rw [aux_fold hl hb hu h hs,huf]
    refine mul_pos (aux_mass hu) (sub_pos.mpr ?_)
    rw [mul_comm A]
    exact (div_lt_iff₀ ha).mp hy
  intro p hpm
  rcases List.mem_append.mp hpm with hpl|hpu
  · obtain ⟨a,c,ha',hc',hs'⟩ := hd p hpl
    have hb' (q) (hq' : q ∈ l.erase p) := hb q (List.mem_of_mem_erase hq')
    rw [List.erase_append_left u hpl,aux_fold (hl.erase p) hb' hu h hs']
    exact mul_neg_of_pos_of_neg (aux_mass hu) (sub_neg.mpr (aux_short h ha' hc'))
  · have hpl : p ∉ l := fun hp' => List.disjoint_left.mp hdis hp' hpu
    have h' : Rich (u.erase p).toFinset := by
      rw [aux_erase hu p]
      exact rich_erase h p
    have he := hdq p (huf ▸ List.mem_toFinset.mpr hpu)
    rw [hratio] at he
    rw [List.erase_append_right u hpl,aux_fold hl hb (hu.erase p) h' hs,aux_erase hu p,huf]
    refine mul_neg_of_pos_of_neg (aux_mass (hu.erase p)) (sub_neg.mpr ?_)
    rw [mul_comm A]
    exact (lt_div_iff₀ ha).mp he

end FareyProfile.Seed
#print axioms FareyProfile.Seed.extend_seed
