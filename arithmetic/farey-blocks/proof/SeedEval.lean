import SeedLeaf
noncomputable section
namespace FareyProfile.Seed

private theorem join_eq (u : ℕ) (x y : Line) (z : ℝ) :
    (join u x y).atZ z = u * x.atZ z + y.atZ z := by
  simp only [Line.atZ,Line.start,Line.rate,join,Nat.cast_add,Nat.cast_mul]
  ring

private theorem scaled_cons {p : ℕ} {l : List ℕ} (h : Valid (p::l)) {x : ℝ}
    (hx : x ≤ 12) (n : ℕ) :
    scale (p::l) * n * H (p::l).prod x =
    ((p*(p-3):ℕ):ℝ) * (scale l * n * H l.prod x) +
    scale l * ((n*p:ℕ):ℝ) * H l.prod (x/flatRatio p) := by
  have hp := (h.pr p List.mem_cons_self).2
  have hp' : (11:ℝ) < p := by exact_mod_cast hp
  have h1 : 0 < (p:ℝ)-1 := by linarith
  have h2 : 0 < (p:ℝ)^2-1 := by nlinarith
  have hs : scale (p::l) = ((p:ℝ)^2-1)*scale l := by
    simp only [scale,List.map_cons,List.prod_cons,mul_assoc]
  rw [hs,H_cons h hx,Nat.cast_mul,Nat.cast_sub (by omega : 3 ≤ p),Nat.cast_ofNat,
    Nat.cast_mul,unitMass,flatMass,flatRatio]
  have h3 : (p:ℝ)^2-1 = ((p:ℝ)+1)*((p:ℝ)-1) := by ring
  rw [h3]
  field_simp

theorem eval_spec {l : List ℕ} (h : Valid l) {n d : ℕ} (hn : 0 < n) (hd : d ≤ n)
    {z : ℝ} (hl : 2999999/250000 ≤ z) (hu : z ≤ 12) (ht : (evaluate l n d).ok = true) :
    (evaluate l n d).atZ z = scale l * n * H l.prod (z*d/n) := by
  induction l generalizing n d with
  | nil =>
    rw [evaluate, List.prod_nil,H_one]
    simpa [scale] using leaf_spec hn hd hl hu ht
  | cons p l ih =>
    obtain ⟨hp,hg⟩ := h.pr p List.mem_cons_self
    have hn' : (0:ℝ) < n := by exact_mod_cast hn
    have hp' : (11:ℝ) < p := by exact_mod_cast hg
    have hp0 : (0:ℝ) < p := by linarith
    have h1 : 0 < (p:ℝ)-1 := by linarith
    have hx : z*d/n ≤ 12 := by
      rw [div_le_iff₀ hn']
      have hd' : (d:ℝ) ≤ n := by exact_mod_cast hd
      exact mul_le_mul hu hd' (by positivity) (by norm_num)
    have he : z*((d*(p-1):ℕ):ℝ)/((n*p:ℕ):ℝ) = (z*d/n)/flatRatio p := by
      rw [flatRatio,Nat.cast_mul,Nat.cast_sub hp.pos,Nat.cast_one,Nat.cast_mul]
      field_simp
    simp only [evaluate,join,Bool.and_eq_true] at ht
    rw [evaluate,join_eq,ih h.tail hn hd ht.1,
      ih h.tail (Nat.mul_pos hn hp.pos) (Nat.mul_le_mul hd (Nat.sub_le p 1)) ht.2,
      he,scaled_cons h hx]

theorem eval_single {l : List ℕ} (h : Valid l)
    {z : ℝ} (hl : 2999999/250000 ≤ z) (hu : z ≤ 12) (ht : (evaluate l 1 1).ok = true) :
    (evaluate l 1 1).atZ z = scale l * H l.prod z := by
  simpa only [Nat.cast_one,mul_one,div_one] using eval_spec h (by decide : 0 < 1)
    (le_refl 1) hl hu ht

theorem pos_pass (l : List ℕ) (h : Valid l)
    (ht : (let v := evaluate l 1 1; v.ok && decide (v.b + 12*v.c < v.a + 12*v.d)) = true) :
    0 < H l.prod 12 := by
  let v := evaluate l 1 1
  simp only [Bool.and_eq_true,decide_eq_true_eq] at ht
  have h₁ : (v.b:ℝ)+12*v.c < (v.a:ℝ)+12*v.d := by exact_mod_cast ht.2
  apply pos_of_mul_pos_right _ (scale_pos h).le
  rw [← eval_single h (by norm_num) le_rfl ht.1]
  change 0 < v.atZ 12
  unfold Line.atZ Line.start Line.rate
  linarith only [h₁]

theorem neg_pass (l : List ℕ) (h : Valid l) (ht : negTest l = true) :
    H l.prod 12 < 0 := by
  let v := evaluate l 1 1
  simp only [negTest,Bool.and_eq_true,decide_eq_true_eq] at ht
  have h₁ : (v.a:ℝ)+12*v.d < (v.b:ℝ)+12*v.c := by exact_mod_cast ht.2
  apply neg_of_mul_neg_right _ (scale_pos h).le
  rw [← eval_single h (by norm_num) le_rfl ht.1]
  change v.atZ 12 < 0
  unfold Line.atZ Line.start Line.rate
  linarith only [h₁]

end FareyProfile.Seed
#print axioms FareyProfile.Seed.eval_spec
#print axioms FareyProfile.Seed.pos_pass
#print axioms FareyProfile.Seed.neg_pass
