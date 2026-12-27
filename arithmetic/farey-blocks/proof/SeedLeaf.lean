import SeedPieces
import SeedList
noncomputable section
namespace FareyProfile.Seed

def Line.start (v : Line) : ℝ := (v.a:ℝ) - v.b
def Line.rate (v : Line) : ℝ := (v.c:ℝ) - v.d
def Line.atZ (v : Line) (z : ℝ) : ℝ := v.start - v.rate * z

private theorem left_test {a b n d : ℕ} (hb : 0 < b) (hn : 0 < n)
    (h : a*n*250000 ≤ b*2999999*d) {z : ℝ} (hz : 2999999/250000 ≤ z) :
    (a:ℝ)/b ≤ z*d/n := by
  have hn' : (0:ℝ) < n := by exact_mod_cast hn
  have hb' : (0:ℝ) < b := by exact_mod_cast hb
  have ht : (a:ℝ)*n*250000 ≤ (b:ℝ)*2999999*d := by exact_mod_cast h
  rw [div_le_div_iff₀ hb' hn']
  linarith only [ht,mul_le_mul_of_nonneg_right hz (by positivity : (0:ℝ) ≤ b*d)]

private theorem right_test {a b n d : ℕ} (hb : 0 < b) (hn : 0 < n)
    (h : 12*b*d ≤ a*n) {z : ℝ} (hz : z ≤ 12) : z*d/n ≤ (a:ℝ)/b := by
  have hn' : (0:ℝ) < n := by exact_mod_cast hn
  have hb' : (0:ℝ) < b := by exact_mod_cast hb
  have ht : 12*(b:ℝ)*d ≤ (a:ℝ)*n := by exact_mod_cast h
  rw [div_le_div_iff₀ hn' hb']
  linarith only [ht,mul_le_mul_of_nonneg_right hz (by positivity : (0:ℝ) ≤ b*d)]

set_option maxHeartbeats 1500000 in
theorem leaf_spec {n d : ℕ} (hn : 0 < n) (hd : d ≤ n) {z : ℝ}
    (hl : 2999999/250000 ≤ z) (hu : z ≤ 12) (ht : (leaf n d).ok = true) :
    (leaf n d).atZ z = 233866151164800 * n * coreGap (z*d/n) 1 := by
  have hn' : (0:ℝ) < n := by exact_mod_cast hn
  have htlast : 12*1*d ≤ 12*n := by omega
  unfold leaf at ht ⊢
  split_ifs at ht ⊢ with h0 h1 h2 h3 h4 h5 h6
  · simp only [decide_eq_true_eq] at ht
    have he := seg0 (left_test (b:=3) (by decide) hn ht hl)
      (right_test (b:=20) (a:=209) (by decide) hn h0 hu)
    rw [mul_comm (233866151164800:ℝ),mul_assoc (n:ℝ),he]
    simp only [Line.atZ,Line.start,Line.rate,Nat.cast_mul,Nat.cast_ofNat,Nat.cast_zero]
    field_simp
    ring
  · simp only [decide_eq_true_eq] at ht
    have he := seg1 (left_test (b:=20) (by decide) hn ht hl)
      (right_test (b:=5) (a:=53) (by decide) hn h1 hu)
    rw [mul_comm (233866151164800:ℝ),mul_assoc (n:ℝ),he]
    simp only [Line.atZ,Line.start,Line.rate,Nat.cast_mul,Nat.cast_ofNat,Nat.cast_zero]
    field_simp
    ring
  · simp only [decide_eq_true_eq] at ht
    have he := seg2 (left_test (b:=5) (by decide) hn ht hl)
      (right_test (b:=30) (a:=319) (by decide) hn h2 hu)
    rw [mul_comm (233866151164800:ℝ),mul_assoc (n:ℝ),he]
    simp only [Line.atZ,Line.start,Line.rate,Nat.cast_mul,Nat.cast_ofNat,Nat.cast_zero]
    field_simp
    ring
  · simp only [decide_eq_true_eq] at ht
    have he := seg3 (left_test (b:=30) (by decide) hn ht hl)
      (right_test (b:=3) (a:=32) (by decide) hn h3 hu)
    rw [mul_comm (233866151164800:ℝ),mul_assoc (n:ℝ),he]
    simp only [Line.atZ,Line.start,Line.rate,Nat.cast_mul,Nat.cast_ofNat,Nat.cast_zero]
    field_simp
    ring
  · simp only [decide_eq_true_eq] at ht
    have he := seg4 (left_test (b:=3) (by decide) hn ht hl)
      (right_test (b:=12) (a:=133) (by decide) hn h4 hu)
    rw [mul_comm (233866151164800:ℝ),mul_assoc (n:ℝ),he]
    simp only [Line.atZ,Line.start,Line.rate,Nat.cast_mul,Nat.cast_ofNat,Nat.cast_zero]
    field_simp
    ring
  · simp only [decide_eq_true_eq] at ht
    have he := seg5 (left_test (b:=12) (by decide) hn ht hl)
      (right_test (b:=5) (a:=56) (by decide) hn h5 hu)
    rw [mul_comm (233866151164800:ℝ),mul_assoc (n:ℝ),he]
    simp only [Line.atZ,Line.start,Line.rate,Nat.cast_mul,Nat.cast_ofNat,Nat.cast_zero]
    field_simp
    ring
  · simp only [decide_eq_true_eq] at ht
    have he := seg6 (left_test (b:=5) (by decide) hn ht hl)
      (right_test (b:=15) (a:=176) (by decide) hn h6 hu)
    rw [mul_comm (233866151164800:ℝ),mul_assoc (n:ℝ),he]
    simp only [Line.atZ,Line.start,Line.rate,Nat.cast_mul,Nat.cast_ofNat,Nat.cast_zero]
    field_simp
    ring
  · simp only [decide_eq_true_eq] at ht
    have he := seg7 (left_test (b:=15) (by decide) hn ht hl)
      (by simpa using right_test (b:=1) (a:=12) (by decide) hn htlast hu)
    rw [mul_comm (233866151164800:ℝ),mul_assoc (n:ℝ),he]
    simp only [Line.atZ,Line.start,Line.rate,Nat.cast_mul,Nat.cast_ofNat,Nat.cast_zero]
    field_simp
    ring

end FareyProfile.Seed
#print axioms FareyProfile.Seed.leaf_spec
