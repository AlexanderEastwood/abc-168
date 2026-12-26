import Split
import Images

/-!
# Combining periodic projection ranks across coprime moduli

Each factor records the ranks of its zero fiber, lag fiber, unit average
and even part. Simultaneous sign reversal keeps the odd-odd component.
A local lag may vanish even when the global lag is nonzero. In that case
all four local ranks coincide. A globally zero lag is handled separately
because the measured differences then vanish identically.
-/
namespace CR
open Matrix

@[ext]
structure Profile where
  z : ℕ
  b : ℕ
  c : ℕ
  e : ℕ
  deriving DecidableEq, Repr

def combine (u v : Profile) : Profile :=
  ⟨u.z * v.z, u.b * v.b, u.c * v.c,
    u.e * v.e + (u.b - u.e) * (v.b - v.e)⟩

/-- Extract the measured rank when the global lag is nonzero. -/
def result (t : Profile) : ℕ := t.z + t.e - t.c

variable {m n : ℕ} [NeZero m] [NeZero n]

noncomputable def profile (h : ZMod n) : Profile :=
  ⟨(B (0 : ZMod n)).rank, (B h).rank, (center h).rank, (symBank h).rank⟩

theorem profile_mul (c : m.Coprime n) (h : ZMod (m*n)) :
    profile h = combine (profile (ZMod.chineseRemainder c h).1)
      (profile (ZMod.chineseRemainder c h).2) := by
  apply Profile.ext
  · exact zero_split c
  · exact unsigned_split c h
  · exact center_split c h
  · exact signed_split c h

omit [NeZero n] in
theorem sym_zero (n : ℕ) : symBank (0 : ZMod n) = B 0 := by
  rw [symBank,neg_zero,← two_smul ℝ,smul_smul]
  norm_num

theorem profile_zero (n : ℕ) [NeZero n] :
    profile (0 : ZMod n) =
      ⟨(B (0 : ZMod n)).rank, (B (0 : ZMod n)).rank,
       (B (0 : ZMod n)).rank, (B (0 : ZMod n)).rank⟩ := by
  rw [profile,center,mean_zero,sym_zero]

theorem minimum {h : ZMod n} (hh : h ≠ 0) : (kernels h).rank = result (profile h) := by
  change (kernels h).rank = (B (0 : ZMod n)).rank + (symBank h).rank - (center h).rank
  rw [← rank_balance hh,Nat.add_sub_cancel]

theorem zero_rank (n : ℕ) [NeZero n] : (kernels (0 : ZMod n)).rank = 0 := by
  rw [kernel_eq,sym_zero,sub_self,smul_zero,Matrix.rank_zero]

/-- The four optima for fixed linear decoding. Raw features are distinct
original readings. General features may be arbitrary functions of the image. -/
structure AllMinima (h : ZMod n) (d : ℕ) : Prop where
  rank_eq : (kernels h).rank = d
  real : IsLeast {k : ℕ | Fits h k} d
  binary : IsLeast {k : ℕ | FitsBinary h k} d
  raw : IsLeast {k : ℕ | RawFit (energy h) k} d
  binary_raw : IsLeast {k : ℕ | RawFit (binaryEnergy h) k} d

theorem all_of_rank {h : ZMod n} {d : ℕ} (hd : (kernels h).rank = d) :
    AllMinima h d := by
  subst d
  exact ⟨rfl, optimal h, binary_optimal h, raw_optimal h, binary_raw_optimal h⟩

theorem minimum_all {h : ZMod n} (hh : h ≠ 0) : AllMinima h (result (profile h)) :=
  all_of_rank (minimum hh)

theorem zero_minimum (n : ℕ) [NeZero n] : AllMinima (0 : ZMod n) 0 :=
  all_of_rank (zero_rank n)

/-- The input modulus can have any coprime factorization. No requirement
is placed on the two reduced lags individually. -/
theorem composite_minimum (c : m.Coprime n) {h : ZMod (m*n)} (hh : h ≠ 0) :
    AllMinima h (result (combine (profile (ZMod.chineseRemainder c h).1)
                                 (profile (ZMod.chineseRemainder c h).2))) := by
  rw [← profile_mul c h]
  exact minimum_all hh

end CR

#print axioms CR.optimal
#print axioms CR.binary_optimal
#print axioms CR.raw_optimal
#print axioms CR.binary_raw_optimal
#print axioms CR.rank_balance
#print axioms CR.profile_mul
#print axioms CR.minimum_all
#print axioms CR.zero_minimum
#print axioms CR.composite_minimum
