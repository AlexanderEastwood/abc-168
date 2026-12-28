import PairBridge
import SeedList

/-! A two-argument interval extension for the (7,17) score. -/
namespace FareyProfile.Vary

def examplePair : Pair := ⟨7,17,by decide,by decide,by decide,by decide⟩

def itent (a b c n x y : ℕ) :=
  min (a*(2*x) - a*(19*n)) (b*n - c*y)

def ileft (n x y : ℕ) :=
  11358856*(238*itent 36 128 12 n x y + itent 36 128 12 (17*n) (16*x) (16*y))

def iright (n x y : ℕ) :=
  50421*(28*itent 256 338 32 n x y + itent 256 338 32 (7*n) (6*x) (6*y))

def box : List ℕ → ℕ → ℕ → ℕ → ℕ × ℕ
  | [], n,x,y => (ileft n x y, iright n y x)
  | p::l,n,x,y =>
    let s := box l n x y
    let t := box l (n*p) (x*(p-1)) (y*(p-1))
    (p*(p-3)*s.1 + t.1, p*(p-3)*s.2 + t.2)

noncomputable section
def rt (a b c n x y : ℝ) := max 0 (min (a*(2*x) - a*(19*n)) (b*n - c*y))
def rl (n x y : ℝ) :=
  11358856*(238*rt 36 128 12 n x y + rt 36 128 12 (17*n) (16*x) (16*y))
def rr (n x y : ℝ) :=
  50421*(28*rt 256 338 32 n x y + rt 256 338 32 (7*n) (6*x) (6*y))

def rect : List ℕ → ℝ → ℝ → ℝ → ℝ
  | [], n,x,y => rl n x y - rr n y x
  | p::l,n,x,y => ((p*(p-3):ℕ):ℝ)*rect l n x y +
      rect l (n*p) (x*((p-1:ℕ):ℝ)) (y*((p-1:ℕ):ℝ))

private theorem subcast (u v : ℕ) : ((u-v:ℕ):ℝ) = max 0 ((u:ℝ) - v) := by
  rcases le_total v u with h|h
  · rw [Nat.cast_sub h,max_eq_right (sub_nonneg.mpr (by exact_mod_cast h))]
  rw [Nat.sub_eq_zero_of_le h,Nat.cast_zero,max_eq_left (sub_nonpos.mpr (by exact_mod_cast h))]

private theorem tentcast (a b c n x y : ℕ) :
    (itent a b c n x y : ℝ) = rt a b c n x y := by
  rw [itent,Nat.cast_min,subcast,subcast,rt,max_min_distrib_left]
  push_cast
  rfl

theorem box_eq (l : List ℕ) (n x y : ℕ) :
    ((box l n x y).1 : ℝ) - (box l n x y).2 = rect l n x y := by
  induction l generalizing n x y with
  | nil =>
    simp only [box,ileft,iright,rect,rl,rr,Nat.cast_mul,Nat.cast_add,Nat.cast_ofNat,tentcast]
  | cons p l ih =>
    simp only [box,rect,Nat.cast_add,Nat.cast_mul]
    rw [← ih n x y]
    have ht := ih (n*p) (x*(p-1)) (y*(p-1))
    simp only [Nat.cast_mul] at ht
    rw [← ht]
    ring

theorem rect_mono (l : List ℕ) (n : ℝ) {x x' y y' : ℝ} (hx : x ≤ x') (hy : y' ≤ y) :
    rect l n x y ≤ rect l n x' y' := by
  induction l generalizing n x x' y y' with
  | nil =>
    simp only [rect,rl,rr,rt]
    gcongr
  | cons p l ih =>
    rw [rect,rect]
    exact add_le_add (mul_le_mul_of_nonneg_left (ih _ hx hy) (by positivity))
      (ih _ (mul_le_mul_of_nonneg_right hx (by positivity))
        (mul_le_mul_of_nonneg_right hy (by positivity)))

private theorem scaled_leaf {n : ℝ} (hn : 0 < n) (z : ℝ) :
    rect [] n (n*z) (n*z) = 31669394874679296 * n * H examplePair 1 z := by
  rw [H_one]
  change rect [] n (n*z) (n*z) = _ * n * (swapArm 7 17 z 1 - swapArm 17 7 z 1)
  have t1 : rt 36 128 12 n (n*z) (n*z) =
      (84*n) * swapTent 7 z 1 := by
    rw [rt,swapTent,mul_max_of_nonneg _ _ (by positivity),mul_zero,mul_min_of_nonneg _ _ (by positivity)]
    congr 2 <;> ring
  have t2 : rt 36 128 12 (17*n) (16*(n*z)) (16*(n*z)) =
      (1344*n) * swapTent 7 z (17/(17-1)*1) := by
    rw [rt,swapTent,mul_max_of_nonneg _ _ (by positivity),mul_zero,mul_min_of_nonneg _ _ (by positivity)]
    congr 2 <;> ring
  have t3 : rt 256 338 32 n (n*z) (n*z) =
      (544*n) * swapTent 17 z 1 := by
    rw [rt,swapTent,mul_max_of_nonneg _ _ (by positivity),mul_zero,mul_min_of_nonneg _ _ (by positivity)]
    congr 2 <;> ring
  have t4 : rt 256 338 32 (7*n) (6*(n*z)) (6*(n*z)) =
      (3264*n) * swapTent 17 z (7/(7-1)*1) := by
    rw [rt,swapTent,mul_max_of_nonneg _ _ (by positivity),mul_zero,mul_min_of_nonneg _ _ (by positivity)]
    congr 2 <;> ring
  rw [rect,rl,rr,t1,t2,t3,t4,swapArm,swapArm]
  ring

def weight (l : List ℕ) : ℝ := (l.map fun p : ℕ => (p:ℝ)^2-1).prod * 31669394874679296

theorem weight_pos {l : List ℕ} (h : Seed.Valid l) : 0 < weight l := by
  apply mul_pos _ (by norm_num)
  apply List.prod_pos
  intro a ha
  obtain ⟨p,hp,rfl⟩ := List.mem_map.mp ha
  have : (11:ℝ) < p := by exact_mod_cast (h.pr p hp).2
  nlinarith


def profile (l : List ℕ) (z : ℝ) : ℝ :=
  if h : l.prod = 0 then 0 else
    letI : NeZero l.prod := ⟨h⟩
    H examplePair l.prod z

theorem profile_eq (l : List ℕ) [NeZero l.prod] (z : ℝ) :
    profile l z = H examplePair l.prod z := by simp [profile,NeZero.ne l.prod]

theorem profile_cons {l : List ℕ} {p : ℕ} (h : Seed.Valid (p::l)) {z : ℝ} (hz : z ≤ 12) :
    profile (p::l) z = unitMass p * profile l z +
      flatMass p * flatRatio p * profile l (z/flatRatio p) := by
  obtain ⟨hp,hp'⟩ := h.pr p List.mem_cons_self
  let : NeZero p := ⟨hp.ne_zero⟩
  let : NeZero l.prod := ⟨h.tail.ne⟩
  let : NeZero (p::l).prod := ⟨h.ne⟩
  rw [profile_eq,profile_eq,profile_eq]
  exact H_cons examplePair h.tail.odd hp (by omega) h.cop hz

theorem rect_eq {l : List ℕ} (h : Seed.Valid l) {n : ℝ} (hn : 0 < n)
    {z : ℝ} (hz : z ≤ 12) :
    rect l n (n*z) (n*z) = weight l * n * profile l z := by
  induction l generalizing n z with
  | nil => simpa [weight,profile] using scaled_leaf hn z
  | cons p l ih =>
    obtain ⟨hp,hh⟩ := h.pr p List.mem_cons_self
    have hp' : (11:ℝ) < p := by exact_mod_cast hh
    have hp0 : (0:ℝ) < p := by linarith
    have h1 : 0 < (p:ℝ)-1 := by linarith
    have h2 : 0 < (p:ℝ)^2-1 := by nlinarith
    have hw := (sparse_weights (show 5 ≤ p by omega)).2.2
    have hl : z/flatRatio p ≤ 12 :=
      (div_le_iff₀ (zero_lt_one.trans_le hw)).mpr (by linarith)
    have he : n*z*((p-1:ℕ):ℝ) = n*p*(z/flatRatio p) := by
      rw [Nat.cast_sub hp.pos,Nat.cast_one,flatRatio]
      field_simp
    have hs : weight (p::l) = ((p:ℝ)^2-1)*weight l := by
      simp only [weight,List.map_cons,List.prod_cons,mul_assoc]
    rw [rect,he,ih h.tail hn hz,ih h.tail (mul_pos hn hp0) hl,hs,profile_cons h hz,
      Nat.cast_mul,Nat.cast_sub (by omega : 3 ≤ p),Nat.cast_ofNat,unitMass,flatMass,flatRatio]
    have h3 : (p:ℝ)^2-1 = ((p:ℝ)+1)*((p:ℝ)-1) := by ring
    rw [h3]
    field_simp

end
end FareyProfile.Vary
#print axioms FareyProfile.Vary.box_eq
#print axioms FareyProfile.Vary.rect_mono
#print axioms FareyProfile.Vary.rect_eq
