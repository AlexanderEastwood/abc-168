import PairTransfer
import PairCert

/-! Three strict, nonvacuous minimal blockers for the same pair, for every cutoff. -/
noncomputable section
namespace FareyProfile.Vary

def MinimalAt (a : Pair) (R B : ℕ) : Prop :=
  1 < R ∧ Squarefree R ∧ (∀ p ∈ R.primeFactors, a.q < p) ∧
    ¬ Reverses a R B ∧ ∀ D : ℕ, 1 < D → D ∣ R → D ≠ R → Reverses a D B

def Strong (a : Pair) (R : ℕ) : Prop :=
  (∀ B, MinimalAt a R B) ∧ ∀ B : ℕ, (∀ S, Allowed a R S B → 0 < gap a (R*S)) ∧
    ∃ S, Allowed a R S B ∧ 0 < gap a S ∧ 0 < gap a (R*S)

private theorem divisors {l : List ℕ} (h : Seed.Valid l) (hp : ∀ p ∈ l, 17 < p)
    (ht : subtests l = true) (B D : ℕ) (hD : 1 < D) (hd : D ∣ l.prod) (hne : D ≠ l.prod) :
    Reverses examplePair D B := by
  obtain ⟨s,hm,rfl⟩ := all_divisors h hd
  have hsub := List.mem_sublists.mp hm
  have hv : Seed.Valid s := ⟨hsub.nodup h.nd,fun p hq => h.pr p (hsub.subset hq)⟩
  have hh := List.all_eq_true.mp ht s hm
  simp only [Bool.or_eq_true,decide_eq_true_eq,Bool.and_eq_true] at hh
  have ha := hh.resolve_left (not_or.mpr ⟨hD.ne',hne⟩)
  obtain ⟨ht',hu,hl,hpos⟩ := pre_sound hv ha.1
  have hn := negBox_sound hv ht' ha.2
  let : NeZero s.prod := ⟨hv.ne⟩
  rw [profile_eq] at hn
  apply reverses examplePair hv.odd hv.sq _ hu hl hn hpos B
  intro p hq
  rw [hv.factors] at hq
  exact hp p (hsub.subset (List.mem_toFinset.mp hq))

theorem certified {l : List ℕ} (h : Seed.Valid l) (hp : ∀ p ∈ l, 17 < p) (hr : 1 < l.prod)
    (hg : grid l = true) (ha : pre l 1150 = true) (ht : subtests l = true) :
    Strong examplePair l.prod := by
  let : NeZero l.prod := ⟨h.ne⟩
  have pr (p : ℕ) (hq : p ∈ l.prod.primeFactors) : examplePair.q < p := by
    rw [h.factors] at hq
    exact hp p (List.mem_toFinset.mp hq)
  have hs (z : ℝ) (hu : z ≤ 12) : 0 ≤ H examplePair l.prod z ∧
      (19/2 < z → 0 < H examplePair l.prod z) := by
    rw [← profile_eq]
    exact grid_sound h hg hu
  have hf (B S : ℕ) (hw : Allowed examplePair l.prod S B) : 0 < gap examplePair (l.prod*S) :=
    strict_blocked examplePair h.odd (fun z _ hu => (hs z hu).1)
      (fun z hl hu => (hs z hu.le).2 hl) hw
  constructor
  · intro B
    refine ⟨hr,h.sq,pr,?_,divisors h hp ht B⟩
    rintro ⟨S,hw,_,hn⟩
    exact hn.not_ge (hf B S hw).le
  intro B
  obtain ⟨_,hu,hl,hpos⟩ := pre_sound h ha
  exact ⟨hf B,positive_both examplePair h.odd h.sq pr hu hl
    ((hs _ hu.le).2 (by norm_num)) hpos B⟩

set_option maxHeartbeats 3000000

theorem size3 :
    (19*23*29 : ℕ).primeFactors.card = 3 ∧
      Strong examplePair (19*23*29) := by
  let l : List ℕ := [19,23,29]
  have h : Seed.Valid l := ⟨by decide +kernel,by norm_num [l]⟩
  have eq : l.prod = 19*23*29 := by decide +kernel
  rw [← eq]
  exact ⟨by rw [h.factors,List.toFinset_card_of_nodup h.nd]; rfl,
    certified h (by norm_num [l]) (by decide +kernel) (by decide +kernel)
      (by decide +kernel) (by decide +kernel)⟩

theorem size4 :
    (19*23*47*53 : ℕ).primeFactors.card = 4 ∧
      Strong examplePair (19*23*47*53) := by
  let l : List ℕ := [19,23,47,53]
  have h : Seed.Valid l := ⟨by decide +kernel,by norm_num [l]⟩
  have eq : l.prod = 19*23*47*53 := by decide +kernel
  rw [← eq]
  exact ⟨by rw [h.factors,List.toFinset_card_of_nodup h.nd]; rfl,
    certified h (by norm_num [l]) (by decide +kernel) (by decide +kernel)
      (by decide +kernel) (by decide +kernel)⟩

theorem size5 :
    (19*23*59*61*67 : ℕ).primeFactors.card = 5 ∧
      Strong examplePair (19*23*59*61*67) := by
  let l : List ℕ := [19,23,59,61,67]
  have h : Seed.Valid l := ⟨by decide +kernel,by norm_num [l]⟩
  have eq : l.prod = 19*23*59*61*67 := by decide +kernel
  rw [← eq]
  exact ⟨by rw [h.factors,List.toFinset_card_of_nodup h.nd]; rfl,
    certified h (by norm_num [l]) (by decide +kernel) (by decide +kernel)
      (by decide +kernel) (by decide +kernel)⟩

end FareyProfile.Vary
#print axioms FareyProfile.Vary.certified
#print axioms FareyProfile.Vary.size3
#print axioms FareyProfile.Vary.size4
#print axioms FareyProfile.Vary.size5
