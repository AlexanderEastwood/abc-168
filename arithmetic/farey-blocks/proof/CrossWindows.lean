import CrossNested
import CrossCap

/-!
Translate nested density intervals to nested score intervals for the
common core. Reciprocation reverses the order of the two windows.
-/
noncomputable section
namespace FareyProfile

private def coreScore : ℝ := 2 / ((16/27)*baseWeight (1/7)*baseWeight (1/11))

private theorem score_window {B T : ℕ} {l u : ℝ} (ht : 0 < T)
    (htail : ∀ p ∈ T.primeFactors, max B 11 < p)
    (hl : 0 < l) (hu : 0 < u)
    (hlo : coreScore/u < floorDensity T) (hhi : floorDensity T < coreScore/l) :
    l < 2/floorDensity (swapBase T) ∧ 2/floorDensity (swapBase T) < u := by
  have hf := (floor_bounds T).1
  have he : 2/floorDensity (swapBase T) = coreScore / floorDensity T := by
    rw [swap_floor ht (fun p hp => (le_max_right _ _).trans_lt (htail p hp)),coreScore,div_div]
  rw [he,lt_div_iff₀ hf,div_lt_iff₀ hf,mul_comm l,mul_comm u]
  exact ⟨(lt_div_iff₀ hl).mp hhi,(div_lt_iff₀ hu).mp hlo⟩

theorem swap_windows_general {l u v w ε : ℝ} (hl : 19/2 < l) (hlu : l < u)
    (huv : u ≤ v) (hvw : v < w) (hε : 0 < ε) (B : ℕ) :
    ∃ S T : ℕ, S ∣ T ∧ S < T ∧
      (0 < S ∧ Odd S ∧ Squarefree S ∧ (∀ p ∈ S.primeFactors, max B 11 < p) ∧
        l < 2/floorDensity (swapBase S) ∧ 2/floorDensity (swapBase S) < u ∧ beta S < ε) ∧
      (0 < T ∧ Odd T ∧ Squarefree T ∧ (∀ p ∈ T.primeFactors, max B 11 < p) ∧
        v < 2/floorDensity (swapBase T) ∧ 2/floorDensity (swapBase T) < w ∧ beta T < ε) := by
  have hc : 0 < coreScore := by norm_num [coreScore,baseWeight]
  have hcl : coreScore < l := lt_trans (by norm_num [coreScore,baseWeight]) hl
  have h₁ := hc.trans hcl
  have h₂ := h₁.trans hlu
  have h₃ := h₂.trans_le huv
  have h₄ := h₃.trans hvw
  obtain ⟨S,T,hd,hst,⟨hs,hos,hss,hbs,hls,hus,hes⟩,ht,hot,hst',hbt,hlt,hut,het⟩ :=
    nested_crossing (div_pos hc h₄) (div_lt_div_of_pos_left hc h₃ hvw)
      (div_le_div_of_nonneg_left hc.le h₂ huv) (div_lt_div_of_pos_left hc h₁ hlu)
      ((div_lt_one h₁).mpr hcl) hε (max B 11)
  obtain ⟨hl₁,hu₁⟩ := score_window hs hbs h₁ h₂ hls hus
  obtain ⟨hl₂,hu₂⟩ := score_window ht hbt h₃ h₄ hlt hut
  exact ⟨S,T,hd,hst,⟨hs,hos,hss,hbs,hl₁,hu₁,hes⟩,ht,hot,hst',hbt,hl₂,hu₂,het⟩

theorem swap_windows (B : ℕ) :
    ∃ S T : ℕ, S ∣ T ∧ S < T ∧
      (0 < S ∧ Odd S ∧ Squarefree S ∧ (∀ p ∈ S.primeFactors, max B 11 < p) ∧
        477/50 < 2/floorDensity (swapBase S) ∧ 2/floorDensity (swapBase S) < 48/5 ∧
        beta S < 1/100000) ∧
      (0 < T ∧ Odd T ∧ Squarefree T ∧ (∀ p ∈ T.primeFactors, max B 11 < p) ∧
        296/25 < 2/floorDensity (swapBase T) ∧ 2/floorDensity (swapBase T) < 593/50 ∧
        beta T < 1/100000) :=
  swap_windows_general (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) B

end FareyProfile
#print axioms FareyProfile.swap_windows_general
#print axioms FareyProfile.swap_windows
