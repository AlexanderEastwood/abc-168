import GapMean
import GapEnvelope
import SeedEval
import GapShapes

/-! Two finite endpoint tests extend to every componentwise larger list.
The second folds the fixed prime 19 before taking a running supremum. -/
noncomputable section
namespace FareyProfile.Seed

theorem box_23 {l : List ℕ} (hl : Valid l) (h : BoundedBy [23,29,31,37,41] l) :
    H l.prod 12 < 0 ∧ 19/24 < floorDensity l.prod := by
  have hv : Valid [23,29,31,37,41] := ⟨by decide +kernel,by norm_num⟩
  have he := mean_env hv (a:=45/44) (b:=41/40) (d:=6/5)
    (by norm_num) (by norm_num) (by norm_num) j_down j_up j_base
    (by norm_num [flatRatio]) (by norm_num [flatRatio])
  have hm := mean_le (to_env J_cont) h hv
  rw [he] at hm
  have hn := (mean_neg_iff hv).mpr (neg_pass _ hv (by decide +kernel))
  refine ⟨mean_neg hl (hm.trans_lt hn),lt_of_lt_of_le ?_ (density_le h hl hv)⟩
  rw [floorDensity,hv.factors,List.prod_toFinset _ hv.nd]
  norm_num [baseWeight]

theorem box_19 {ps : List ℕ} (hl : Valid (19::ps)) (h : BoundedBy [37,41,43,47] ps) :
    H (19::ps).prod 12 < 0 ∧ 19/24 < floorDensity (19::ps).prod := by
  have hv : Valid [19,37,41,43,47] := ⟨by decide +kernel,by norm_num⟩
  have he := mean_env hv.tail (a:=135/133) (b:=47/46) (d:=10/9)
    (by norm_num) (by norm_num) (by norm_num) j19_down j19_up j19_base
    (by norm_num [flatRatio]) (by norm_num [flatRatio])
  have hm := mean_le (to_env J19_cont) h hv.tail
  rw [he] at hm
  have hn := (mean_neg_iff hv).mpr (neg_pass _ hv (by decide +kernel))
  rw [mean_swap] at hn
  refine ⟨mean_neg hl ?_,lt_of_lt_of_le ?_ (density_le (.cons le_rfl h) hl hv)⟩
  · rw [mean_swap]
    exact hm.trans_lt hn
  · rw [floorDensity,hv.factors,List.prod_toFinset _ hv.nd]
    norm_num [baseWeight]

end FareyProfile.Seed
#print axioms FareyProfile.Seed.box_23
#print axioms FareyProfile.Seed.box_19
