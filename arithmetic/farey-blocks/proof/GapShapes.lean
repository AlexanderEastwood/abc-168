import GapMeanDef
import SeedPieces

/-! Turning points of the two endpoint functions. -/
noncomputable section
namespace FareyProfile.Seed
open Set

def J19 : ℝ → ℝ := mean J [19]

theorem J_cont : ContinuousOn J (Ici 1) := by
  unfold J coreGap swapArm swapTent
  fun_prop (disch := intro x hx; simp at hx; linarith)

theorem J19_cont : ContinuousOn J19 (Ici 1) := by
  have hc := J_cont
  have hs : ContinuousOn (fun t => J (t*flatRatio 19)) (Ici 1) := by
    refine hc.comp (continuousOn_id.mul continuousOn_const) ?_
    intro x hx
    change 1 ≤ x * flatRatio 19
    change 1 ≤ x at hx
    norm_num [flatRatio]
    linarith
  simp only [J19,mean]
  exact (continuousOn_const.mul hc).add (continuousOn_const.mul hs)

private theorem glue {f : ℝ → ℝ} {a b c : ℝ}
    (hab : a ≤ b) (hbc : b ≤ c) (hl : MonotoneOn f (Icc a b))
    (hr : MonotoneOn f (Icc b c)) : MonotoneOn f (Icc a c) := by
  intro x hx y hy h
  rcases le_total y b with h1|h1
  · exact hl ⟨hx.1,h.trans h1⟩ ⟨hy.1,h1⟩ h
  rcases le_total b x with h2|h2
  · exact hr ⟨h2,hx.2⟩ ⟨h1,hy.2⟩ h
  exact (hl ⟨hx.1,h2⟩ ⟨hab,le_rfl⟩ h2).trans (hr ⟨le_rfl,hbc⟩ ⟨h1,hy.2⟩ h1)

private theorem piece {a b A C t : ℝ} (ht : 0 < t)
    (h : ∀ {x : ℝ}, a ≤ x → x ≤ b → 233866151164800 * coreGap x 1 = A-C*x)
    (hl : a*t ≤ 12) (hu : 12 ≤ b*t) :
    233866151164800 * J t = A*t-C*12 := by
  have h1 := h ((le_div_iff₀ ht).mpr hl) ((div_le_iff₀ ht).mpr hu)
  rw [J,mul_left_comm,h1]
  field_simp

private theorem j0 {t : ℝ} (h : t ∈ Icc (240/209) (36/29)) :
    233866151164800 * J t = (2192773316)*t-(205528380)*12 := by
  obtain ⟨hl,hu⟩ := h
  exact piece (by linarith) seg0 (by linarith) (by linarith)

private theorem m0 : MonotoneOn J (Icc (240/209) (36/29)) := by
  intro x hx y hy h
  linarith only [j0 hx,j0 hy,h]


private theorem j1 {t : ℝ} (h : t ∈ Icc (60/53) (240/209)) :
    233866151164800 * J t = (678088661)*t-(60582480)*12 := by
  obtain ⟨hl,hu⟩ := h
  exact piece (by linarith) seg1 (by linarith) (by linarith)

private theorem m1 : MonotoneOn J (Icc (60/53) (240/209)) := by
  intro x hx y hy h
  linarith only [j1 hx,j1 hy,h]


private theorem j2 {t : ℝ} (h : t ∈ Icc (360/319) (60/53)) :
    233866151164800 * J t = (752913425)*t-(67641420)*12 := by
  obtain ⟨hl,hu⟩ := h
  exact piece (by linarith) seg2 (by linarith) (by linarith)

private theorem m2 : MonotoneOn J (Icc (360/319) (60/53)) := by
  intro x hx y hy h
  linarith only [j2 hx,j2 hy,h]


private theorem j3 {t : ℝ} (h : t ∈ Icc (9/8) (360/319)) :
    233866151164800 * J t = (2551047840)*t-(236744970)*12 := by
  obtain ⟨hl,hu⟩ := h
  exact piece (by linarith) seg3 (by linarith) (by linarith)

private theorem m3 : MonotoneOn J (Icc (9/8) (360/319)) := by
  intro x hx y hy h
  linarith only [j3 hx,j3 hy,h]


private theorem j4 {t : ℝ} (h : t ∈ Icc (144/133) (9/8)) :
    233866151164800 * J t = (283449760)*t-(24157650)*12 := by
  obtain ⟨hl,hu⟩ := h
  exact piece (by linarith) seg4 (by linarith) (by linarith)

private theorem m4 : MonotoneOn J (Icc (144/133) (9/8)) := by
  intro x hx y hy h
  linarith only [j4 hx,j4 hy,h]


private theorem j5 {t : ℝ} (h : t ∈ Icc (15/14) (144/133)) :
    233866151164800 * J t = (451099585)*t-(39283950)*12 := by
  obtain ⟨hl,hu⟩ := h
  exact piece (by linarith) seg5 (by linarith) (by linarith)

private theorem m5 : MonotoneOn J (Icc (15/14) (144/133)) := by
  intro x hx y hy h
  linarith only [j5 hx,j5 hy,h]


private theorem j6 {t : ℝ} (h : t ∈ Icc (45/44) (15/14)) :
    233866151164800 * J t = (264743569)*t-(22645020)*12 := by
  obtain ⟨hl,hu⟩ := h
  exact piece (by linarith) seg6 (by linarith) (by linarith)

private theorem m6 : MonotoneOn J (Icc (45/44) (15/14)) := by
  intro x hx y hy h
  linarith only [j6 hx,j6 hy,h]


private theorem j7 {t : ℝ} (h : t ∈ Icc (1) (45/44)) :
    233866151164800 * J t = (-18706191)*t-(-1512630)*12 := by
  obtain ⟨hl,hu⟩ := h
  exact piece (by linarith) seg7 (by linarith) (by linarith)

theorem j_down : AntitoneOn J (Icc 1 (45/44)) := by
  intro x hx y hy h
  linarith only [j7 hx,j7 hy,h]

theorem j_up : MonotoneOn J (Icc (45/44) (6/5)) := by
  have g5 := glue (by norm_num) (by norm_num) m6 m5
  have g4 := glue (by norm_num) (by norm_num) g5 m4
  have g3 := glue (by norm_num) (by norm_num) g4 m3
  have g2 := glue (by norm_num) (by norm_num) g3 m2
  have g1 := glue (by norm_num) (by norm_num) g2 m1
  have g0 := glue (by norm_num) (by norm_num) g1 m0
  exact g0.mono (Icc_subset_Icc le_rfl (by norm_num))

theorem j_base : J 1 ≤ J (41/40) := by
  linarith only [j7 (t:=1) (by norm_num),j6 (t:=41/40) (by norm_num)]

private theorem j_mix (t : ℝ) :
    322 * J19 t = 304 * J t + 18 * J (t*(19/18)) := by
  norm_num [J19,mean,prob,flatRatio]
  ring

private theorem early {t : ℝ} (h : t ∈ Icc 1 (135/133)) :
    233866151164800 * 322 * J19 t =
      304 * ((-18706191)*t-(-1512630)*12) + 18 * (264743569*(t*(19/18))-22645020*12) := by
  obtain ⟨a,b⟩ := h
  linarith only [j_mix t, j7 (t:=t) ⟨a,by linarith⟩,
    j6 (t:=t*(19/18)) ⟨by linarith,by linarith⟩]

private theorem middle {t : ℝ} (h : t ∈ Icc (135/133) (45/44)) :
    233866151164800 * 322 * J19 t =
      304 * ((-18706191)*t-(-1512630)*12) + 18 * (451099585*(t*(19/18))-39283950*12) := by
  obtain ⟨a,b⟩ := h
  linarith only [j_mix t, j7 (t:=t) ⟨by linarith,b⟩,
    j5 (t:=t*(19/18)) ⟨by linarith,by linarith⟩]

theorem j19_down : AntitoneOn J19 (Icc 1 (135/133)) := by
  intro x hx y hy h
  linarith only [early hx,early hy,h]

theorem j19_up : MonotoneOn J19 (Icc (135/133) (10/9)) := by
  refine glue (b:=45/44) (by norm_num) (by norm_num) ?_ ?_
  · intro x hx y hy h
    linarith only [middle hx,middle hy,h]
  intro x hx y hy h
  obtain ⟨a,b⟩ := hx
  obtain ⟨c,d⟩ := hy
  have h1 := j_up (a:=x) (b:=y) ⟨a,by linarith⟩ ⟨c,by linarith⟩ h
  have h2 := j_up (a:=x*(19/18)) (b:=y*(19/18))
    ⟨by linarith,by linarith⟩ ⟨by linarith,by linarith⟩ (by linarith)
  linarith only [j_mix x, j_mix y, h1,h2]

theorem j19_base : J19 1 ≤ J19 (47/46) := by
  linarith only [early (t:=1) (by norm_num),middle (t:=47/46) (by norm_num)]

end FareyProfile.Seed
#print axioms FareyProfile.Seed.j_down
#print axioms FareyProfile.Seed.j_up
#print axioms FareyProfile.Seed.j_base
#print axioms FareyProfile.Seed.j19_down
#print axioms FareyProfile.Seed.j19_up
#print axioms FareyProfile.Seed.j19_base
