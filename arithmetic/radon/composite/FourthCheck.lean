import Fourth

/-! Check the discrepancy directly against the two concrete matrix traces. -/
open FareyMoment

example : Matrix.trace (realA 24 ^ 4) = 534528 := trace_twenty_four

example : Matrix.trace (realA 8 ^ 4) * Matrix.trace (realA 3 ^ 4) + 96 * (24:ℝ)^2 =
    506880 := by
  rw [real_trace, real_trace]
  unfold total
  rw [count_eight,diag_eight,count_three,diag_three]
  norm_num

example : Matrix.trace (realA 24 ^ 4) -
    (Matrix.trace (realA 8 ^ 4) * Matrix.trace (realA 3 ^ 4) + 96 * (24:ℝ)^2) =
    27648 := by
  rw [trace_twenty_four,real_trace,real_trace]
  unfold total
  rw [count_eight,diag_eight,count_three,diag_three]
  norm_num

#print axioms FareyMoment.fourth_trace
#print axioms FareyMoment.real_trace
#print axioms FareyMoment.trace_twenty_four
#print axioms FareyMoment.trace_prediction
