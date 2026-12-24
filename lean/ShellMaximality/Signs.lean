import ShellMaximality.Jensen
/-!
# Section 5: signs of the derivative of Psi

The right sides of (13) and (14) are positive when `u v < 0`, `a > rho > 0`, `W >= 0`.
Zero Mathlib.
-/
open Lean.Grind
universe u
set_option linter.unusedSectionVars false
namespace ShellMaximality
variable {K : Type u} [Field K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K]
  [OrderedRing K]

/-- The bracket in (13) is at least `rho`. -/
theorem bracket_ge (a rho s : K) (ha : rho < a) (h0 : 0 < s) (h1 : s < 1) :
    rho ≤ a - s ^ 2 * (a - rho) := by
  have h2 := OrderedRing.mul_nonneg (Std.le_of_lt h0) (show 0 ≤ 1 - s by grind)
  have h3 : 0 ≤ 1 - s ^ 2 := by grind
  have h4 := OrderedRing.mul_nonneg h3 (show 0 ≤ a - rho by grind)
  grind

/-- Positivity of (13). `z = u v`. -/
theorem Psi_inside_pos (a rho s W z : K) (hr : 0 < rho) (ha : rho < a) (h0 : 0 < s)
    (h1 : s < 1) (hW : 0 ≤ W) (hz : z < 0) :
    0 < 2 * s * W - 2 * s * z * (a - s ^ 2 * (a - rho)) := by
  have b := bracket_ge a rho s ha h0 h1
  have b' : 0 < a - s ^ 2 * (a - rho) := by grind
  have c := OrderedRing.mul_pos (OrderedRing.mul_pos h0 (show 0 < -z by grind)) b'
  have d := OrderedRing.mul_nonneg (Std.le_of_lt h0) hW
  grind

/-- Positivity of (14). `z = u v`. -/
theorem Psi_outside_pos (rho s W v z : K) (hr : 0 < rho) (h1 : 1 < s) (hW : 0 ≤ W)
    (hz : z < 0) : 0 < 2 * v ^ 2 - 2 * rho * s * z + 2 * s * W := by
  have h0 : 0 < s := by have := OrderedRing.zero_lt_one (R := K); grind
  have c := OrderedRing.mul_pos (OrderedRing.mul_pos hr h0) (show 0 < -z by grind)
  have d := OrderedRing.mul_nonneg (Std.le_of_lt h0) hW
  have e := sq_nonneg' v
  grind

end ShellMaximality
