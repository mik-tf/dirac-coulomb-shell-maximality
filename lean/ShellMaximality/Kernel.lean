/-!
# Section 5: derivatives of the kernel

`si` stands for `1/s`. `U`, `W` are the two integrals of Section 5 and `dU`, `dW` their
derivatives. Zero Mathlib.
-/
open Lean.Grind
universe u
set_option linter.unusedSectionVars false
namespace ShellMaximality
variable {B : Type u} [CommRing B]

/-- Identity (11) for `p = 2`: `g0' + M s = - s B`. -/
theorem h_derivative (s si U W M : B) (hs : s * si = 1) :
    (-(U * si ^ 2) - W) + M * s = -(s * (U * si ^ 3 + W * si - M)) := by
  grind

/-- Identity (12) for `p = 2`, inside the shell. -/
theorem B_derivative_inside (s si U W u v dU dW : B) (hs : s * si = 1)
    (hU : dU = u ^ 2) (hW : dW = v ^ 2) :
    dU * si ^ 3 - 3 * U * si ^ 4 + dW * si - W * si ^ 2
      = -((3 * U + s ^ 2 * W - s * u ^ 2 - s ^ 3 * v ^ 2) * si ^ 4) := by
  subst hU; subst hW; grind

/-- Identity (12) for `p = 2`, outside the shell. -/
theorem B_derivative_outside (s si U W u v dU dW : B) (hs : s * si = 1)
    (hU : dU = u ^ 2) (hW : dW = v ^ 2 * si ^ 2) :
    dU * si ^ 3 - 3 * U * si ^ 4 + dW * si - W * si ^ 2
      = -((3 * U + s ^ 2 * W - s * u ^ 2 - s * v ^ 2) * si ^ 4) := by
  subst hU; subst hW; grind

/-- Identity (13). The left side is the derivative of
`Psi = 3 U + s^2 W - s u^2 - s^3 v^2`. -/
theorem Psi_derivative_inside (a rho s si W u v du dv dU dW : B) (hs : s * si = 1)
    (hU : dU = u ^ 2) (hW : dW = v ^ 2)
    (hu : du = si * u + a * v) (hv : dv = -(si * v) + (rho - a) * u) :
    3 * dU + (2 * s * W + s ^ 2 * dW) - (u ^ 2 + 2 * s * u * du)
        - (3 * s ^ 2 * v ^ 2 + 2 * s ^ 3 * v * dv)
      = 2 * s * W - 2 * s * (u * v) * (a - s ^ 2 * (a - rho)) := by
  subst hU; subst hW; subst hu; subst hv; grind

/-- Identity (14). The left side is the derivative of
`Psi = 3 U + s^2 W - s u^2 - s v^2`. -/
theorem Psi_derivative_outside (a rho s si W u v du dv dU dW : B) (hs : s * si = 1)
    (hU : dU = u ^ 2) (hW : dW = v ^ 2 * si ^ 2)
    (hu : du = si * u + a * si * v) (hv : dv = -(si * v) + (rho - a * si) * u) :
    3 * dU + (2 * s * W + s ^ 2 * dW) - (u ^ 2 + 2 * s * u * du)
        - (v ^ 2 + 2 * s * v * dv)
      = 2 * v ^ 2 - 2 * rho * s * (u * v) + 2 * s * W := by
  subst hU; subst hW; subst hu; subst hv; grind

end ShellMaximality
