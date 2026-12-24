/-!
# Section 3: the test inequality

Pointwise algebra behind Proposition 3. Derivatives are given as hypotheses of the
form `du = ...`; `ri` stands for `1/r` and `e` for `1/(a * phi)`. Zero Mathlib.
-/
open Lean.Grind
universe u
set_option linter.unusedSectionVars false
namespace ShellMaximality
variable {B : Type u} [CommRing B]

/-- The completed square (7). -/
theorem completed_square (a rho phi e ri f df g t dt : B)
    (he : a * phi * e = 1) (hg : g = df - ri * f)
    (ht : dt = -(2 * ri * t) + (rho - a * phi) - a * phi * t ^ 2) :
    g ^ 2 * e + (rho - a * phi) * f ^ 2
      = (dt * f ^ 2 + 2 * t * f * df) + a * phi * (g * e - t * f) ^ 2 := by
  subst hg; subst ht; grind

/-- System (4) gives the Riccati equation (5) for `t = v/u`, multiplied by `u`. -/
theorem riccati (a rho phi ri u v du dv t dt : B)
    (hu : du = ri * u + a * phi * v) (hv : dv = -(ri * v) + (rho - a * phi) * u)
    (ht : t * u = v) (hd : dt * u + t * du = dv) :
    dt * u = (-(2 * ri * t) + (rho - a * phi) - a * phi * t ^ 2) * u := by
  subst hu; subst hv; subst ht; grind

/-- The derivative of `u v` along system (4). -/
theorem uv_derivative (a rho phi ri u v du dv : B)
    (hu : du = ri * u + a * phi * v) (hv : dv = -(ri * v) + (rho - a * phi) * u) :
    du * v + u * dv = a * phi * v ^ 2 + (rho - a * phi) * u ^ 2 := by
  subst hu; subst hv; grind

/-- The derivative of `r v` along system (4), used in Lemma 2. -/
theorem rv_derivative (a rho phi ri r u v dv : B) (hr : r * ri = 1)
    (hv : dv = -(ri * v) + (rho - a * phi) * u) :
    v + r * dv = (rho - a * phi) * r * u := by
  subst hv; grind

/-- With `f = u` the test function `g` equals `a phi0 v`. -/
theorem test_function (a phi0 ri u v du : B) (hu : du = ri * u + a * phi0 * v) :
    du - ri * u = a * phi0 * v := by
  subst hu; grind

/-- Integrand of (6) minus the derivative of `u v`: the integrand of (8). Here `q = 1/phi`. -/
theorem integrand_difference (a rho phi phi0 q u v : B) :
    (a * phi0 ^ 2 * v ^ 2 * q + (rho - a * phi) * u ^ 2)
        - (a * phi0 * v ^ 2 + (rho - a * phi0) * u ^ 2)
      = -(a * ((phi * u ^ 2 - phi0 ^ 2 * v ^ 2 * q) - (phi0 * u ^ 2 - phi0 * v ^ 2))) := by
  grind

end ShellMaximality
