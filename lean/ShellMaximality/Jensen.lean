/-!
# Section 4: Jensen's inequality and the reduction to one sphere, for finite laws

A finite law is a list of triples `(w, x, y)` with weight `w >= 0`, `x > 0` and `y = 1/x`;
in the paper `x = max(r,s)`. Zero Mathlib.
-/
open Lean.Grind
universe u
set_option linter.unusedSectionVars false
namespace ShellMaximality
variable {K : Type u} [Field K] [LE K] [LT K] [Std.LawfulOrderLT K] [Std.IsLinearOrder K]
  [OrderedRing K]

theorem sq_nonneg' (x : K) : 0 ≤ x * x := by
  rcases Std.le_total (a := (0 : K)) (b := x) with h | h
  · exact OrderedRing.mul_nonneg h h
  · have h' : 0 ≤ -x := by grind
    have := OrderedRing.mul_nonneg h' h'
    grind

/-- The tangent line of `1/x` at `1/c`. -/
theorem tangent (c x y : K) (hx : 0 < x) (hxy : x * y = 1) : 2 * c - c * c * x ≤ y := by
  have h1 := OrderedRing.mul_nonneg (Std.le_of_lt hx) (sq_nonneg' (y - c))
  have h2 : x * ((y - c) * (y - c)) = y - 2 * c + c * c * x := by grind
  grind

/-- Weighted sum of a function over a finite law. -/
def wsum {A : Type u} (f : A → K) : List (K × A) → K
  | [] => 0
  | (w, x) :: l => w * f x + wsum f l

theorem wsum_mono {A : Type u} (f g : A → K) (l : List (K × A))
    (hw : ∀ p ∈ l, 0 ≤ p.1) (h : ∀ p ∈ l, f p.2 ≤ g p.2) : wsum f l ≤ wsum g l := by
  induction l with
  | nil => simp only [wsum]; exact Std.le_refl _
  | cons p l ih =>
    obtain ⟨w, x⟩ := p
    have i := ih (fun q hq => hw q (List.mem_cons_of_mem _ hq))
      (fun q hq => h q (List.mem_cons_of_mem _ hq))
    have a := hw (w, x) List.mem_cons_self
    have b := h (w, x) List.mem_cons_self
    simp only at a b
    have c : 0 ≤ g x - f x := by grind
    have d := OrderedRing.mul_nonneg a c
    simp only [wsum]
    grind

theorem wsum_affine {A : Type u} (f : A → K) (b c : K) (l : List (K × A)) :
    wsum (fun x => b + c * f x) l = b * wsum (fun _ => 1) l + c * wsum f l := by
  induction l with
  | nil => simp only [wsum]; grind
  | cons p l ih => obtain ⟨w, x⟩ := p; simp only [wsum]; grind

/-- Jensen's inequality (9) for a finite law: if `m` is the mean of `x` and `mi = 1/m`,
then `1/m <= sum w/x`. -/
theorem jensen_inv {A : Type u} (x y : A → K) (l : List (K × A)) (mi : K)
    (hw : ∀ p ∈ l, 0 ≤ p.1) (hx : ∀ p ∈ l, 0 < x p.2) (hy : ∀ p ∈ l, x p.2 * y p.2 = 1)
    (h1 : wsum (fun _ => 1) l = 1) (hm : wsum x l * mi = 1) : mi ≤ wsum y l := by
  have t := wsum_mono (fun a => 2 * mi + (-(mi * mi)) * x a) y l hw
    (fun p hp => by have := tangent mi (x p.2) (y p.2) (hx p hp) (hy p hp); grind)
  rw [wsum_affine, h1] at t
  grind

/-- Inequality (9) as used in the paper: `1/phi <= sum w max(r,s)`, where
`phi = sum w / max(r,s)` and `q = 1/phi`. -/
theorem inv_potential_le {A : Type u} (x y : A → K) (l : List (K × A)) (q : K)
    (hw : ∀ p ∈ l, 0 ≤ p.1) (hy0 : ∀ p ∈ l, 0 < y p.2) (hy : ∀ p ∈ l, x p.2 * y p.2 = 1)
    (h1 : wsum (fun _ => 1) l = 1) (hq : wsum y l * q = 1) : q ≤ wsum x l :=
  jensen_inv y x l q hw hy0 (fun p hp => by have := hy p hp; grind) h1 hq

/-- Proposition 4, finite laws: the Lagrange multiplier step. `g` is the one-sphere
functional, `m` the moment function, `L >= 0` the multiplier. If `h = g - g1 + L (m - 1)` is
nonnegative at every radius and the mean of `m` is at most `1`, then the mean of `g` is at
least `g1`. -/
theorem one_sphere {A : Type u} (g m : A → K) (g1 L : K) (l : List (K × A))
    (hw : ∀ p ∈ l, 0 ≤ p.1) (h1 : wsum (fun _ => 1) l = 1) (hL : 0 ≤ L)
    (hm : wsum m l ≤ 1) (hh : ∀ p ∈ l, 0 ≤ g p.2 - g1 + L * (m p.2 - 1)) :
    g1 ≤ wsum g l := by
  have t := wsum_mono (fun a => (g1 + L) + (-L) * m a) g l hw
    (fun p hp => by have := hh p hp; grind)
  rw [wsum_affine, h1] at t
  have c : 0 ≤ 1 - wsum m l := by grind
  have d := OrderedRing.mul_nonneg hL c
  grind

end ShellMaximality
