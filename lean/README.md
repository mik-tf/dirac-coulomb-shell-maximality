# ShellMaximality: Lean 4 check of the algebra in Sections 3 to 5

Lean 4.36.0, no Mathlib, no `sorry`, no custom axioms.

| Module | Content |
|---|---|
| `Comparison` | completed square (7), Riccati equation (5), derivative of `u v`, integrand of (8) |
| `Jensen` | Jensen's inequality (9) and the Lagrange multiplier step of Proposition 4, for finite laws |
| `Kernel` | derivative identities (11) to (14) for `p = 2` |
| `Signs` | the bracket in (13) is at least `rho`; the right sides of (13) and (14) are positive |
| `Axioms` | `#print axioms` for each of the 21 theorems |

Derivatives enter as hypotheses given by the differential equations. The existence and decay of
the solutions, the sign lemma (Lemma 2, `u v < 0`), the integrals, general laws and the interval
computations are not formalised.

Run `lake build`, `lake env lean ShellMaximality/Axioms.lean` and
`lake env leanchecker ShellMaximality`. The recorded output is in `../results/lean_audit.txt`.
