# Shell maximality for the critical Dirac charge of a finite nucleus at fixed root mean square radius

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-24.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25610954.svg)](https://doi.org/10.5281/zenodo.25610954)

The critical charge of a nucleus is the charge at which the lowest electron level of the Dirac equation reaches the lower continuum. The paper finds the spherical charge distribution that makes it largest at given root mean square radius.

## Main results

- Among all spherical charge distributions of compact support, with finite potential at the centre and root mean square radius at most $R$, the thin shell of radius $R$ has the largest critical charge, and it is the only maximiser, for every $R>0$. This settles the shell maximality conjecture of an earlier paper, <https://doi.org/10.5281/zenodo.25571369>.
- The same is true at every radius with a moment of any order $p\ge1.892$ in place of the second. It fails at small radii for every $p<1.8705$.
- Certified critical charges of the shell, the uniform ball and a truncated Fermi law at root mean square radius 6, 7 and 8 fm.

The exact hypotheses are in the statements in the paper.

## Contents

- `dirac-coulomb-shell-maximality.pdf` and `paper.md`: the paper.
- `intro/`: a plain-language companion introduction.
- `figures/`: the figures and the scripts that draw them.
- `code/`: the certificate program in C99, integer arithmetic only.
- `results/`: its output.
- `lean/`: a Lean 4 check of steps of the hand proof.
- `PROVENANCE.md`: how the work was done.

## Verification

On Linux with gcc and Lean 4.36.0 (and Python 3 with matplotlib for the figures):

```
bash code/run_cert.sh
cd lean && lake build && lake env lean ShellMaximality/Axioms.lean
```

The certificate script builds the program at `-O0` and `-O2`, compares the two outputs and ends with `ALL CHECKS PASSED`. It takes several minutes. What the Lean files prove, and what they assume, is listed in `lean/README.md`.

## Licenses

The paper, introduction and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
