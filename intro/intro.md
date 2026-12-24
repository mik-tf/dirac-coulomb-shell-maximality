---
title: "Which shape of nucleus postpones the critical charge longest?"
description: "A plain-language companion introduction to a proof that the thin shell has the largest critical Dirac charge at fixed root mean square radius"
author: "Michaël Perreault"
date: "2026-12-24"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Which shape postpones the critical charge longest?"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** This companion introduction explains the ideas behind *Shell maximality for the critical Dirac charge of a finite nucleus at fixed root mean square radius*: what the critical charge of a nucleus is, why a thin shell of charge is the shape that postpones it longest, how a completed square proves this at once for every spherical shape of finite extent whose potential is finite at the centre, and how much of the charge distribution one has to know.

**Keywords.** Dirac equation; critical charge; finite nucleus; charge distribution; Jensen's inequality; certified computation.

*Version 1.0.1, 2026-12-24. DOI: [10.5281/zenodo.25610954](https://doi.org/10.5281/zenodo.25610954). This text is licensed under CC BY 4.0.*

# The question {#sec.question}

An electron bound to a nucleus of charge $Z$ sits lower in energy as $Z$ grows. For heavy nuclei the right equation is Dirac's. With a point nucleus its lowest energy stops making sense when $Z$ passes 137. Pomeranchuk and Smorodinsky pointed out in 1945 that a real nucleus, which has a size, does not have this problem [PS45]. The energy keeps falling past 137, and at some larger charge it reaches $-mc^2$, the top of the band of negative-energy states. That charge is the *critical charge*. Beyond it the vacuum is expected to become unstable and to emit positrons [ZP72; RG77].

For nuclei of realistic size the critical charge of a bare nucleus is close to 170. Its exact value depends on how the charge is spread inside the nucleus. The question of the paper is which spreading makes the critical charge as large as possible, when the size of the nucleus is fixed.

# What is held fixed {#sec.size}

The word size needs care. If one fixes the outer radius, the answer is easy. A thin shell, with all its charge on the surface, attracts the electron less at every point than any other nucleus that fits inside the same sphere. The weakest attraction needs the most charge to become critical.

Electron scattering mainly measures a different quantity, the *root mean square radius*: the square root of the average of $r^2$ over the charge. When this is fixed, a ball of uniform charge has to be larger than the shell, by the factor $\sqrt{5/3}\approx1.29$. The ball attracts more strongly near the centre, but the shell attracts more strongly near its own radius. Neither potential is below the other everywhere, so a simple comparison decides nothing.

An earlier paper [Per26] conjectured that the shell still wins, and proved it for small nuclei of a given shape and for shapes without too much charge near the centre. The new paper proves it for every size and for every spherical shape of finite extent whose potential is finite at the centre.

# The idea of the proof {#sec.idea}

At the critical charge the electron is described by two functions $u(r)$ and $v(r)$ of the distance from the centre. Only their ratio matters, and it satisfies an equation with a square in it, a Riccati equation. The first step is to complete that square. The result is a test. Take the wave function of the shell at its critical charge and put it into one integral, which also contains the potential of the new nucleus. If the integral is negative, the critical charge of the new nucleus is smaller than that of the shell. This is a rigorous statement, not a first-order approximation, because the square that is left over always has the same sign.

The second step uses the fact that every spherical charge distribution is a mixture of thin shells. One part of the integral is linear in the potential, so it splits into one term for each shell. The other part contains the reciprocal of the potential. Here Jensen's inequality, the statement that the average of a convex function is at least the function of the average, gives a bound that splits in the same way. What remains is a claim about a function of one variable: moving the shell from radius $R$ to any other radius $s$ must change the integral by an amount with a known sign, once a multiple of $s^2-R^2$ has been added to account for the fixed mean of $r^2$.

The third step proves that claim. Inside the shell the wave function is elementary, and outside it the potential is exactly that of a point charge. In both regions a combination of $u^2$, $v^2$ and their integrals turns out to be always increasing, which can be read off from the differential equations by hand.

# The numbers {#sec.numbers}

The paper also gives critical charges with proved digits. For a root mean square radius of 7 fm the shell has critical charge $169.8609\ldots$ and the uniform ball $169.7333\ldots$. A truncated Fermi law, a ball with a soft edge that is closer to a real nucleus, has $169.6990\ldots$. The theorem says that no spherical shape of that size, of finite extent and with a finite potential at its centre, can exceed the first number.

![Critical charge of three shapes, compared with that of the thin shell, at root mean square radius 6, 7 and 8 fm. All values are certified in the paper.](figures/critical_charges.png){width=80%}

<!-- audio-description
Dot plot with three rows, for radii of 6, 7 and 8 femtometres. In every row the thin shell is at zero on the right. The uniform ball is about 0.12 to 0.14 units of charge to its left, and the Fermi law about 0.16 to 0.17 units to its left.
-->

For the three shapes computed here the differences are below $0.2$ units of charge.

# Which average is needed {#sec.moment}

The root mean square radius uses the average of $r^2$. One can ask whether the average of another power $r^p$ would do. The paper shows that any $p$ from $1.892$ upwards is enough at every radius, and that any $p$ below $1.8705$ fails for small nuclei. What defeats the shell there is a nucleus with a tiny part of its charge near the centre and the rest on a slightly larger shell. So the exponent 2 is not special, but it cannot be lowered much. In particular the ordinary mean radius, $p=1$, is not enough. The smallest power that works at every radius lies between the two numbers and is not known.

# Concluding remarks {#sec.conclusion}

Among all spherical nuclei of finite extent, with finite potential at the centre and a given root mean square radius, the thin shell has the largest critical charge, and it is the only shape that reaches it. The proof replaces a comparison of potentials, which fails, by a comparison of integrals built from one explicit wave function. Comparisons of shells and balls with the same outer radius were already known [DRT08]; at equal root mean square radius the answer is less obvious, and it is the same.

The results describe a single electron in the field of a bare, spherical nucleus. Other electrons, quantum corrections and nuclear deformation are not included.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

This introductory text accompanies *Shell maximality for the critical Dirac charge of a finite nucleus at fixed root mean square radius*, by Michaël Perreault, published with its code and data at <https://github.com/mik-tf/dirac-coulomb-shell-maximality>.

# References {#sec.references .unnumbered}

**[DRT08]** D. A. Dicus, W. W. Repko, V. L. Teplitz, *Critical charges on strange quark nuggets and other extended objects*, Phys. Rev. D **78** (2008), 094006, doi:10.1103/PhysRevD.78.094006, arXiv:0808.1739.

**[Per26]** M. Perreault, *The critical charge of the Dirac equation with a finite nucleus: comparison theorems and a certified table*, preprint (2026), doi:10.5281/zenodo.25571369.

**[PS45]** I. Pomeranchuk, Ya. Smorodinsky, *On energy levels in systems with $Z>137$*, J. Phys. USSR **9** (1945), 97.

**[RG77]** J. Reinhardt, W. Greiner, *Quantum electrodynamics of strong fields*, Rep. Prog. Phys. **40** (1977), 219-295, doi:10.1088/0034-4885/40/3/001.

**[ZP72]** Ya. B. Zeldovich, V. S. Popov, *Electronic structure of superheavy atoms*, Sov. Phys. Usp. **14** (1972), 673-694, doi:10.1070/PU1972v014n06ABEH004735.
