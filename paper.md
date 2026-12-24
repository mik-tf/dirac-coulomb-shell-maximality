---
title: "Shell maximality for the critical Dirac charge of a finite nucleus at fixed root mean square radius"
description: "Among spherical nuclear charge laws of finite extent, with finite potential at the centre and given root mean square radius, the thin shell has the largest critical charge for the 1s Dirac state. A hand proof, a sharper moment condition, and certified values."
author: "Michaël Perreault"
date: "2026-12-24"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "DejaVu Sans Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Shell maximality for the critical Dirac charge"
header-includes:
  - \newtheorem{proposition}[theorem]{Proposition}
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** The critical coupling $a_c(\mu)$ of a nucleus with spherical charge law $\mu$ is the value of $Z\alpha$ at which the lowest $1s_{1/2}$ Dirac level reaches the lower continuum. We prove that, among all spherical charge laws of compact support, with finite potential at the centre and root mean square radius at most $R$, the thin shell of radius $R$ has the largest critical coupling, and that it is the only maximiser. This holds for every $R>0$ and settles the shell maximality conjecture stated in our earlier paper *The critical charge of the Dirac equation with a finite nucleus: comparison theorems and a certified table*. The proof is by hand: a completed square turns the Dirac system at threshold into a test inequality, Jensen's inequality reduces it to laws concentrated on one sphere, and a monotonicity argument gives the sign. We then ask which moment is needed. The theorem stays true at every radius when the second moment is replaced by a moment of any order $p\ge 1.892$, and it fails at small radii for every $p<1.8705$. The statement for $p\ge 1.892$ uses two sign checks done in integer interval arithmetic. We also give certified critical charges of the shell, the uniform ball and a truncated Fermi law at root mean square radii of 6, 7 and 8 fm.

**Keywords.** Dirac equation, critical charge, finite nucleus, extremal problem, Riccati equation, Jensen inequality, interval arithmetic.

*Version 1.0.1, 2026-12-24. DOI: [10.5281/zenodo.25610954](https://doi.org/10.5281/zenodo.25610954). CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

An electron bound to a point nucleus of charge $Z$ has a lowest Dirac level that ceases to make sense at $Z\alpha=1$. A nucleus of finite size removes this obstruction [PS45]: the level continues to fall as $Z$ grows, and at some critical charge $Z_{\mathrm{crit}}$ it reaches the edge $-mc^2$ of the lower continuum. Beyond that charge the vacuum is expected to become unstable against positron emission [ZP72, RG77]. The critical charge depends on how the nuclear charge is spread out, and for bare nuclei of realistic size it is close to 170.

It is natural to ask which charge law binds the electron least. If only the outer radius is fixed, the answer is immediate: the potential of a thin shell is the weakest one everywhere, so the shell has the largest critical charge. Nuclear sizes, however, are measured through the root mean square radius. At fixed root mean square radius the potentials of two charge laws cross (Figure 1), and no pointwise comparison is available.

![Potentials $\phi(r)$ of a thin shell, a uniform ball and a truncated Fermi law, all of root mean square radius 7 fm. The shell is weaker near the centre and stronger near its own radius, so the curves cross.](figures/potentials.png){width=78%}

<!-- audio-description
Three curves of the nuclear potential against distance from the centre, from zero to sixteen femtometres. The shell is flat up to seven femtometres and then falls as one over r. The ball and the Fermi law start higher at the centre and drop below the shell near six femtometres. All three merge outside the charge.
-->

In [Per26] we conjectured that the shell is still the maximiser at fixed root mean square radius. That paper proved the conjecture in two regimes, namely for a fixed shape at small radius and under a condition on the ratio of radii in the support, and reported floating-point tests on 949 mixtures of two shells. The present paper proves the conjecture in full.

Units are $\hbar=m=c=1$, so lengths are in units of the reduced Compton length of the electron. Let $\mu$ be a probability law on $[0,\infty)$ with compact support, describing how the charge is distributed over the distance from the centre, with $\int s^{-1}\mu(ds)<\infty$, that is, with finite potential at the centre. Its potential is $Z\alpha\,\phi_\mu(r)$ with
$$\phi_\mu(r)=\int\frac{\mu(ds)}{\max(r,s)},$$
and $a_c(\mu)$ denotes the critical value of $a=Z\alpha$, defined precisely in Section [2](#sec.facts). We write $\delta_R$ for the thin shell of radius $R$.

```{=latex}
\begin{theorem}[shell maximality]\label{thm:shell}
```

Let $R>0$ and let $\mu$ be a law as above with $\int s^2\mu(ds)\le R^2$. Then $a_c(\mu)\le a_c(\delta_R)$, with equality only for $\mu=\delta_R$.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm-shell
label: PROVED
-->

The proof, in Sections [3](#sec.test) to [5](#sec.proof), uses no numerical input. It also shows more than the statement asks for, and this leads to the question of which moment condition is really needed.

```{=latex}
\begin{theorem}[moment condition]\label{thm:moment}
```

Let $p\ge 1.892$. For every $R>0$ and every law $\mu$ as above with $\int s^p\mu(ds)\le R^p$ one has $a_c(\mu)\le a_c(\delta_R)$, with equality only for $\mu=\delta_R$. For every positive $p<1.8705$ there is $R_p>0$ such that for each $R<R_p$ this statement is false.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm-moment
label: PROVED
-->

For $p<2$ the condition $\int s^p\mu(ds)\le R^p$ admits more laws than the one in Theorem \ref{thm:shell}, so Theorem \ref{thm:moment} is stronger. Its proof for $p\ge1.892$ needs the sign of two explicit elementary functions, which we establish in integer interval arithmetic (Section [6](#sec.moment)). The smallest exponent valid at every radius therefore lies in the interval $[1.8705,1.892]$. We do not know its value.

**Related work.** The theory of the critical charge goes back to Pomeranchuk and Smorodinsky [PS45], and was developed by Zeldovich and Popov [ZP72], by Pieper and Greiner [PG69] and by Reinhardt and Greiner [RG77]. Precise values with an extended nucleus and with quantum electrodynamic corrections are in [SMR74]. Dicus, Repko and Teplitz [DRT08] compared a shell with a ball of the same outer radius. Kuleshov et al. [KMNFLP15] treated a constant inner potential. Esteban, Lewin and Séré [ELS21b, ELS22] ask which nuclear shape gives the strongest attraction, without any constraint on the size, and conjecture that it is the point charge; Ammari and Qiu [AQ26] announce a proof. The question studied here is in a sense opposite, since we look for the weakest attraction at a given size. We searched the public web, arXiv, OpenAlex, Crossref, Zenodo and GitHub on 23 and 24 December 2026 and did not find a statement of shell maximality at fixed root mean square radius in the literature read. Google Scholar, MathSciNet and zbMATH were not searched.

# The threshold problem {#sec.facts}

In the channel $\kappa=-1$, which contains the $1s_{1/2}$ ground state, and at energy $-1$, the radial Dirac system for the upper and lower components $u$, $v$ is
$$u'=\frac ur+a\phi v,\qquad v'=-\frac vr+(2-a\phi)u, \tag{1}$$
where $\phi=\phi_\mu$. Put $m=\int s^{-1}\mu(ds)$ and choose $X$ with $\mu$ supported in $[0,X]$. Then $\phi$ is continuous and nonincreasing, $0<\phi\le m$, and $\phi(r)=1/r$ for $r\ge X$.

**Regular solution.** Writing $u=rg$, the system is equivalent to the integral equation
$$g(r)=1+\int_0^r\frac{a\phi(t)}{t^2}\int_0^t\bigl(2-a\phi(y)\bigr)y^2g(y)\,dy\,dt,$$
whose inner integral is at most $(2+am)t^3\sup|g|/3$. The right side is a contraction on a short interval $[0,r_0]$. Hence there is a solution with $u=r+O(r^3)$ and $v=O(r^2)$, it is unique up to a factor among solutions bounded near $0$, because the Wronskian of two solutions is constant, and it depends continuously on $a$ and on $\phi$ in the supremum norm, uniformly on bounded intervals. We call it the regular solution.

**Decaying solution.** For $r\ge X$ put $t=\ln r$. Then (1) gives $v=(u_t-u)/a$ and
$$u_{tt}=(1-a^2+2ar)u, \tag{2}$$
which is solved by $u=K_{2i\nu}(\sqrt{8ar})$ with $\nu^2=a^2-1$ [Dun90]. Since $K(x)=\sqrt{\pi/2x}\,e^{-x}(1+O(1/x))$ and $K'/K=-1+O(1/x)$, this solution decays and has $v/u\sim-\sqrt{2r/a}$. Every solution that is not a multiple of it grows, with $v/u\sim+\sqrt{2r/a}$.

The critical coupling $a_c(\mu)$ is the smallest $a>0$ for which the regular solution is also decaying. This is the coupling at which the lowest level of the channel reaches $-1$; see [Per26]. We need two facts, and give short proofs to keep the paper self-contained.

```{=latex}
\begin{lemma}\label{lem:facts}
```

(a) The number $a_c(\mu)$ exists. For $0<a\le a_c(\mu)$ the regular solution, taken positive near $0$, satisfies $u>0$ on $(0,\infty)$, and $v/u$ is $O(r)$ at $0$ and $O(\sqrt r)$ at infinity.

(b) If $\phi_{\mu_1}\ge\phi_{\mu_2}$ everywhere, then $a_c(\mu_1)\le a_c(\mu_2)$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-facts
label: PROVED
-->

```{=latex}
\begin{proof}
```

Let $\theta$ be a continuous angle with $\tan\theta=v/u$. By (1),
$$\theta'=-\frac{\sin2\theta}r+2\cos^2\theta-a\phi. \tag{3}$$
At $\theta\equiv\pi/2$ modulo $\pi$ the right side equals $-a\phi<0$, so these values are only crossed downwards. Let $\theta_0$ be the angle of the regular solution with $\theta_0(0^+)=0$, and $\theta_1$ that of the decaying solution with $\theta_1\to-\pi/2$ at infinity. The limit is reached from above. It follows that $\theta_0<\pi/2$ and $\theta_1>-\pi/2$ for all $r$.

Consider two pairs $(a_1,\phi_1)$, $(a_2,\phi_2)$ with $a_1\phi_1\ge a_2\phi_2$. The difference $d$ of two solutions of (3) satisfies $d'=L\,d-(a_1\phi_1-a_2\phi_2)$ with $L$ continuous on $(0,\infty)$. For the regular angles, $L=-2/r+O(1)$ and $d=O(r)$ near $0$, so integration from $0$ gives $d\le0$. For the decaying angles we integrate backwards from a large radius, where it is enough to know $d\ge0$. If $\phi_1=\phi_2$ beyond that radius and $a_1=a_2$, then $d=0$ there. If $a_1>a_2$ and $\phi_1=\phi_2=\phi$, the Wronskian satisfies
$$(u_1v_2-v_1u_2)'=(a_1-a_2)\phi\,(u_1u_2+v_1v_2),$$
which is positive for large $r$ when $u_1,u_2>0$ there. The Wronskian tends to $0$, so it is negative for large $r$, which means $v_2/u_2<v_1/u_1$ and $d>0$. In summary, $\theta_0$ is nonincreasing and $\theta_1$ is nondecreasing in $a\phi$, strictly so in $a$.

Let $D(a)=\theta_0(X)-\theta_1(X)$, a continuous and strictly decreasing function of $a$. The sign of $\theta_0(r)-\theta_1(r)$ does not depend on $r$, because two solutions of (3) that meet coincide. For $a\le2/m$ we have $(rv)'=(2-a\phi)ru\ge0$ as long as $u>0$, so $v\ge0$, $u'>0$, and $\theta_0\in[0,\pi/2)$ for all $r$; comparing with $\theta_1$ at a large radius gives $D(a)>0$. For $a$ so large that $1-a^2+2aeX\le-4\pi^2$, Sturm comparison of (2) with $u_{tt}=-4\pi^2u$ on $X\le r\le eX$, an interval of length $1$ in $t$, shows that $u$ vanishes there. As $\theta_0<\pi/2$, this zero is a downward crossing of $-\pi/2$ or of a lower value, so $\theta_0<-\pi/2<\theta_1$ afterwards and $D(a)<0$. Thus $D$ has exactly one zero $a_*$. The regular solution decays exactly when $D(a)\in\pi\mathbb Z$, and $D<\pi$ always, so $a_*=a_c(\mu)$. For $a\le a_c(\mu)$ we get $-\pi/2<\theta_1\le\theta_0<\pi/2$, hence $u>0$; the bounds on $v/u$ follow from the behaviour of solutions at $0$ and at infinity. This proves (a). In (b) take $X$ common to both laws. The monotonicity just shown gives $D_1(a)\le D_2(a)$ for every $a$, hence the order of the zeros.

```{=latex}
\end{proof}
```

# A test inequality {#sec.test}

From now on lengths are measured in units of $R$. The shell becomes $\delta_1$, the constraint of Theorem \ref{thm:shell} becomes $\int s^2\mu(ds)\le1$, and (1) becomes
$$u'=\frac ur+a\phi v,\qquad v'=-\frac vr+(\rho-a\phi)u,\qquad \rho=2R. \tag{4}$$
Let $\phi_0(r)=1/\max(r,1)$ be the potential of the shell, let $a=a_c(\delta_1)$, and let $(u,v)$ be the threshold solution of the shell, that is, the regular solution at the coupling $a$, which also decays at infinity, with $u>0$. These are fixed from here on.

```{=latex}
\begin{lemma}\label{lem:sign}
```

One has $a>\rho$, and $v(r)<0$ for all $r>0$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-sign
label: PROVED
-->

```{=latex}
\begin{proof}
```

By (4), $(rv)'=(\rho-a\phi_0)ru$. If $a\le\rho$, the right side is nonnegative, so $v\ge0$, $u'>0$, and $u$ does not decay, a contradiction. So $a>\rho$, and $v<0$ near $0$. The ratio $\tau=v/u$ satisfies
$$\tau'=-\frac{2\tau}r+(\rho-a\phi_0)-a\phi_0\tau^2. \tag{5}$$
Suppose $\tau$ vanishes, and let $r_0$ be its first zero. The slope there is $\rho-a\phi_0(r_0)$, which is negative for $r_0<a/\rho$; since $\tau<0$ before $r_0$, this is excluded. If $r_0>a/\rho$, the slope is positive at $r_0$ and at every later zero, so $\tau>0$ on $(r_0,\infty)$, contrary to $\tau\to-\infty$. If $r_0=a/\rho$, which exceeds $1$, then $\tau'(r_0)=0$ and $\tau''(r_0)=a/r_0^2>0$, so $\tau>0$ just before $r_0$, again a contradiction.

```{=latex}
\end{proof}
```

The next statement compares any other law with the shell by inserting the threshold solution of the shell into a completed square.

```{=latex}
\begin{proposition}\label{prop:test}
```

Let $\mu$ be a law of compact support with $\int s^{-1}\mu(ds)<\infty$, and let
$$Q_\mu=\int_0^\infty\Bigl[\frac{a\phi_0^2v^2}{\phi_\mu}+(\rho-a\phi_\mu)u^2\Bigr]dr. \tag{6}$$
If $Q_\mu<0$, then $a_c(\mu)<a_c(\delta_1)$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop-test
label: PROVED
-->

```{=latex}
\begin{proof}
```

Suppose $a\le a_c(\mu)$. By Lemma \ref{lem:facts} the regular solution for $\mu$ at coupling $a$ has a finite ratio $\tau_\mu$ on $(0,\infty)$, and $\tau_\mu$ satisfies (5) with $\phi_\mu$ in place of $\phi_0$. For a continuously differentiable $f$ and $g=f'-f/r$, expanding the square gives
$$\frac{g^2}{a\phi_\mu}+(\rho-a\phi_\mu)f^2=(\tau_\mu f^2)'+a\phi_\mu\Bigl(\frac g{a\phi_\mu}-\tau_\mu f\Bigr)^2. \tag{7}$$
Take $f=u$, so that $g=a\phi_0v$ by (4), and integrate from $\varepsilon$ to $Y$. The left side becomes the integrand of (6). The boundary term $\tau_\mu u^2$ is $O(\varepsilon^3)$ at $\varepsilon$. At $Y$ it tends to $0$, since $\tau_\mu=O(\sqrt Y)$ and $u$ decays like $\exp(-\sqrt{4a\rho Y})$ up to powers. The integrand of (6) is absolutely integrable, because $\phi_\mu$ is bounded and at least $1/\max(r,X)$, and $v=O(r^2)$ at $0$. Letting $\varepsilon\to0$ and $Y\to\infty$ we find $Q_\mu\ge0$.

```{=latex}
\end{proof}
```

# Reduction to one sphere {#sec.jensen}

By (4), $(uv)'=a\phi_0v^2+(\rho-a\phi_0)u^2$. The function $uv$ vanishes at $0$ and at infinity, so $Q_{\delta_1}=0$. Subtracting, we obtain
$$Q_\mu=-a\bigl(G(\mu)-G(\delta_1)\bigr),\qquad G(\mu)=\int_0^\infty\Bigl(\phi_\mu u^2-\frac{\phi_0^2v^2}{\phi_\mu}\Bigr)dr. \tag{8}$$
The first term of $G$ is linear in $\mu$. For the second, Jensen's inequality for the convex function $x\mapsto1/x$ gives
$$\frac1{\phi_\mu(r)}\le\int\max(r,s)\,\mu(ds). \tag{9}$$
Therefore $G(\mu)\ge\int g_0(s)\,\mu(ds)$, where
$$g_0(s)=\int_0^\infty\Bigl(\frac{u^2}{\max(r,s)}-\phi_0^2v^2\max(r,s)\Bigr)dr .$$
The exchange of integrals is justified by the integrable bounds $u^2/r$ and $\phi_0^2v^2(r+X)$. For a single sphere (9) is an equality, and in particular $g_0(1)=G(\delta_1)$. Put
$$M=\int_0^1(u^2+v^2)\,dr,\qquad h_p(s)=g_0(s)-g_0(1)+\frac Mp\,(s^p-1)\qquad(p>0,\ s\ge0). \tag{10}$$
The last term is a Lagrange multiplier for the moment constraint. The value $M/p$ is the only one for which $h_p$ can have a minimum at $s=1$.

```{=latex}
\begin{proposition}\label{prop:onesphere}
```

Let $p>0$ and suppose that $h_p(s)>0$ for every $s\ge0$ with $s\ne1$. Then every law $\mu$ of compact support with $\int s^{-1}\mu(ds)<\infty$ and $\int s^p\mu(ds)\le1$ satisfies $a_c(\mu)\le a_c(\delta_1)$, with equality only for $\mu=\delta_1$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop-onesphere
label: PROVED
-->

```{=latex}
\begin{proof}
```

By the inequality above,
$$G(\mu)-G(\delta_1)\ge\int h_p(s)\,\mu(ds)+\frac Mp\Bigl(1-\int s^p\mu(ds)\Bigr)\ge\int h_p(s)\,\mu(ds).$$
If $\mu\ne\delta_1$, the last integral is positive, since $h_p$ vanishes only at $1$. Then $Q_\mu<0$ by (8), and $a_c(\mu)<a_c(\delta_1)$ by Proposition \ref{prop:test}.

```{=latex}
\end{proof}
```

# Proof of shell maximality {#sec.proof}

It remains to study one function of one variable. Define, for $s>0$,
$$U(s)=\int_0^su^2\,dr,\qquad W(s)=\int_0^s\frac{v^2}{\max(r,1)^2}\,dr.$$
Differentiating $g_0$ gives $g_0'(s)=-U(s)/s^2-W(s)$, hence
$$h_p'(s)=-s^{p-1}B(s),\qquad B(s)=\frac{U(s)}{s^{p+1}}+\frac{W(s)}{s^{p-1}}-M. \tag{11}$$
Since $U(1)+W(1)=M$, we have $B(1)=0$. A second differentiation gives
$$B'(s)=-\frac{\Psi(s)}{s^{p+2}},\qquad \Psi=(p+1)U+(p-1)s^2W-su^2-\frac{s^3v^2}{\max(s,1)^2}. \tag{12}$$

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm:shell}]
```

Take $p=2$. Using (4) to differentiate $\Psi$, the terms in $u^2$ cancel, and we find
$$\Psi'(s)=2sW-2s\,uv\,\bigl[a-s^2(a-\rho)\bigr]\qquad(0<s<1), \tag{13}$$
$$\Psi'(s)=2v^2-2\rho s\,uv+2sW\qquad(s>1). \tag{14}$$
By Lemma \ref{lem:sign}, $uv<0$. For $0<s<1$ the bracket in (13) is at least $\rho$, because $a>\rho$. All terms are therefore nonnegative and $\Psi'>0$ in both ranges. Since $\Psi(0)=0$ and $\Psi$ is continuous at $1$, we get $\Psi>0$ on $(0,\infty)$. So $B$ is strictly decreasing with $B(1)=0$, and $h_2$ is strictly decreasing on $(0,1)$ and strictly increasing on $(1,\infty)$. As $h_2(1)=0$, the hypothesis of Proposition \ref{prop:onesphere} holds for $p=2$. Undoing the scaling, we obtain Theorem \ref{thm:shell}.

```{=latex}
\end{proof}
```

Figure 2 shows $h_2$ for a shell of radius 7 fm, together with $h_{1.7}$. The second function is negative near the centre, so the argument needs a condition on the exponent.

![The function $h_p(s)/M$ for the shell of radius 7 fm, with $p=2$ and $p=1.7$. For $p=2$ it is positive away from $s=1$, as used in the proof of Theorem \ref{thm:shell}. For $p=1.7$ it is negative near $s=0$.](figures/test_function.png){width=78%}

<!-- audio-description
Two curves against the radius s of a displaced sphere, from zero to two in units of the shell radius. Both touch zero at s equal to one. The curve for p equal to two is positive everywhere else and starts near 0.045 at the centre. The curve for p equal to 1.7 starts near minus 0.044 at the centre, stays below zero up to one and slightly beyond, and becomes positive after about 1.55.
-->

Every step of the proof is an identity or an elementary inequality. The second moment enters only through the cancellation in (13) and (14); the choice $p=2$ is what makes each remaining term have a sign.

# Moments of order $p\ge1.892$ {#sec.moment}

If $\int s^p\mu(ds)\le1$ and $p'<p$, then $\int s^{p'}\mu(ds)\le1$ as well. So if the comparison holds under the constraint of order $p'$, it holds under the constraint of order $p$. It is therefore enough to treat $p=1.892$, and we fix this value in this section.

**Inner solution.** On $(0,1)$ the coefficients of (4) are $a$ and $\rho-a$. Put $w^2=a(a-\rho)>0$ and $k=1/a^2$, so that $0<kw^2<1$. Up to a factor,
$$u=\sin wr,\qquad v=\frac wa\,\hat v(wr),\qquad \hat v(y)=\cos y-\frac{\sin y}y. \tag{15}$$
We claim that $1<w<\pi$. The upper bound holds because $u>0$ on $(0,1]$. Suppose $w\le1$. With $t=\ln r$ equation (4) gives $u_{tt}=(1-a^2+a\rho r)u$ for $r\ge1$, and the coefficient is at least $1-w^2\ge0$. So $u$ is convex in $t$ and decays, hence $u_t<0$ at $r=1$. But $u_t/u=w\cot w>0$ there, a contradiction. The claim is proved.

**Outside the shell.** For $s>1$, (12) and (4) give
$$\Psi'=(p-2)u^2+pv^2-2\rho s\,uv+2(p-1)sW .$$
Let $q=a|\tau|$ with $\tau=v/u$. From (5), $q_t=q^2-2q+a^2-a\rho s$. At $s=1$ we have $q=1-w\cot w$ and $q_t=w^2/\sin^2w-1>0$. At a zero of $q_t$ one has $q_{tt}=-a\rho s<0$, so after a first zero $q_t$ would remain negative, contrary to $q\to\infty$. Hence $q$ increases on $[1,\infty)$. For $\Psi'>0$ it is then sufficient that $p\tau^2+2\rho|\tau|\ge2-p$ at $s=1$. Write $c=1-w\cot w$. As $\rho/a=1-kw^2$, this condition reads
$$pkc^2+2(1-kw^2)c\ge2-p .$$
The left side is affine in $kw^2\in[0,1]$ and equals $2c$ at one end and $p(c/w)^2$ at the other. Both $c$ and $c/w$ increase with $w$ on $(1,\pi)$, since $(c/w)'=1/\sin^2w-1/w^2>0$. At $w=1$ they equal $1-\cot1>0.3579$. The condition holds if $p\ge2/(1+(1-\cot1)^2)$, which is less than $1.773$, and so it holds for our $p$.

**Inside the shell.** For $s<1$ put $y=ws$. Then
$$w\Psi=F(y)=A(y)+ky^2C(y), \tag{16}$$
where
$$A=(p+1)\int_0^y\sin^2t\,dt-y\sin^2y,\qquad C=(p-1)\int_0^y\hat v(t)^2\,dt-y\hat v(y)^2 .$$

```{=latex}
\begin{lemma}\label{lem:cert}
```

Let $p=1.892$, $1<w<\pi$ and $0<kw^2<1$. (i) The function $F$ changes sign exactly once on $(0,w]$, from negative to positive. (ii) One has $h_p(0)>0$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem-cert
label: PROVED
-->

```{=latex}
\begin{proof}
```

The proof is computer-assisted. All functions involved are power series in $z=y^2$ whose coefficients are at most $4\cdot4^n/(2n)!$ in absolute value, so truncation errors are bounded explicitly. For (i) with $z\le1$, we have $0<k<1$ since $w>1$, and $F/y^3$ is affine in $k$. At $k=0$ and at $k=1$ interval evaluation shows that $F/y^3$ is negative for $z\in[0,1/5]$, has positive derivative in $z$ on $[1/5,1/2]$, and is positive on $[1/2,1]$. These three properties pass to every $k\in[0,1]$, so $F$ changes sign exactly once there. For $1\le z\le\pi^2$ and $y\le w$ we have $0\le ky^2\le1$, so $F$ lies between $A$ and $A+C$. Both are certified positive. For (ii),
$$h_p(0)=\int_0^1\Bigl(\frac{u^2}r-u^2+v^2-rv^2\Bigr)dr-\frac Mp .$$
By (15) this is affine in $kw^2\in[0,1]$ for fixed $w$. At both ends it is certified positive for $w^2\in[1,\pi^2]$. The interval evaluation uses 62 cells; the arithmetic is described in Section [8](#sec.table).

```{=latex}
\end{proof}
```

**Conclusion.** By Lemma \ref{lem:cert}(i), $\Psi(1)>0$, so $\Psi>0$ on $[1,\infty)$ by the discussion outside the shell. Hence $B<0$ on $(1,\infty)$ and $h_p$ increases there from $h_p(1)=0$. On $(0,1)$ the function $B$ starts at $-M$, increases while $\Psi<0$, then decreases to $B(1)=0$. So $B$ is first negative and then positive, and $h_p$ first increases and then decreases to $0$. It follows that $h_p>\min(h_p(0),0)=0$ on $(0,1)$, and $h_p(0)>0$ by Lemma \ref{lem:cert}(ii). Proposition \ref{prop:onesphere} now gives the first part of Theorem \ref{thm:moment}.

# Failure below $p=1.8705$ {#sec.failure}

We keep the scale $R=1$ and let $\rho_0=u^2+v^2$, $N=\rho_0(1)$ and
$$E(s)=\int_0^\infty\frac{\rho_0(r)}{\max(r,s)}\,dr,\qquad k_p(s)=E(s)-E(1)+\frac Mp(s^p-1). \tag{17}$$
Moving a small part of the charge from the shell to a sphere of radius $s$, at fixed moment, changes the critical coupling at first order by an amount with the sign of $-k_p(s)$.

```{=latex}
\begin{proposition}\label{prop:firstorder}
```

Let $p>0$. If $k_p(s)<0$ for some $s>0$, then there are laws $\mu$ with $\int s^p\mu(ds)=1$ and $a_c(\mu)>a_c(\delta_1)$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop-firstorder
label: PROVED
-->

```{=latex}
\begin{proof}
```

For small $\varepsilon>0$ let $\mu_\varepsilon=(1-\varepsilon)\delta_{r_\varepsilon}+\varepsilon\delta_s$ with $r_\varepsilon^p=(1-\varepsilon s^p)/(1-\varepsilon)$. Then the moment of order $p$ equals $1$, and $r_\varepsilon=1-\varepsilon(s^p-1)/p+O(\varepsilon^2)$. Write $\phi_\varepsilon$ and $a_\varepsilon$ for the potential and the critical coupling of $\mu_\varepsilon$.

*Continuity.* Fix $X>\max(1,s)$. For small $\varepsilon$ we have $\phi_\varepsilon=\phi_0=1/r$ on $[X,\infty)$, while on $[0,X]$
$$|\phi_\varepsilon-\phi_0|\le\Bigl|\frac1{r_\varepsilon}-1\Bigr|+\varepsilon\Bigl(1+\frac1s\Bigr)=O(\varepsilon),\qquad\phi_0\ge\frac1X .$$
So $\phi_\varepsilon/\phi_0\to1$ uniformly on $(0,\infty)$. Let $D_\varepsilon(b)$ and $D(b)$ be the angle differences at $X$ from the proof of Lemma \ref{lem:facts}, at coupling $b$, for $\phi_\varepsilon$ and $\phi_0$. The decaying angle at $X$ depends only on $b$, and the regular angle at $X$ depends continuously on the potential. Hence $D_\varepsilon(b)\to D(b)$ for each fixed $b$. Given $\eta>0$, we have $D(a-\eta)>0>D(a+\eta)$, so the same signs hold for $D_\varepsilon$ when $\varepsilon$ is small, and $|a_\varepsilon-a|<\eta$. This proves $a_\varepsilon\to a$.

*Derivative.* Let $(u_\varepsilon,v_\varepsilon)$ be the threshold solution of $\mu_\varepsilon$, and normalise it and $(u,v)$ by $u\sim r$ at $0$. By the same continuity, $(u_\varepsilon,v_\varepsilon)\to(u,v)$ uniformly on $[0,X]$. Beyond $X$ both are multiples of the explicit decaying solution at couplings $a_\varepsilon\to a$, with converging factors, so they have a common integrable bound. From (4),
$$(uv_\varepsilon-vu_\varepsilon)'=(a\phi_0-a_\varepsilon\phi_\varepsilon)(uu_\varepsilon+vv_\varepsilon),$$
and the integral of the right side over $(0,\infty)$ is zero. We write $a\phi_0-a_\varepsilon\phi_\varepsilon=a(\phi_0-\phi_\varepsilon)-(a_\varepsilon-a)\phi_\varepsilon$, divide by $\varepsilon$, and let $\varepsilon\to0$ by dominated convergence. With $E'(1)=-M$ this yields
$$\lim_{\varepsilon\to0}\frac{a_\varepsilon-a}\varepsilon=-\frac{a\,k_p(s)}{\int_0^\infty\phi_0\rho_0\,dr}, \tag{18}$$
which is positive when $k_p(s)<0$.

```{=latex}
\end{proof}
```

**Two necessary conditions.** Near $s=1$ we have $k_p(1)=k_p'(1)=0$ and, since $E''(1)=2M-N$, $k_p''(1)=(p+1)M-N$. So the shell is not a maximiser when
$$p<p_{\mathrm{loc}}(R)=\frac NM-1 .$$
Near $s=0$ we have $k_p(0)=E(0)-E(1)-M/p$, and by continuity $k_p(s)<0$ for some small $s>0$ when
$$p<p_{\mathrm{far}}(R)=\frac M{\int_0^1\rho_0(r)\,(1/r-1)\,dr}. \tag{19}$$

**The limit of small radius.** We show that $a\to1$ as $R\to0$. Here $a=a_c(\delta_R)$, and in the original units of (1) the support ends at $R$. Fix $b>1$ and let $\nu^2=b^2-1$. On $R\le r\le\nu^2/(4b)$ we have $2br\le\nu^2/2$, so the coefficient in (2) at coupling $b$ is at most $-\nu^2/2$. By Sturm comparison $u$ vanishes in every interval of $t=\ln r$ of length $\pi\sqrt2/\nu$ in this range, and the length $\ln(\nu^2/(4bR))$ of the range tends to infinity as $R\to0$. So the regular solution at coupling $b$ has a zero, and Lemma \ref{lem:facts}(a) gives $a_c(\delta_R)<b$ for all small $R$. On the other hand $a^2>w^2>1$ by Section [6](#sec.moment). Therefore $a\to1$, $w^2=a(a-2R)\to1$ and $j=w/a\to1$ as $R\to0$.

The quantity in (19) involves only the inner solution $u=\sin wr$, $v=j\,\hat v(wr)$ on $[0,1]$, and it is continuous in $(w,j)$. So $p_{\mathrm{far}}(R)\to p_{\mathrm{far}}(0)$, the value at $w=j=1$, where $M=\cos^21$. The certificate encloses $p_{\mathrm{far}}(0)=1.8705156\ldots$

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm:moment}]
```

The first part was proved at the end of Section [6](#sec.moment). For the second part let $0<p<1.8705$. Then $p<p_{\mathrm{far}}(R)$ for all sufficiently small $R$, and Proposition \ref{prop:firstorder} applies with a small $s>0$. So the statement fails for all small $R$.

```{=latex}
\end{proof}
```

A charge near the centre is thus what defeats the shell at low exponents. The local condition is weaker: $p_{\mathrm{loc}}(0)=1.7362\ldots$

# Certified values {#sec.table}

**Critical charges.** Theorem \ref{thm:shell} becomes a numerical bound once $a_c(\delta_R)$ is known. Table 1 gives $Z_{\mathrm{crit}}=a_c/\alpha$ for the shell, the uniform ball and a truncated Fermi law at three root mean square radii. The Fermi density is proportional to $1/(1+e^{(r-c)/z})$ for $r\le r_{\mathrm{cut}}$ and zero beyond, with $c$ and $z$ close to the usual nuclear values, and its root mean square radius is exactly the stated one.

| $R$ (fm) | shell | ball | Fermi | $c$, $z$, $r_{\mathrm{cut}}$ (fm) |
|:-----|:--------|:--------|:--------|:---------------|
| 6 | 168.0472193497 | 167.9316573383 | 167.8883331780 | 7.3225, 0.5263, 20.0893 |
| 7 | 169.8609114387 | 169.7333642554 | 169.6990125585 | 8.6805, 0.5236, 19.9873 |
| 8 | 171.5535635872 | 171.4143050226 | 171.3859306697 | 10.0187, 0.5226, 19.9497 |

: Critical charges at root mean square radius $R$. All digits shown are certified (values truncated, not rounded). The Fermi parameters are truncated to four decimals; the exact ones are in the program.

By Theorem \ref{thm:shell}, no spherical law of compact support, with finite potential at the centre and root mean square radius 7 fm, has a critical charge above $169.8609114388$, and similarly at the other radii. The excess of the shell over the ball is $0.1156$, $0.1275$ and $0.1393$ at 6, 7 and 8 fm. The excess of the ball over the Fermi law is smaller, namely $0.0433$, $0.0344$ and $0.0284$ (rounded values). So the shell value overestimates that of the truncated Fermi law by less than $0.17$ units of charge at these radii.

**Exponents.** Table 2 gives, at five radii and in the limit $R\to0$, the two numbers below which the shell is not maximal, by Proposition \ref{prop:firstorder}, and an exponent at which it is certified to be maximal by the method of Section [6](#sec.moment).

| $R$ (fm) | $p_{\mathrm{loc}}$ | $p_{\mathrm{far}}$ | certified maximal at |
|:--|:--|:--|:--|
| $\to0$ | 1.736222 | 1.870515 | 1.892 (every $R$) |
| 0.1 | 1.698347 | 1.852302 | 1.8761 |
| 1 | 1.667085 | 1.837336 | 1.8633 |
| 7 | 1.603474 | 1.807074 | 1.8365 |
| 10 | 1.583752 | 1.797743 | 1.8280 |
| 20 | 1.532552 | 1.773637 | 1.8055 |

: Exponents at fixed $R$. The shell fails to be maximal for $p<p_{\mathrm{far}}(R)$ and is maximal for $p$ at least the last entry. The values of $p_{\mathrm{loc}}$ and $p_{\mathrm{far}}$ are truncated.

At each radius the smallest admissible exponent lies between the third and the fourth column, a gap between $0.02$ and $0.035$. Figure 3 shows the same numbers. In the table both bounds decrease as $R$ grows, so small nuclei are the demanding case. For $p=1$, that is, at equal mean radius, the critical charge of the uniform ball exceeds that of the shell by $0.106$, $0.235$ and $0.382$ for balls of outer radius 1, 7 and 20 fm (certified values, truncated).

![Exponents of Table 2 against the radius. Below the red curve $p_{\mathrm{far}}$ the shell is not maximal; at the black squares it is certified to be maximal. The dashed line is the exponent 1.892, valid at every radius.](figures/exponents.png){width=78%}

<!-- audio-description
Exponent p against radius from 0.1 to 20 femtometres on a logarithmic axis. The certified exponents fall from 1.876 to 1.806. The failure bound from charge near the centre runs between 0.02 and 0.035 below them, and the local bound lies much lower, from 1.70 to 1.53. A dashed horizontal line marks 1.892.
-->

**The arithmetic.** The numbers in this section and the inequalities used for Lemma \ref{lem:cert} are enclosures. They are computed with integers of 512 bits interpreted as fixed-point numbers with 256 fractional bits, and every operation rounds outwards, so that an interval always contains the exact value. No floating-point operation is used. The inputs $1/\alpha=137.035999084$ and $386.15926796$ fm for the reduced Compton length are taken as exact. For the shell and the ball the inner solution is elementary. For the Fermi law the potential and the system (1) are integrated by a Taylor method of order 34 in 226 steps, with a remainder bound from Cauchy's estimate on complex discs around each step. The outer solution is the function $K_{2i\nu}$ of Section [2](#sec.facts), enclosed as in [Per26]. At both ends of a small interval the program certifies the sign of the difference between $v/u$ for the regular solution and $v/u$ for the decaying solution, taken at the edge of the charge, and the absence of a zero of $u$. The two signs are opposite, so $a_c$ lies in the interval by Lemma \ref{lem:facts}. What must be trusted is the C source, the compiler and the processor.

# Concluding remarks {#sec.end}

At fixed root mean square radius the thin shell has the largest critical charge, at every radius and against every spherical law of compact support with finite potential at the centre. The reason is a balance between two effects. Moving charge inwards strengthens the potential near the centre, and moving it outwards weakens the potential between the shell and the displaced charge. The threshold density of the shell weighs these effects through the function $h_2$, which is positive on both sides of the shell radius. Jensen's inequality then carries the comparison from one displaced sphere to an arbitrary law: one term of the test is linear in the potential, and the other depends on its reciprocal, which is convex.

The second moment is more than is needed. A bound on the moment of order $1.892$ is enough at every radius, and one of order below $1.8705$ is not enough at small radii. What defeats the shell there is a small amount of charge near the centre, compensated by a slightly larger shell. The smallest exponent that is valid at every radius lies between these two values.

The mean charge radius is therefore not a substitute for the root mean square radius in such a bound. With equal mean radius the uniform ball has a larger critical charge than the shell for balls of outer radius 1, 7 and 20 fm.

The results concern one electron in the channel $\kappa=-1$ in the field of a spherical charge of compact support. Charge laws with unbounded tails are outside the theorem. Screening by other electrons, vacuum polarisation, the self-energy and nuclear deformation are not included.

# Code and data {#sec.code .unnumbered}

The code and data are archived at https://github.com/mik-tf/dirac-coulomb-shell-maximality (DOI: 10.5281/zenodo.25610954). The repository contains:

- `code/cert_shell_maximality.c`, the interval program for Lemma \ref{lem:cert}, the exponents and the critical charges, and `code/run_cert.sh`, which compiles and runs it;
- `code/crosscheck_mpmath.py`, a floating-point recomputation of the same numbers with a different method, which is not part of the proof;
- `results/`, the output of both programs and the checksums of the first;
- `lean/`, a formal check of the algebraic steps of Sections [3](#sec.test) to [5](#sec.proof);
- `figures/`, the figures and the scripts that draw them from `results/`.

The program is C99 and was compiled with gcc 13.3.0 on x86-64 with the options `-std=c99 -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin`. The outputs at optimisation levels `-O0` and `-O2` are byte-identical, and a disassembly of both binaries contains no floating-point arithmetic. The shell and ball routines are those of [Per26].

The directory `lean/` contains 21 theorems for Lean 4.36.0, without Mathlib and without `sorry`; they use only the axioms `propext`, `Classical.choice` and `Quot.sound`, and `leanchecker` accepts the compiled files. They cover the completed square (7) with the Riccati equation (5), the derivative of $uv$, Jensen's inequality (9) and the Lagrange multiplier step of Proposition \ref{prop:onesphere} for laws with finitely many atoms, the identities (11) to (14) for $p=2$, and the signs of (13) and (14). In these statements the derivatives are hypotheses, given by the differential equations. The existence and decay of the threshold solution, the sign lemma (Lemma \ref{lem:sign}), the integrals and general laws are not formalised. Nor are Sections [6](#sec.moment) to [8](#sec.table).

To reproduce the results:

```bash
bash code/run_cert.sh
python3 code/crosscheck_mpmath.py
cd lean
lake build
lake env lean ShellMaximality/Axioms.lean
```

The first command takes a few minutes and should end with `ALL CHECKS PASSED`. The second needs mpmath, takes a few seconds and should end with `ALL CROSSCHECKS PASSED`.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, figures, literature search and drafting.

# References {#sec.references .unnumbered}

**[AQ26]** H. Ammari, J. Qiu, *The concentration conjecture for Dirac-Coulomb operators*, preprint (2026), arXiv:2610.28193.

**[DRT08]** D. A. Dicus, W. W. Repko, V. L. Teplitz, *Critical charges on strange quark nuggets and other extended objects*, Phys. Rev. D **78** (2008), 094006, doi:10.1103/PhysRevD.78.094006, arXiv:0808.1739.

**[Dun90]** T. M. Dunster, *Bessel functions of purely imaginary order, with an application to second-order linear differential equations having a large parameter*, SIAM J. Math. Anal. **21** (1990), 995-1018, doi:10.1137/0521055.

**[ELS21b]** M. J. Esteban, M. Lewin, E. Séré, *Dirac-Coulomb operators with general charge distribution II. The lowest eigenvalue*, Proc. London Math. Soc. **123** (2021), 345-383, doi:10.1112/plms.12396, arXiv:2003.04051.

**[ELS22]** M. J. Esteban, M. Lewin, E. Séré, *Which nuclear shape generates the strongest attraction on a relativistic electron? An open problem in relativistic quantum mechanics*, in: Mathematics Going Forward, Lecture Notes in Mathematics **2313**, Springer (2023), 487-497, doi:10.1007/978-3-031-12244-6_34, arXiv:2203.13484.

**[KMNFLP15]** V. M. Kuleshov, V. D. Mur, N. B. Narozhny, A. M. Fedotov, Yu. E. Lozovik, V. S. Popov, *Coulomb problem for a $Z>Z_{\rm cr}$ nucleus*, Phys. Usp. **58** (2015), 785-791, doi:10.3367/UFNe.0185.201508d.0845.

**[Per26]** M. Perreault, *The critical charge of the Dirac equation with a finite nucleus: comparison theorems and a certified table*, preprint (2026), doi:10.5281/zenodo.25571369.

**[PG69]** W. Pieper, W. Greiner, *Interior electron shells in superheavy nuclei*, Z. Physik **218** (1969), 327-340, doi:10.1007/BF01670014.

**[PS45]** I. Pomeranchuk, Ya. Smorodinsky, *On energy levels in systems with $Z>137$*, J. Phys. USSR **9** (1945), 97.

**[RG77]** J. Reinhardt, W. Greiner, *Quantum electrodynamics of strong fields*, Rep. Prog. Phys. **40** (1977), 219-295, doi:10.1088/0034-4885/40/3/001.

**[SMR74]** G. Soff, B. Müller, J. Rafelski, *Precise values for critical fields in quantum electrodynamics*, Z. Naturforsch. A **29** (1974), 1267-1275, doi:10.1515/zna-1974-0905.

**[ZP72]** Ya. B. Zeldovich, V. S. Popov, *Electronic structure of superheavy atoms*, Sov. Phys. Usp. **14** (1972), 673-694, doi:10.1070/PU1972v014n06ABEH004735.
