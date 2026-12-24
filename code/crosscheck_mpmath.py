#!/usr/bin/env python3
"""Floating-point crosscheck of results/cert_O2.txt with mpmath. Not part of the proof.

Written from the formulas of the paper, not from the C program. It uses mpmath's Bessel function K
for the outer solution, power series for the uniform ball, and a classical Runge-Kutta method for
the truncated Fermi law. Every number is recomputed first and then compared with the certificate.
The two sign statements of the certified lemma are sampled on grids, which is evidence and not proof.
"""
import math
import re
import sys
from pathlib import Path

from mpmath import mp, mpf, mpc, besselk, cos, cot, findroot, pi, quad, sin, sqrt

mp.dps = 30
CERT = Path(__file__).resolve().parent.parent / "results" / "cert_O2.txt"
ALPHA_INV = mpf("137.035999084")
LAMBDA_C = mpf("386.15926796")  # fm
fails = []


def outer(a, X):
    """(K, a v) for the decaying solution at r = X, where phi = 1/r beyond X."""
    mu = mpc(0, 2 * sqrt(a * a - 1))
    x = sqrt(8 * a * X)
    k = besselk(mu, x).real
    dk = (-(besselk(mu - 1, x) + besselk(mu + 1, x)) / 2).real
    return k, x / 2 * dk - k


def inner_shell(a, X):
    w = sqrt(a * (a - 2 * X))
    return sin(w), (w * cos(w) - sin(w)) / a


def inner_ball(a, X):
    """Uniform ball of radius X in units of X: phi = 3/2 - r^2/2, power series at r = 1."""
    u, v = [mpf(0), mpf(1)], [mpf(0), mpf(0)]
    for n in range(2, 90):
        u.append(a * (1.5 * v[n - 1] - (v[n - 3] / 2 if n >= 3 else 0)) / (n - 1))
        v.append(((2 * X - 1.5 * a) * u[n - 1] + (a * u[n - 3] / 2 if n >= 3 else 0)) / (n + 1))
    return sum(u), sum(v)


def critical(inner, X, lo=mpf("1.0005"), step=mpf("0.004")):
    """Smallest a > 1 at which the regular and the decaying solution match, by scanning upwards."""
    def f(a):
        u, v = inner(a, X)
        k, av = outer(a, X)
        return a * v * k - u * av
    a, fa = lo, f(lo)
    while a < 1.6:
        b = a + step
        fb = f(b)
        if fa * fb < 0:
            return findroot(f, (a, b), solver="anderson", tol=mpf(10) ** -50)
        a, fa = b, fb
    raise ArithmeticError("no matching point found")


def fermi_charge(c, z, cut):
    """Returns (rms radius, critical charge) of the truncated Fermi law, lengths in fm, in doubles."""
    dens = lambda s: 1 / (1 + math.exp((s - c) / z))
    mom = [quad(lambda s, n=n: s**n / (1 + mp.exp((s - c) / z)), [0, c / 2, c, c + 3, cut]) for n in (1, 2, 4)]
    rms = sqrt(mom[2] / mom[1])
    X = cut / float(LAMBDA_C)
    q0, phi0 = float(mom[1]) / cut**3, float(mom[0] / mom[1]) * cut
    steps = 6000  # equal steps in t = log r, from r = 1e-3 to 1

    def inner(a, _):
        a = float(a)

        def rhs(t, y):
            r = math.exp(t)
            u, v, q, phi = y
            return (u + r * a * phi * v, -v + r * (2 * X - a * phi) * u,
                    r**3 * dens(r * cut) / q0, -q / r)
        r = 1e-3
        b = a * phi0
        c1 = (2 * X - b) / 3
        y = (r + b * c1 * r**3 / 2, c1 * r * r, dens(0.0) * r**3 / (3 * q0),
             phi0 - dens(0.0) * r * r / (6 * q0))
        t0 = math.log(r)
        h = -t0 / steps
        for i in range(steps):
            t = t0 + i * h
            k1 = rhs(t, y)
            k2 = rhs(t + h / 2, [p + h / 2 * d for p, d in zip(y, k1)])
            k3 = rhs(t + h / 2, [p + h / 2 * d for p, d in zip(y, k2)])
            k4 = rhs(t + h, [p + h * d for p, d in zip(y, k3)])
            y = [p + h / 6 * (d1 + 2 * d2 + 2 * d3 + d4) for p, d1, d2, d3, d4 in zip(y, k1, k2, k3, k4)]
        return mpf(y[0]), mpf(y[1])

    k_f = lambda a: (lambda i, o: float(a * i[1] * o[0] - i[0] * o[1]))(inner(a, X), outer(a, mpf(X)))
    lo, hi = mpf("1.2"), mpf("1.26")
    flo, fhi = k_f(lo), k_f(hi)
    for _ in range(12):  # secant steps
        if abs(hi - lo) < mpf(10) ** -13 or fhi == flo:
            break
        lo, flo, hi = hi, fhi, hi - fhi * (hi - lo) / (fhi - flo)
        fhi = k_f(hi)
    return rms, hi * ALPHA_INV


def vhat2(y):
    return (cos(y) - sin(y) / y) ** 2


def A(y, p):
    return (p + 1) * (y / 2 - sin(2 * y) / 4) - y * sin(y) ** 2


def C(y, p):
    return (p - 1) * (y / 2 + sin(2 * y) / 4 - sin(y) ** 2 / y) - y * vhat2(y)


class Shell:
    """Integrals of the inner threshold solution of the shell, radius 1, u = sin(wr), v = j vhat(wr)."""

    def __init__(self, w, j2):
        u2, v2 = (lambda r: sin(w * r) ** 2), (lambda r: j2 * vhat2(w * r))
        self.w, self.k = w, j2 / w**2
        self.N = u2(mpf(1)) + v2(mpf(1))
        self.M = quad(lambda r: u2(r) + v2(r), [0, 1])
        self.far = quad(lambda r: (u2(r) + v2(r)) * (1 / r - 1), [0, 1])
        self.suf = quad(lambda r: u2(r) / r - u2(r) + v2(r) - r * v2(r), [0, 1])

    def one_sign_change(self, p, n=200):
        """F < 0 and then F > 0 on the grid, and F(w) > 0."""
        s = [A(y, p) + self.k * y**2 * C(y, p) > 0 for y in (self.w * i / n for i in range(1, n + 1))]
        return s[-1] and not s[0] and sum(x != y for x, y in zip(s, s[1:])) == 1

    def maximal(self, p):
        return self.one_sign_change(p) and self.suf - self.M / p > 0


def compare(name, value, enclosure, tol):
    lo, hi = mpf(enclosure[0]), mpf(enclosure[1])
    ok = lo - tol <= value <= hi + tol
    if not ok:
        fails.append(name)
    print("%s: %s" % (name, "agrees to %s" % mp.nstr(tol, 1) if ok else "DIFFERS, %s" % mp.nstr(value, 20)))


def check(name, ok):
    if not ok:
        fails.append(name)
    print("%s: %s" % (name, "yes" if ok else "NO"))


def main():
    text = CERT.read_text()
    section = dict(re.findall(r"^\[(\d)\] [^\n]*\n(.*?)(?=^\[\d\]|\Z)", text, re.M | re.S))
    pair = r"\s+in \[([0-9.]+), ([0-9.]+)\]"
    enc = lambda label, body: re.search(re.escape(label) + pair, body).groups()
    tiny = mpf(10) ** -18
    print("crosscheck_mpmath: values recomputed with 30 digits (Fermi law: double precision)")

    blocks = re.findall(r"^R_rms = (\d+) fm\n(.*?)(?=^R_rms|^ordering)", section["2"], re.M | re.S)
    for fm, body in blocks:
        R = mpf(fm) / LAMBDA_C
        shell = critical(inner_shell, R) * ALPHA_INV
        ball = critical(inner_ball, R * sqrt(mpf(5) / 3)) * ALPHA_INV
        compare("rms %s fm, Z_crit(shell)" % fm, shell, enc("Z_crit(shell)", body), tiny)
        compare("rms %s fm, Z_crit(ball)" % fm, ball, enc("Z_crit(ball)", body), tiny)
        par = [float(enc(s, body)[0]) for s in ("half radius [fm]", "diffuseness [fm]", "cut radius [fm]")]
        rms, z = fermi_charge(*par)
        check("rms %s fm, Fermi law has this rms radius to 1e-10" % fm, abs(rms - int(fm)) < mpf(10) ** -10)
        compare("rms %s fm, Z_crit(Fermi)" % fm, z, enc("Z_crit(Fermi)", body), mpf(10) ** -8)

    zero = Shell(mpf(1), mpf(1))
    compare("limit R -> 0, M", zero.M, enc("M = cos^2(1)", section["3"]), tiny)
    compare("limit R -> 0, p_loc", zero.N / zero.M - 1, enc("p_0", section["3"]), tiny)
    compare("limit R -> 0, p_far", zero.M / zero.far, enc("limit R -> 0: p_far", section["6"]), tiny)
    compare("limit R -> 0, p_suf", zero.M / zero.suf, enc("limit R -> 0: p_suf", section["6"]), tiny)
    rows = re.findall(r"R = ([0-9.]+) fm: p_far" + pair + r"\n\s+shell maximal at p = ([0-9.]+)", section["6"])
    for fm, lo, hi, p in rows:
        R = mpf(fm) / LAMBDA_C
        a = critical(inner_shell, R)
        s = Shell(sqrt(a * (a - 2 * R)), (a - 2 * R) / a)
        compare("R = %s fm, p_loc" % fm, s.N / s.M - 1, enc("R = %s fm: p_loc" % fm, section["4"]), tiny)
        compare("R = %s fm, p_far" % fm, s.M / s.far, (lo, hi), tiny)
        check("R = %s fm, sufficient conditions hold at p = %s" % (fm, p), s.maximal(mpf(p)))

    cases = re.findall(r"p = (\d)/(\d), outer radius (\d+) fm: Z\(ball\) - Z\(shell\)" + pair, section["5"])
    for n, d, fm, lo, hi in cases:
        p, X = mpf(n) / int(d), mpf(fm) / LAMBDA_C
        diff = critical(inner_ball, X) - critical(inner_shell, X * (3 / (3 + p)) ** (1 / p))
        compare("p = %s/%s, ball of radius %s fm, ball minus shell" % (n, d, fm), diff * ALPHA_INV, (lo, hi), tiny)

    p, n = mpf("1.892"), 12
    grid = [(1 + (pi - 1) * i / n, mpf(j) / n) for i in range(n + 1) for j in range(n + 1)]
    cells = [Shell(w, j2) for w, j2 in grid]  # j2 = k w^2
    check("p = 1.892, one sign change of F at %d grid points (w, k w^2)" % len(grid),
          all(s.one_sign_change(p, 60) for s in cells))
    check("p = 1.892, h_p(0) > 0 at the same points", all(s.suf - s.M / p > 0 for s in cells))
    check("bound outside the shell: 2/(1 + (1 - cot 1)^2) < 1.773", 2 / (1 + (1 - cot(1)) ** 2) < mpf("1.773"))

    count = (len(blocks), len(rows), len(cases))
    if count != (3, 5, 6):
        fails.append("cases read %s" % (count,))
    print("%d failed" % len(fails))
    print("ALL CROSSCHECKS PASSED" if not fails else "CROSSCHECK FAILED")
    return 0 if not fails else 1


if __name__ == "__main__":
    sys.exit(main())
