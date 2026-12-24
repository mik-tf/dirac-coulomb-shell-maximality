"""Figure 2: h_p(s)/M for the shell of radius 7 fm, p = 2 and p = 1.7 (floating point)."""
from pathlib import Path
import re
import numpy as np
from mpmath import mp, besselk, mpf, sqrt, diff
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
text = (HERE / "../results/cert_O2.txt").read_text()
block = text[text.index("R_rms = 7 fm"):]
ZC = float(re.search(r"Z_crit\(shell\) in \[([\d.]+)", block).group(1))
R = 7.0 / 386.15926796
a = ZC / 137.035999084
rho = 2 * R
w = np.sqrt(a * (a - rho))
nu = np.sqrt(a * a - 1)
mp.dps = 20

N = 4000
ri = np.linspace(0, 1, N + 1)
y = w * ri
ui = np.sin(y)
vi = np.zeros_like(y)
vi[1:] = (w / a) * (np.cos(y[1:]) - np.sin(y[1:]) / y[1:])

# Outer solution u = K_{2 i nu}(sqrt(4 a rho r)), v = (r u' - u)/a, from the equation in t = ln r.
K = lambda t: besselk(2j * mpf(nu), sqrt(4 * a * rho * mp.e**t)).real
S = 2.0
tt = np.linspace(0, np.log(S), 401)
k0, k1 = float(K(0)), float(diff(K, 0))
uo = np.array([float(K(t)) for t in tt]) * ui[-1] / k0
vo = np.array([float(diff(K, t)) for t in tt]) * ui[-1] / k0
vo = (vo - uo) / a
assert abs(vo[0] - vi[-1]) < 1e-8  # the two solutions match at the shell
ro = np.exp(tt)

r = np.concatenate([ri, ro[1:]])
u2 = np.concatenate([ui, uo[1:]]) ** 2
v2 = np.concatenate([vi, vo[1:]]) ** 2 / np.maximum(r, 1) ** 2
def cumulative(f):
    return np.concatenate([[0.0], np.cumsum((f[1:] + f[:-1]) * np.diff(r) / 2)])
U, W = cumulative(u2), cumulative(v2)
i1 = N
M = U[i1] + W[i1]
g1 = np.zeros_like(r)
g1[1:] = -U[1:] / r[1:] ** 2 - W[1:]
g = cumulative(g1)
g -= g[i1]
def h(p):
    return (g + M / p * (r**p - 1)) / M

plt.rcParams.update({"font.size": 10, "font.family": "serif", "mathtext.fontset": "cm"})
fig, ax = plt.subplots(figsize=(5.8, 3.4))
ax.axhline(0, color="0.6", lw=0.8)
ax.plot(r, h(2.0), color="black", lw=1.8, label=r"$p=2$")
ax.plot(r, h(1.7), color="tab:blue", lw=1.6, ls=(0, (5, 2)), label=r"$p=1.7$")
ax.plot([1], [0], "o", color="black", ms=4)
ax.set_xlim(0, S)
ax.set_xlabel(r"radius $s$ of the displaced sphere, in units of the shell radius")
ax.set_ylabel(r"$h_p(s)/M$")
ax.legend(frameon=False, loc="upper left")
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "test_function.png", dpi=220, metadata={"Software": None})
print("h_2(0)/M = %.4f, h_1.7(0)/M = %.4f, h_2(2)/M = %.4f" % (h(2.0)[0], h(1.7)[0], h(2.0)[-1]))
