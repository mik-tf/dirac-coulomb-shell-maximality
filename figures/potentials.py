"""Figure 1: potentials of the shell, the ball and the truncated Fermi law, rms radius 7 fm."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
RMS = 7.0
# Fermi parameters in fm, from results/cert_O2.txt (rounded).
C, Z, CUT = 8.6805, 0.5236, 19.9873

r = np.linspace(0.0, 16.0, 1601)
shell = 1.0 / np.maximum(r, RMS)
X = RMS * np.sqrt(5.0 / 3.0)
ball = np.where(r < X, (3 * X**2 - r**2) / (2 * X**3), 1.0 / np.maximum(r, X))

s = np.linspace(0.0, CUT, 40001)
ds = s[1] - s[0]
dens = 1.0 / (1.0 + np.exp((s - C) / Z))
def cumulative(f):
    return np.concatenate([[0.0], np.cumsum((f[1:] + f[:-1]) * ds / 2)])
q, m = cumulative(dens * s**2), cumulative(dens * s)
norm = q[-1]
assert abs(np.sqrt(cumulative(dens * s**4)[-1] / norm) - RMS) < 1e-3
qi, mi = np.interp(r, s, q), np.interp(r, s, m)
fermi = (np.where(r > 0, qi / np.maximum(r, 1e-12), 0.0) + m[-1] - mi) / norm

plt.rcParams.update({"font.size": 10, "font.family": "serif", "mathtext.fontset": "cm"})
fig, ax = plt.subplots(figsize=(5.8, 3.5))
ax.plot(r, shell, color="black", lw=1.8, label="shell")
ax.plot(r, ball, color="tab:blue", lw=1.6, label="uniform ball")
ax.plot(r, fermi, color="tab:red", lw=1.6, ls=(0, (5, 2)), label="truncated Fermi law")
ax.set_xlim(0, 16)
ax.set_ylim(0.05, 0.18)
ax.set_xlabel(r"distance $r$ from the centre (fm)")
ax.set_ylabel(r"potential $\phi(r)$ (fm$^{-1}$)")
ax.legend(frameon=False, loc="upper right")
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "potentials.png", dpi=220, metadata={"Software": None})
