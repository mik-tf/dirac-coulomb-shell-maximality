"""Draw the certified critical charges of Table 1 of the paper."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
R = [6, 7, 8]
SHELL = [168.0472193497, 169.8609114387, 171.5535635872]
BALL = [167.9316573383, 169.7333642554, 171.4143050226]
FERMI = [167.8883331780, 169.6990125585, 171.3859306697]

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 11})
fig, ax = plt.subplots(figsize=(6.2, 2.9))
for vals, mark, col, name in ((SHELL, "o", "#1b4f8a", "thin shell"),
                              (BALL, "s", "#b5521b", "uniform ball"),
                              (FERMI, "^", "#3c7a3c", "Fermi law")):
    ax.plot([v - s for v, s in zip(vals, SHELL)], R, mark, color=col, ms=8, label=name)
ax.axvline(0, color="0.6", lw=0.8, zorder=0)
ax.set_yticks(R)
ax.set_yticklabels([f"{r} fm" for r in R])
ax.set_ylim(8.5, 5.5)
ax.set_xlim(-0.19, 0.02)
ax.set_xticks([-0.15, -0.10, -0.05, 0])
ax.set_xlabel("critical charge minus that of the shell")
ax.set_ylabel("root mean square radius")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
fig.savefig(os.path.join(HERE, "critical_charges.png"), dpi=220, bbox_inches="tight")
