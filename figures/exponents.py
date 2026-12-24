"""Figure 3: exponents at fixed radius, read from results/cert_O2.txt."""
from pathlib import Path
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
text = (HERE / "../results/cert_O2.txt").read_text()
def read(name):
    found = re.findall(r"R = ([\d.]+) fm: %s in \[([\d.]+)" % name, text)
    return {float(a): float(b) for a, b in found}
loc, far = read("p_loc"), read("p_far")
cert, current = {}, None
for line in text.splitlines():
    m = re.search(r"R = ([\d.]+) fm", line)
    if m:
        current = float(m.group(1))
    m = re.search(r"shell maximal at p = ([\d.]+): PASS", line)
    if m and current is not None:
        cert[current] = float(m.group(1))
assert sorted(loc) == sorted(far) == sorted(cert) == [0.1, 1.0, 7.0, 10.0, 20.0], (loc, far, cert)

plt.rcParams.update({"font.size": 10, "font.family": "serif", "mathtext.fontset": "cm"})
fig, ax = plt.subplots(figsize=(5.8, 3.6))
x = sorted(loc)
ax.axhline(1.892, color="0.35", lw=1.0, ls="--")
ax.text(20, 1.897, r"$1.892$, every radius", ha="right", va="bottom", fontsize=9)
ax.plot(x, [cert[i] for i in x], "s", color="black", ms=5, label="certified maximal")
ax.plot(x, [far[i] for i in x], "o-", color="tab:red", lw=1.4, ms=4, label=r"$p_{\mathrm{far}}$: not maximal below")
ax.plot(x, [loc[i] for i in x], "^-", color="tab:blue", lw=1.4, ms=4, label=r"$p_{\mathrm{loc}}$: not maximal below")
ax.set_xscale("log")
ax.set_xticks([0.1, 1, 7, 20], ["0.1", "1", "7", "20"])
ax.minorticks_off()
ax.set_ylim(1.5, 1.93)
ax.set_xlabel(r"shell radius $R$ (fm)")
ax.set_ylabel(r"exponent $p$")
ax.legend(frameon=False, loc="lower left", fontsize=9)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
fig.tight_layout()
fig.savefig(HERE / "exponents.png", dpi=220, metadata={"Software": None})
