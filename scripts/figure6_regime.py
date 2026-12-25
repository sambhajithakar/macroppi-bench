#!/usr/bin/env python3
"""Figure 6 of the Proteins manuscript: closure share against the regime variable r, from deposited result tables.
python3 figure6_regime.py --results ../results --outdir ../../manuscript/figures-proteins   (PNG 600 dpi + vector PDF)"""
import argparse, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
RC = {"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"], "font.size": 7, "axes.labelsize": 7,
      "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "axes.linewidth": 0.6, "pdf.fonttype": 42}
C = {"blue": "#0072B2", "verm": "#D55E00", "green": "#009E73", "pink": "#CC79A7", "orange": "#E69F00", "grey": "#666666"}
ap = argparse.ArgumentParser(); ap.add_argument("--results", default="../results"); ap.add_argument("--outdir", default="../../manuscript/figures-proteins")
o = ap.parse_args(); plt.rcParams.update(RC); os.makedirs(o.outdir, exist_ok=True)
d = pd.read_csv(f"{o.results}/phase12_regime_law.csv"); s = pd.read_csv(f"{o.results}/phase13_sampler_regime_steps.csv")
s = s[(s.step >= 30) & (s.step <= 90) & s.r.notna()]
c = 1.0969
x = np.logspace(-2.3, 2.3, 300)
fig, ax = plt.subplots(1, 2, figsize=(7, 2.8))
a = ax[0]
a.axvspan(c, 200, color="#EEEEEE", lw=0); a.plot(x, x / (x + c), color="black", lw=0.9, label="r / (r + 1.10)")
mk = {12: "o", 16: "s", 24: "^"}; col = {"R": C["blue"], "O": C["verm"]}
for (fam, n), g in d.groupby(["fam", "n"]):
    g = g[g.r > 0]; bins = np.logspace(-2, 2, 17); idx = np.digitize(g.r, bins); pts = []
    for i in range(1, len(bins)):
        gg = g[idx == i]
        if len(gg) >= 20: pts.append((np.sqrt(bins[i-1] * bins[i]), gg.share.mean()))
    if pts:
        pts = np.array(pts); a.scatter(pts[:, 0], pts[:, 1], marker=mk[n], s=12, color=col[fam], alpha=0.85, edgecolors="none")
a.scatter([], [], marker="o", s=12, color=C["blue"], label="Noised closed rings"); a.scatter([], [], marker="o", s=12, color=C["verm"], label="Noised open chains")
a.set_xscale("log"); a.set_xlim(0.005, 200); a.set_ylim(0, 1.02); a.axhline(0.5, color=C["grey"], lw=0.6, ls=":")
a.set_xlabel("r = V / (s_b sqrt(n - 1))"); a.set_ylabel("Closure share (bond-only energy)"); a.legend(frameon=False, loc="upper left")
a.text(0.5, 0.04, "closure dominates", transform=a.transAxes, ha="center", fontsize=6, color=C["grey"]) if False else None
a.text(-0.2, 1.04, "a", transform=a.transAxes, fontweight="bold", fontsize=9)
b = ax[1]; b.axvspan(c, 200, color="#EEEEEE", lw=0); b.plot(x, x / (x + c), color="black", lw=0.9)
cols = {"unguided": C["blue"], "closure_only": C["orange"], "closure_plus_geometry": C["green"]}
lab = {"unguided": "Unguided", "closure_only": "Closure only", "closure_plus_geometry": "Closure plus geometry"}
mks = {"unguided": "o", "closure_only": "s", "closure_plus_geometry": "^"}
for cnd, g in s.groupby("condition"):
    b.scatter(g.r, g.share_bond_cart, marker=mks[cnd], s=5, color=cols[cnd], alpha=0.5, edgecolors="none", label=lab[cnd])
b.set_xscale("log"); b.set_xlim(0.005, 200); b.set_ylim(0, 1.02); b.axhline(0.5, color=C["grey"], lw=0.6, ls=":")
b.set_xlabel("r on decoded C-alpha atoms"); b.set_ylabel("Closure share of the decoded structure"); b.legend(frameon=False, loc="upper left", markerscale=2)
b.text(-0.2, 1.04, "b", transform=b.transAxes, fontweight="bold", fontsize=9)
fig.tight_layout(); out = os.path.join(o.outdir, "figure6_regime")
fig.savefig(out + ".png", dpi=600); fig.savefig(out + ".pdf"); print("wrote", out)
