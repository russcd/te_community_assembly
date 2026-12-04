#!/usr/bin/env python3
"""
Arrival figure (Gini only): arrivals lower dominance, resident expansion raises it.
  a  partial relationship between Gini and recent arrivals (both residualised on log S)
  b  PGLS coefficients for arrivals and resident expansion on Gini, 5% cut-off
  c  both coefficients across Kimura cut-offs of 3-7%
Inputs (from arrival/): arrival_pgls_results.csv (fit_arrival_pgls.R), arr_thr5.tsv
Usage: python3 plot_arrival_result.py [--results arrival_pgls_results.csv] [--table arr_thr5.tsv] [--out arrival_result]
"""
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]               # repository root
DATA = ROOT / "data"; FIG = ROOT / "figures"; OUT = ROOT / "results" / "arrival"
OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
import argparse
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

ap = argparse.ArgumentParser()
ap.add_argument("--results", default=str(OUT / "arrival_pgls_results.csv"))
ap.add_argument("--table", default=str(OUT / "arr_thr5.tsv"))
ap.add_argument("--out", default=str(FIG / "arrival_result"))
a = ap.parse_args()
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False,
                     "font.size": 9, "axes.labelsize": 9.5, "xtick.labelsize": 8, "ytick.labelsize": 8})
C = {"arr": "#2E7D74", "exp": "#B0453A", "obs": "#1B3A5C", "g": "#8A96A3"}

def resid(y, x):
    X = np.column_stack([np.ones(len(x)), x]); return y - X @ np.linalg.pinv(X.T @ X) @ X.T @ y
def pfmt(p): return f"P = {p:.1e}" if p < 1e-3 else f"P = {p:.3f}"

R = pd.read_csv(a.results); P = R[R.model == "PGLS"].sort_values("thr").reset_index(drop=True)
d = pd.read_csv(a.table, sep="\t")
p5 = P[P.thr == 5].iloc[0]

fig = plt.figure(figsize=(11, 3.6)); gs = GridSpec(1, 3, wspace=.42, figure=fig)

# a
ax = fig.add_subplot(gs[0, 0])
rx, ry = resid(d.l_arr.values, d.logS.values), resid(d.gini.values, d.logS.values)
ax.scatter(rx, ry, s=7, c=C["obs"], alpha=.30, lw=0)
sl = np.polyfit(rx, ry, 1); xx = np.linspace(rx.min(), rx.max(), 20)
ax.plot(xx, np.polyval(sl, xx), c=C["arr"], lw=2.5)
ax.axhline(0, c=C["g"], lw=.6); ax.axvline(0, c=C["g"], lw=.6)
ax.set_xlabel(r"recent arrivals  $\log(1+n_{arr})$  (resid | $\log S$)")
ax.set_ylabel(r"Gini  (residual | $\log S$)")
ax.text(-0.20, 1.05, "a", transform=ax.transAxes, fontsize=13, fontweight="bold")

# b
ax = fig.add_subplot(gs[0, 1])
rows = [("recent\narrivals", p5.b_arr, p5.se_arr, p5.p_arr, C["arr"]),
        ("expanding\nresidents", p5.b_exp, p5.se_exp, p5.p_exp, C["exp"])]
y = [1, 0]
for yi, (lab, b, se, p, c) in zip(y, rows):
    ax.plot([b - 1.96 * se, b + 1.96 * se], [yi] * 2, c=c, lw=2.6, solid_capstyle="round")
    ax.scatter(b, yi, s=52, c=c, edgecolor="white", lw=1, zorder=3)
    ax.text(b, yi + 0.28, pfmt(p), fontsize=7.5, ha="center", color=c)
ax.axvline(0, c="k", lw=1, ls="--", alpha=.6)
ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=8); ax.set_ylim(-0.6, 1.6)
lim = max(abs(p5.b_arr) + 1.96 * p5.se_arr, abs(p5.b_exp) + 1.96 * p5.se_exp) + 0.006
ax.set_xlim(-lim, lim); ax.set_xlabel("PGLS coefficient on Gini")
ax.text(-0.20, 1.05, "b", transform=ax.transAxes, fontsize=13, fontweight="bold")

# c
ax = fig.add_subplot(gs[0, 2]); off = .06
for key, c, sh, lab in [("arr", C["arr"], -off, "arrivals"), ("exp", C["exp"], off, "expansion")]:
    ax.errorbar(P.thr + sh, P[f"b_{key}"], yerr=1.96 * P[f"se_{key}"], fmt="o-", c=c, lw=1.8, ms=5, capsize=3,
                mfc="white", mec=c, mew=1.5, label=lab)
ax.axhline(0, c="k", lw=1, ls="--", alpha=.6)
ax.set_xlim(2.6, 7.4); ax.set_xticks([3, 4, 5, 6, 7])
ax.set_xlabel('Kimura threshold for "recent" (%)'); ax.set_ylabel("PGLS coefficient on Gini")
lo, hi = ax.get_ylim(); ax.set_ylim(lo, hi + 0.16 * (hi - lo))
ax.legend(frameon=False, fontsize=8, loc="upper left", ncol=2)
ax.text(-0.22, 1.05, "c", transform=ax.transAxes, fontsize=13, fontweight="bold")

fig.savefig(f"{a.out}.png", dpi=220, bbox_inches="tight", facecolor="white")
fig.savefig(f"{a.out}.pdf", bbox_inches="tight", facecolor="white")
print("saved", a.out)
