from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]               # repository root
DATA = ROOT / "data"; FIG = ROOT / "figures"; OUT = ROOT / "results" / "genome_size_vs_richness"
OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
#!/usr/bin/env python3
"""
Main figure (vertical, <out>_combined): (a) active subfamilies vs genome size, (b) active copies vs genome size, (c) active subfamilies vs
active copies. Second figure (<out>_map): (a) lineage map of richness at equal copy number vs the richness-size slope, (b) the ranked
richness at equal copy number.
Also writes <out>.png/pdf (supplement: one panel per lineage, richness vs genome size).
All slopes, intervals and P-values are phylogenetic generalized least squares (PGLS) fits, lambda by maximum likelihood.
Lines are drawn through each lineage's centroid with the fitted slope (the results files store slopes, not intercepts).
Genome size = assembly length minus the bp of active elements (default; --size lG, lN for the alternatives).
Inputs (same folder): all_species_active_richness.tsv, active_richness_pgls_results.csv, active_lC_pgls_results.csv,
  active_lS_vs_lC_pgls_results.csv, richness_given_copies_offsets.csv. Panels whose files are missing are skipped.
Usage: python3 plot_active_richness_clades.py [--matched tree_matched_species.csv] [--size lA|lG|lN] [--out active_richness_clades]
"""
import argparse, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
ap = argparse.ArgumentParser()
ap.add_argument("--table", default=str(OUT / "all_species_active_richness.tsv"))
ap.add_argument("--results", default=str(OUT / "active_richness_pgls_results.csv"))
ap.add_argument("--copies_results", default=str(OUT / "active_lC_pgls_results.csv"))
ap.add_argument("--richness_copies_results", default=str(OUT / "active_lS_vs_lC_pgls_results.csv"))
ap.add_argument("--offsets", default=str(OUT / "richness_given_copies_offsets.csv"))
ap.add_argument("--matched", default=str(OUT / "tree_matched_species.csv"))
ap.add_argument("--size", default="lA", choices=["lA", "lG", "lN"])
ap.add_argument("--out", default=str(FIG / "active_richness_clades"))
a = ap.parse_args()
d = pd.read_csv(a.table, sep="\t")
if a.matched and os.path.exists(a.matched): d = d[d.species.isin(pd.read_csv(a.matched).species)]      # restrict to genomes on the tree
order = ["Fish", "Insecta", "Fungi", "Protists", "OtherInvertebrates", "Land plants", "Herptiles", "Mammalia", "Aves"]
names = {"Insecta": "Insects", "OtherInvertebrates": "Other invertebrates", "Mammalia": "Mammals", "Aves": "Birds"}
pal = {"Fish": "#1F77B4", "Insecta": "#E69F00", "Fungi": "#009E73", "Protists": "#CC79A7", "OtherInvertebrates": "#56B4E9",
       "Land plants": "#D55E00", "Herptiles": "#8C6D31", "Mammalia": "#6A3D9A", "Aves": "#00B3B3"}
GREY = "#7A7A7A"
SUP = str.maketrans("-0123456789", "\u207b\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079")
def z(v): return round(v, 2) + 0.0                      # avoids printing "-0.00"
def pf(p):
    if p < 1e-15: return "P < 10" + "-15".translate(SUP)
    if p < 1e-3: m, e = f"{p:.0e}".split("e"); return f"P = {m}\u00d710" + str(int(e)).translate(SUP)
    return f"P = {p:.2f}" if p >= 0.01 else f"P = {p:.3f}"
def load(path, sv=None):
    rr = pd.read_csv(path); rr = rr[rr.size_var == (sv or a.size)]
    return rr[rr.model == "clade"].set_index("grp"), rr[rr.model == "global"].iloc[0]
def fit(r, g):
    if g not in r.index: return None
    b = r.loc[g]; return b.slope, b.slope - 1.96 * b.se, b.slope + 1.96 * b.se, b.p
def lab(r, g, n):
    f = fit(r, g); nm = names.get(g, g)
    return f"{nm} (n = {n}): {z(f[0]):.2f} [{z(f[1]):.2f}, {z(f[2]):.2f}], {pf(f[3])}" if f else f"{nm} (n = {n}): no fit"
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False, "font.size": 10})
R_S, G_S = load(a.results)
XL = "Genome size (Mb)"
size_xt = (list(np.log10([1e7, 1e8, 1e9])), ["10", "100", "1000"])
p10 = lambda lo, hi: (list(range(lo, hi + 1)), [f"10{str(i).translate(SUP)}" for i in range(lo, hi + 1)])
sub_yt = ([0, 1, 2, 3], ["1", "10", "100", "1000"])
FOLD_T = ([0.05, 0.1, 0.25, 0.5, 1, 2, 5, 10], ["0.05", "0.1", "0.25", "0.5", "1", "2", "5", "10"])

# ---------------- supplement: one panel per lineage (richness vs genome size)
fig, axs = plt.subplots(3, 3, figsize=(10.2, 9.0))
for ax, g in zip(axs.ravel(), order):
    s = d[d.grp == g]; x, y = s[a.size].values, s.lS.values; f = fit(R_S, g)
    ax.scatter(x, y, s=14, c=pal[g], alpha=.6, lw=0)
    if f:
        xm, ym = x.mean(), y.mean(); xx = np.array([x.min(), x.max()]); ax.plot(xx, ym + f[0] * (xx - xm), c="k", lw=1.35)
        txt = f"slope {z(f[0]):.2f}\n[{z(f[1]):.2f}, {z(f[2]):.2f}]\n{pf(f[3])}"
    else: txt = "no fit"
    ax.set_title(f"{names.get(g, g)} (n = {len(s)})", fontsize=9.5, loc="left", fontweight="bold")
    ax.text(0.04, 0.95, txt, transform=ax.transAxes, ha="left", va="top", fontsize=8, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=.85))
    ax.set_xticks(size_xt[0]); ax.set_xticklabels(size_xt[1]); ax.set_yticks(sub_yt[0]); ax.set_yticklabels(sub_yt[1]); ax.set_xlim(6.6, 9.9); ax.set_ylim(-0.15, 3.15)
for ax in axs[-1]: ax.set_xlabel(XL)
for ax in axs[:, 0]: ax.set_ylabel("Active subfamilies")
fig.tight_layout(); fig.savefig(f"{a.out}.png", dpi=200, facecolor="white"); fig.savefig(f"{a.out}.pdf", facecolor="white"); print("saved", a.out)

# ---------------- main figure
def scatter_panel(ax, xcol, ycol, r, GL, xlabel, xt, ylabel, yt, xlim, ylim, tag):
    small = d[~d.grp.isin(order)]
    ax.scatter(small[xcol], small[ycol], s=12, c="#C9CED4", alpha=.6, lw=0, zorder=1)
    handles, labels = [Line2D([], [], marker="o", ls="", c="#C9CED4", ms=5)], [f"other clades, n < 15 (n = {len(small)})"]
    for g in order:
        s = d[d.grp == g]; x, y = s[xcol].values, s[ycol].values; f = fit(r, g)
        ax.scatter(x, y, s=15, c=pal[g], alpha=.45, lw=0, zorder=2)
        if f:
            xm, ym = x.mean(), y.mean(); xx = np.array([x.min(), x.max()])
            ax.plot(xx, ym + f[0] * (xx - xm), c=pal[g], lw=1.9, zorder=3, solid_capstyle="round"); handles.append(Line2D([], [], c=pal[g], lw=1.9))
        else: handles.append(Line2D([], [], marker="o", ls="", c=pal[g], ms=5))
        labels.append(lab(r, g, len(s)))
    xa, ya = d[xcol].values, d[ycol].values; xx = np.array([xa.min(), xa.max()]); xm, ym = xa.mean(), ya.mean()
    ax.plot(xx, ym + GL.slope * (xx - xm), c=GREY, lw=2.0, zorder=2.6, solid_capstyle="round", path_effects=[pe.Stroke(linewidth=3.1, foreground="white"), pe.Normal()])
    handles.insert(0, Line2D([], [], c=GREY, lw=2.0))
    labels.insert(0, f"All species (n = {len(d)}): {z(GL.slope):.2f} [{z(GL.slope-1.96*GL.se):.2f}, {z(GL.slope+1.96*GL.se):.2f}], {pf(GL.p)}")
    ax.set_xticks(xt[0]); ax.set_xticklabels(xt[1]); ax.set_yticks(yt[0]); ax.set_yticklabels(yt[1]); ax.set_xlim(*xlim); ax.set_ylim(*ylim)
    ax.set_xlabel(xlabel, fontsize=11); ax.set_ylabel(ylabel, fontsize=11); ax.tick_params(labelsize=10)
    ax.legend(handles, labels, title="PGLS slope [95% CI]", title_fontsize=9.5, frameon=False, fontsize=8.6, loc="upper left", handlelength=2.0, borderaxespad=.3)
    ax.text(-0.10, 1.01, tag, transform=ax.transAxes, fontsize=15, fontweight="bold")

def map_panel(ax, o, r, tag):
    rng = d.groupby("grp")[a.size].agg(lambda v: v.max() - v.min())              # range of genome size, orders of magnitude
    L = [g for g in order if g in o.index and g in r.index]; YL = (-1.3, 3.6)
    OFF = {"Mammalia": (0, 26), "Aves": (-44, 30), "Herptiles": (-62, -18), "Fish": (-30, -44), "Fungi": (-34, 40), "Insecta": (62, 34),
           "OtherInvertebrates": (70, -34), "Protists": (22, 46), "Land plants": (0, -36)}
    for g in L:
        x, lo, hi = o.loc[g, "fold"], o.loc[g, "lo"], o.loc[g, "hi"]; y, se = r.loc[g, "slope"], r.loc[g, "se"]
        wide = 2 * 1.96 * se > 3                                                  # slope interval too wide to draw in full (birds)
        ax.plot([lo, hi], [y, y], c=pal[g], lw=1.3, alpha=.45, zorder=2)
        ax.plot([x, x], [max(y - 1.96 * se, YL[0]), min(y + 1.96 * se, YL[1])], c=pal[g], lw=1.3, alpha=.45, zorder=2, ls=(0, (3, 2)) if wide else "-")
        ax.scatter(x, y, s=60 + 520 * rng[g], c=pal[g], edgecolor="white", lw=1.2, zorder=3)
        ax.annotate(names.get(g, g), (x, y), xytext=OFF[g], textcoords="offset points", ha="center", va="center", fontsize=10, fontweight="bold", color=pal[g], zorder=5,
                    arrowprops=dict(arrowstyle="-", color=pal[g], lw=0.9, alpha=.8, shrinkA=0, shrinkB=4), path_effects=[pe.withStroke(linewidth=2.8, foreground="white")])
    ax.axvline(1, c="#8A96A3", lw=1, ls="--", zorder=1); ax.axhline(0, c="#8A96A3", lw=1, ls="--", zorder=1)
    ax.set_xscale("log"); ax.set_xlim(0.03, 20); ax.set_ylim(*YL); ax.set_xticks(FOLD_T[0]); ax.set_xticklabels(FOLD_T[1]); ax.tick_params(labelsize=10)
    ax.set_xlabel("Richness at equal copy number (fold change)", fontsize=11); ax.set_ylabel("Slope of richness on genome size", fontsize=11)
    for k in (0.1, 0.5, 1.5): ax.scatter([], [], s=60 + 520 * k, c="#BBB", edgecolor="white", label=f"{k}")
    ax.legend(title="Genome size range (orders)", frameon=False, fontsize=8.5, title_fontsize=9, loc="upper center", bbox_to_anchor=(0.46, 1.0), ncol=3, labelspacing=1.2, columnspacing=1.2, borderpad=0.4, handletextpad=0.6)
    ax.text(-0.10, 1.01, tag, transform=ax.transAxes, fontsize=15, fontweight="bold")

def forest_panel(ax, o, tag):
    L = [g for g in order if g in o.index]; rk = o.loc[L].sort_values("fold").index
    for i, g in enumerate(rk):
        x, lo, hi = o.loc[g, "fold"], o.loc[g, "lo"], o.loc[g, "hi"]
        ax.plot([lo, hi], [i, i], c=pal[g], lw=2.6, solid_capstyle="round"); ax.scatter(x, i, s=70, c=pal[g], edgecolor="white", lw=1, zorder=3)
        ax.text(25, i, f"{x:.2f}  [{lo:.2f}, {hi:.2f}]", va="center", ha="left", fontsize=9, color="#333")
    ax.axvline(1, c="#8A96A3", lw=1, ls="--"); ax.set_xscale("log"); ax.set_xlim(0.03, 20); ax.set_xticks(FOLD_T[0]); ax.set_xticklabels(FOLD_T[1])
    ax.set_yticks(range(len(rk))); ax.set_yticklabels([f"{names.get(g, g)} (n = {int(o.loc[g, 'n'])})" for g in rk], fontsize=10)
    ax.set_xlabel("Richness at equal copy number (fold change)", fontsize=11); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    ax.text(-0.10, 1.01, tag, transform=ax.transAxes, fontsize=15, fontweight="bold")

have = dict(b=os.path.exists(a.copies_results), c=os.path.exists(a.richness_copies_results), d=os.path.exists(a.offsets))
rows = ["a"] + [k for k in "bc" if have[k]]
H = {"a": 7.0, "b": 7.0, "c": 7.0}
fig, axs = plt.subplots(len(rows), 1, figsize=(8.6, sum(H[k] for k in rows)), gridspec_kw={"height_ratios": [H[k] for k in rows]}); axs = dict(zip(rows, np.atleast_1d(axs)))
scatter_panel(axs["a"], a.size, "lS", R_S, G_S, XL, size_xt, "Active subfamilies", sub_yt, (6.6, 9.8), (-0.15, 3.75), "a")
if have["b"]:
    R_C, G_C = load(a.copies_results)
    scatter_panel(axs["b"], a.size, "lC", R_C, G_C, XL, size_xt, "Active copies", p10(1, 7), (6.6, 9.8), (0.7, np.ceil(d.lC.max()) + 1.7), "b")
if have["c"]:
    R_R, G_R = load(a.richness_copies_results, "lC")
    scatter_panel(axs["c"], "lC", "lS", R_R, G_R, "Active copies", p10(1, 7), "Active subfamilies", sub_yt, (0.7, np.ceil(d.lC.max()) + 0.1), (-0.15, 3.75), "c")
fig.tight_layout(); fig.savefig(f"{a.out}_combined.png", dpi=200, facecolor="white"); fig.savefig(f"{a.out}_combined.pdf", facecolor="white"); print("saved", a.out + "_combined")

# ---------------- second figure: lineage map (a) and ranked offsets (b)
if have["d"]:
    o = pd.read_csv(a.offsets).set_index("lineage"); rr = pd.read_csv(a.results); rr = rr[(rr.size_var == a.size) & (rr.model == "clade")].set_index("grp")
    fig, (m_ax, f_ax) = plt.subplots(2, 1, figsize=(8.6, 12.2), gridspec_kw={"height_ratios": [7.4, 4.8]})
    map_panel(m_ax, o, rr, "a"); forest_panel(f_ax, o, "b")
    fig.tight_layout(); fig.savefig(f"{a.out}_map.png", dpi=200, facecolor="white"); fig.savefig(f"{a.out}_map.pdf", facecolor="white"); print("saved", a.out + "_map")
