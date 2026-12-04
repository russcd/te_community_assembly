#!/usr/bin/env python3
"""
Is the arrival ~ richness relationship negative (as a detection artefact would produce)?
Uses arrival_master.tsv from build_arrival_inputs.py; compares the ORIGINAL inputs
(BLAST-subset, fused Kimura lines dropped) with the CORRECTED inputs.

Predictor: resident richness S_res = S - n_arr, so arrivals cannot inflate their own predictor.
Model: Poisson quasi-likelihood GLM (log link), n_arr ~ log(S_res) + log(N), SEs clustered by
genus (robust to over-dispersion). The coefficient on log(S_res) is the scaling exponent.
No phylogenetic correction. Assumption: masking does not decrease as resident richness rises.
Usage: python3 arrival_richness_check.py --master arrival_master.tsv --out results
"""
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]               # repository root
DATA = ROOT / "data"; OUT = ROOT / "results" / "arrival_artefact"
OUT.mkdir(parents=True, exist_ok=True)
import argparse, os, warnings
import numpy as np, pandas as pd
import statsmodels.api as sm, statsmodels.formula.api as smf
from scipy import stats
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")
ap = argparse.ArgumentParser(); ap.add_argument("--master", default=str(DATA / "derived" / "arrival_master.tsv")); ap.add_argument("--out", default=str(OUT))
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
T = [3, 4, 5, 6, 7]; MAIN = 5
M = pd.read_csv(a.master, sep="\t")
M["genus"] = M.binomial.str.split().str[0]; M["gid"] = pd.factorize(M.genus)[0]

def build(version, t):
    sfx = "_legacy" if version == "original" else ""
    x = pd.DataFrame({"species": M.species, "gid": M.gid, "A": M[f"n_arr_t{t}{sfx}"],
                      "E": M[f"n_exp_t{t}{sfx}"], "S": M[f"S{sfx}"], "N": M[f"N{sfx}"],
                      "gini": M[f"gini{sfx}"], "J": M[f"J{sfx}"]})
    x["Sres"] = x.S - x.A
    x = x[(x.Sres >= 1)].copy()
    x["lSres"], x["lN"] = np.log(x.Sres), np.log(x.N)
    x["frac"] = x.A / x.S
    return x

def fit(x):
    m = smf.glm("A ~ lSres + lN", x, family=sm.families.Poisson()).fit(cov_type="cluster", cov_kwds={"groups": x.gid})
    ci = m.conf_int().loc["lSres"]
    return m.params.lSres, ci[0], ci[1], m.pvalues.lSres

def partial_rho(a, b, c):
    ra, rb, rc = (stats.rankdata(v) for v in (a, b, c))
    ra = ra - np.polyval(np.polyfit(rc, ra, 1), rc); rb = rb - np.polyval(np.polyfit(rc, rb, 1), rc)
    return stats.pearsonr(ra, rb)[0]

rows = []
for t in T:
    r = {"t": t}
    for v in ["original", "corrected"]:
        x = build(v, t); b, lo, hi, p = fit(x)
        r.update({f"n_{v}": len(x), f"arr_{v}": x.A.mean(), f"b_{v}": b, f"lo_{v}": lo, f"hi_{v}": hi, f"P_{v}": p,
                  f"rho_{v}": partial_rho(x.A, x.Sres, x.N), f"pct1_{v}": 100 * (x.A > 0).mean()})
    rows.append(r)
res = pd.DataFrame(rows)

def fp(p): return f"{p:.1e}" if p < 1e-3 else f"{p:.3f}"
tA = pd.DataFrame({
    "Cut-off t (%)": res.t, "Genomes": res.n_corrected,
    "Mean arrivals/genome (original)": res.arr_original.round(1), "Mean arrivals/genome (corrected)": res.arr_corrected.round(1),
    "Exponent, original [95% CI]": [f"{r.b_original:.2f} [{r.lo_original:.2f}, {r.hi_original:.2f}]" for r in res.itertuples()],
    "Exponent, corrected [95% CI]": [f"{r.b_corrected:.2f} [{r.lo_corrected:.2f}, {r.hi_corrected:.2f}]" for r in res.itertuples()],
    "P (corrected)": [fp(p) for p in res.P_corrected],
    "Partial Spearman rho, corrected": res.rho_corrected.round(2)})

x5 = build("corrected", MAIN); x5["q"] = pd.qcut(x5.Sres, 4, labels=["Q1", "Q2", "Q3", "Q4"])
quart = x5.groupby("q", observed=True).agg(n=("A", "size"), medS=("Sres", "median"), arr=("A", "mean"),
        pct=("A", lambda v: 100 * (v > 0).mean()), frac=("frac", "mean")).reset_index()
tB = pd.DataFrame({"Resident-richness quartile": quart.q.astype(str), "Genomes": quart.n,
                   "Median resident subfamilies": quart.medS.astype(int), "Mean arrivals/genome": quart.arr.round(1),
                   "Genomes with >=1 arrival (%)": quart.pct.round(1), "Mean arrival fraction (arrivals/S)": quart.frac.round(3)})

# non-phylogenetic preview of the main model: Gini ~ l_arr + l_exp + logS
pv = []
for v in ["original", "corrected"]:
    sfx = "_legacy" if v == "original" else ""
    d = pd.DataFrame({"gini": M[f"gini{sfx}"], "J": M[f"J{sfx}"], "l_arr": np.log1p(M[f"n_arr_t{MAIN}{sfx}"]),
                      "l_exp": np.log1p(M[f"n_exp_t{MAIN}{sfx}"]), "logS": np.log(M[f"S{sfx}"]), "gid": M.gid})
    for y in ["gini"]:
        m = smf.ols(f"{y} ~ l_arr + l_exp + logS", d).fit(cov_type="cluster", cov_kwds={"groups": d.gid})
        pv.append({"inputs": v, "response": y, "b_l_arr": m.params.l_arr, "se": m.bse.l_arr, "P": m.pvalues.l_arr,
                   "b_l_exp": m.params.l_exp, "n": int(m.nobs)})
pv = pd.DataFrame(pv)

with open(f"{a.out}/TableS_arrival_richness.csv", "w") as fh:
    fh.write("Table S-A. Arrival-richness scaling, original vs corrected inputs\n"); tA.to_csv(fh, index=False)
    fh.write("\nTable S-B. Arrivals by resident-richness quartile (corrected inputs, t = 5%)\n"); tB.to_csv(fh, index=False)
with open(f"{a.out}/TableS_arrival_richness.md", "w") as fh:
    fh.write("**Table S-A.**\n\n" + tA.to_markdown(index=False) + "\n\n**Table S-B.**\n\n" + tB.to_markdown(index=False) + "\n")
pv.round(4).to_csv(f"{a.out}/ols_preview_main_model.csv", index=False)
print(tA.to_string(index=False)); print(); print(tB.to_string(index=False)); print("\nOLS preview (non-phylogenetic), t=5%:"); print(pv.round(4).to_string(index=False))

# ---------------------------------------------------------------- figure
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .8, "pdf.fonttype": 42})
G, B = "#8A96A3", "#0072B2"
fig, ax = plt.subplots(1, 3, figsize=(11, 3.6))
for v, col, lab in [("original", G, "Original inputs"), ("corrected", B, "Corrected inputs")]:
    x = build(v, MAIN); x["dec"] = pd.qcut(np.log10(x.Sres), 10, duplicates="drop")
    d = x.groupby("dec", observed=True).agg(s=("Sres", lambda z: np.log10(z).median()), A=("A", "mean"), se=("A", lambda z: z.std() / np.sqrt(len(z))))
    ax[0].errorbar(d.s, d.A, yerr=d.se, fmt="-o", color=col, ms=3.5, capsize=2, lw=1.3, label=lab)
ax[0].set(xlabel="Resident subfamilies, S − arrivals (log$_{10}$, decile medians)", ylabel="Mean arrivals per genome"); ax[0].legend(frameon=False, fontsize=8, loc="upper left")
off = .09
for v, col, sh, lab in [("original", G, -off, "Original"), ("corrected", B, off, "Corrected")]:
    ax[1].errorbar(res.t + sh, res[f"b_{v}"], yerr=[res[f"b_{v}"] - res[f"lo_{v}"], res[f"hi_{v}"] - res[f"b_{v}"]], fmt="o", color=col, capsize=2, label=lab)
ax[1].axhline(0, color="k", lw=.8); ax[1].axhline(1, color="k", lw=.6, ls=":")
ax[1].set(xlabel="Divergence cut-off defining arrivals (%)", ylabel="Arrival–resident-richness exponent", xticks=T); ax[1].legend(frameon=False, fontsize=8, loc="best")
xo = build("original", MAIN); xo["q"] = pd.qcut(xo.Sres, 4, labels=["Q1", "Q2", "Q3", "Q4"])
qo = xo.groupby("q", observed=True).frac.mean(); w = .38; i = np.arange(4)
ax[2].bar(i - w/2, qo.values, w, color=G, label="Original"); ax[2].bar(i + w/2, quart.frac.values, w, color=B, label="Corrected")
ax[2].set_xticks(i); ax[2].set_xticklabels(["Q1", "Q2", "Q3", "Q4"])
ax[2].set(xlabel="Resident-richness quartile", ylabel="Mean arrival fraction (arrivals / S)"); ax[2].legend(frameon=False, fontsize=8)
for k, a_ in zip("ABC", ax): a_.set_title(k, loc="left", fontweight="bold")
fig.tight_layout(); fig.savefig(f"{a.out}/FigureS_arrival_richness.pdf"); fig.savefig(f"{a.out}/FigureS_arrival_richness.png", dpi=300)
