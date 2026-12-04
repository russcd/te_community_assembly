#!/usr/bin/env python3
"""
Sampling-depth controls for the dominance-abundance relationship (robustness section of the text).

Concern: genomes with more copies yield more completely resolved abundance distributions, so a rise of Gini with total copy number N could
reflect sampling depth rather than biology.
(1) Depth-matched group: total TE abundance spans more than five orders of magnitude across eukaryotes but only a few-fold among mammals, so
    the relationship is tested within mammals (partial Spearman of Gini with log N controlling log richness; the correlation between the
    linear residuals, as elsewhere in the repository).
(2) Rarefaction: every mammalian genome's copy numbers are subsampled WITHOUT replacement (multivariate hypergeometric) to a common number of
    copies D, richness and Gini are recomputed on the subsample (mean over B replicates), and Gini_rarefied is related to the genome's
    ORIGINAL log N, controlling rarefied richness. If dominance reflected sampling depth, the association should vanish once every genome is
    sampled to the same depth. D = the smallest N among mammals (no genome is upsampled), the 10th percentile of N (genomes below it dropped), and fixed shallow depths of
    100,000, 10,000 and 3,000 copies. The first two remove few or no subfamilies (every mammal has more than 1.6 million copies), so the
    shallow depths are the informative test of whether the association survives heavy thinning.
Reconstructed from the description in the manuscript; the original script was not available.
Inputs: results/analysis/p1_counts.tsv (process_counts.py), data/derived/pgls_clades.tsv, data/raw/TE_subfamily_counts_by_species.tsv.gz
Output: results/analysis/sampling_depth_controls.csv, printed summary.   Usage: python3 analysis/sampling_depth_controls.py
"""
import numpy as np, pandas as pd
from scipy import stats
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; DATA = ROOT / "data"; OUT = ROOT / "results" / "analysis"; OUT.mkdir(parents=True, exist_ok=True)
B = 200; rng = np.random.default_rng(17)

m = pd.read_csv(OUT / "p1_counts.tsv", sep="\t")
cl = pd.read_csv(DATA / "derived" / "pgls_clades.tsv", sep="\t")[["species", "clade"]].drop_duplicates("species")
mam = m.merge(cl, on="species")
mam = mam[mam.clade == "Mammalia"].reset_index(drop=True)
raw = pd.read_csv(DATA / "raw" / "TE_subfamily_counts_by_species.tsv.gz", sep="\t").set_index("species")
vec = lambda s: np.array([int(x) for x in str(s).split(",")]) if str(s) not in ("nan", "") else np.array([], int)
counts = {sp: vec(raw.loc[sp, "subfamily_counts"]) for sp in mam.species}
counts = {sp: v[v > 0] for sp, v in counts.items()}
assert all(int(counts[sp].sum()) == int(round(n)) for sp, n in zip(mam.species, mam.N)), "copy vectors do not match p1_counts"

def rs(y, X):
    X = np.column_stack([np.ones(len(y)), X]); return y - X @ np.linalg.pinv(X.T @ X) @ X.T @ y
def pspear(y, x, z): return stats.spearmanr(rs(y, z), rs(x, z))        # Spearman between linear residuals given covariate z
def gini(x):
    x = np.sort(np.asarray(x, float)); n = len(x)
    return (2 * np.arange(1, n + 1) - n - 1) @ x / (n * x.sum()) if n > 1 else np.nan

rows = []
def add(analysis, n, depth, r):
    rows.append(dict(analysis=analysis, n_genomes=n, depth_copies=depth, rho=r[0], P=r[1])); print(f"{analysis:62s} n={n:3d}  rho = {r[0]:+.3f}   P = {r[1]:.1e}")

print(f"mammals: {len(mam)} genomes; total copies N range {mam.N.min():,.0f} to {mam.N.max():,.0f} ({mam.N.max()/mam.N.min():.1f}-fold; all genomes {m.N.max()/m.N.min():.1e}-fold)\n")
lN, lS, g = np.log(mam.N.values), np.log(mam.S.values), mam.gini.values
add("(1) depth-matched group: Spearman(Gini, N)", len(mam), np.nan, stats.spearmanr(g, mam.N))
add("(1) depth-matched group: partial, Gini ~ log N | log S", len(mam), np.nan, pspear(g, lN, lS))

def rarefy(D, keep):
    sub = mam[keep].reset_index(drop=True); Gm = np.zeros(len(sub)); Sm = np.zeros(len(sub)); Gsd = np.zeros(len(sub))
    for i, sp in enumerate(sub.species):
        x = counts[sp]; gs = np.empty(B); ss = np.empty(B)
        for b in range(B):
            r = rng.multivariate_hypergeometric(x, D); r = r[r > 0]; gs[b] = gini(r); ss[b] = len(r)
        Gm[i], Sm[i], Gsd[i] = gs.mean(), ss.mean(), gs.std()
    return sub, Gm, Sm, Gsd

for lab, D in [("smallest N among mammals", int(mam.N.min())), ("10th percentile of N", int(np.floor(mam.N.quantile(.10)))),
                 ("fixed, 100,000", 100000), ("fixed, 10,000", 10000), ("fixed, 3,000", 3000)]:
    keep = (mam.N >= D).values
    sub, Gm, Sm, Gsd = rarefy(D, keep)
    lNs = np.log(sub.N.values)
    add(f"(2) unrarefied, same genomes (D = {lab})", len(sub), np.nan, pspear(sub.gini.values, lNs, np.log(sub.S.values)))
    add(f"(2) RAREFIED to D = {D:,} copies ({lab}): partial, Gini_rar ~ log N | log S_rar", len(sub), D, pspear(Gm, lNs, np.log(Sm)))
    add(f"(2) RAREFIED to D = {D:,} copies ({lab}): Spearman(Gini_rar, N)", len(sub), D, stats.spearmanr(Gm, sub.N))
    print(f"     mean replicate SD of Gini_rar = {Gsd.mean():.4f}; mean richness lost by rarefaction = {100*(1-Sm.mean()/sub.S.mean()):.0f}%")
pd.DataFrame(rows).to_csv(OUT / "sampling_depth_controls.csv", index=False)
