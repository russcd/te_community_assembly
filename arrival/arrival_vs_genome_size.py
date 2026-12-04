#!/usr/bin/env python3
"""
Arrival statistics used in the genome-size section, original vs corrected inputs.

(1) Arrival fraction (n_arr / S at the 5% cut-off): land plants vs the three scaling clades
    (fish, fungi, insects), one-sided Mann-Whitney (plants lower). Reproduces the original text
    values (0.018 vs 0.057, P = 1.7e-10) from the original inputs.
(2) Per-clade Spearman correlation between recent arrivals and genome size (assembly length),
    to compare with the scaling of active richness. NOTE: the original per-clade table (Table SX)
    is not in the repository, so this is a re-derivation, not a reproduction.
Groups: land plants = Viridiplantae minus the algal genera in ALGAE; the others are the
pgls_clades.tsv labels.

Usage:  python3 arrival/arrival_vs_genome_size.py      (defaults read data/ and write results/arrival/arrival_vs_genome_size.csv)
"""
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]               # repository root
DATA = ROOT / "data"; FIG = ROOT / "figures"; OUT = ROOT / "results" / "arrival"
OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
import argparse, os
import numpy as np, pandas as pd
from scipy import stats

ALGAE = ["Ostreococcus", "Bathycoccus", "Micromonas", "Chlamydomonas", "Chlorella", "Coccomyxa",
         "Monoraphidium", "Cyanidioschyzon", "Chondrus", "Volvox", "Dunaliella", "Auxenochlorella",
         "Chlorokybus", "Klebsormidium", "Mesostigma", "Raphidocelis", "Tetradesmus", "Gonium",
         "Scenedesmus", "Picochlorum", "Botryococcus", "Haematococcus"]
SCALING = ["Fish", "Fungi", "Insecta"]
ap = argparse.ArgumentParser()
ap.add_argument("--master", default=str(DATA / "derived" / "arrival_master.tsv"))
ap.add_argument("--stats", default=str(DATA / "raw" / "TE_diversity_stats.tsv"))
ap.add_argument("--clades", default=str(DATA / "derived" / "pgls_clades.tsv"))
ap.add_argument("--out", default=str(OUT))
a = ap.parse_args()

M = pd.read_csv(a.master, sep="\t")
q = pd.read_csv(a.clades, sep="\t")[["species", "clade"]].drop_duplicates("species")
asm = pd.read_csv(a.stats, sep="\t")[["species", "assembly_length"]].drop_duplicates("species")
d = M.merge(q, on="species").merge(asm, on="species", how="left")
alga = d.species.apply(lambda s: any(str(s).startswith(x) for x in ALGAE))
d["grp"] = np.where((d.clade == "Viridiplantae") & ~alga, "Land plants", d.clade)

lines, rows = [], []
for ver, sfx in [("original", "_legacy"), ("corrected", "")]:
    d["frac"] = d[f"n_arr_t5{sfx}"] / d[f"S{sfx}"]
    sc, pl = d[d.grp.isin(SCALING)], d[d.grp == "Land plants"]
    u = stats.mannwhitneyu(pl.frac, sc.frac, alternative="less")
    lines.append(f"{ver:9s} arrival fraction: land plants {pl.frac.median():.3f} (n={len(pl)}) vs "
                 f"fish+fungi+insects {sc.frac.median():.3f} (n={len(sc)}); one-sided Mann-Whitney P = {u.pvalue:.2g}")
    for g in ["Fish", "Fungi", "Insecta", "Land plants", "Mammalia"]:
        s = d[(d.grp == g) & d.assembly_length.notna()]
        r, p = stats.spearmanr(s[f"n_arr_t5{sfx}"], s.assembly_length)
        rows.append(dict(version=ver, group=g, n=len(s), spearman_arrivals_vs_genome_size=r, P=p,
                         median_arrival_fraction=(s[f"n_arr_t5{sfx}"] / s[f"S{sfx}"]).median()))
res = pd.DataFrame(rows)
res.round(4).to_csv(os.path.join(a.out, "arrival_vs_genome_size.csv"), index=False)
print("\n".join(lines)); print(); print(res.round(3).to_string(index=False))
