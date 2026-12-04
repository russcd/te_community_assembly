from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]               # repository root
DATA = ROOT / "data"; FIG = ROOT / "figures"; OUT = ROOT / "results" / "genome_size_vs_richness"
OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
#!/usr/bin/env python3
"""
Per-genome table for active TE richness vs genome size across ALL species (for PGLS).
  S_active   subfamilies (>=6 copies) with mean Kimura divergence < 5% (negatives are missing)
  N_active   total copies in those active subfamilies
  alpha      Fisher's alpha of the active subfamilies (S = alpha ln(1 + N/alpha)); la = log10 alpha
  genome     assembly_length
  nonTE      assembly_length - TE bp (summed subfamily_length, all subfamilies)
  nonActive  assembly_length - active TE bp (bp of subfamilies with 0 <= Kimura < 5; Kimura table repaired)
Keeps genomes with S_active >= 1, TE bp < assembly length, and a tree tip (arrival_master.tsv).
Usage (defaults read data/ and write results/genome_size_vs_richness/): python3 genome_size_vs_richness/build_all_species_table.py
"""
import argparse, gzip, io, re
import numpy as np, pandas as pd
from scipy import optimize
ALGAE = ["Ostreococcus","Bathycoccus","Micromonas","Chlamydomonas","Chlorella","Coccomyxa","Monoraphidium","Cyanidioschyzon",
         "Chondrus","Volvox","Dunaliella","Auxenochlorella","Chlorokybus","Klebsormidium","Mesostigma","Raphidocelis",
         "Tetradesmus","Gonium","Scenedesmus","Picochlorum","Botryococcus","Haematococcus"]
def fisher_alpha(S, N):
    """Fisher's alpha: solve S = alpha * ln(1 + N / alpha); NaN if S < 2 or N <= S."""
    if S < 2 or N <= S: return np.nan
    try: return optimize.brentq(lambda a_: a_ * np.log(1 + N / a_) - S, 1e-6, 1e7)
    except Exception: return np.nan
ap = argparse.ArgumentParser()
for k, v in [("table", DATA/"derived"/"subfamily_table.tsv.gz"), ("counts", DATA/"raw"/"TE_subfamily_counts_by_species.tsv.gz"),
             ("stats", DATA/"raw"/"TE_diversity_stats.tsv"), ("clades", DATA/"derived"/"pgls_clades.tsv"),
             ("master", DATA/"derived"/"arrival_master.tsv"), ("kimura", DATA/"raw"/"kimura_subfam_summaries.tsv.gz"),
             ("out", OUT/"all_species_active_richness.tsv")]:
    ap.add_argument("--"+k, default=str(v))
a = ap.parse_args()
t = pd.read_csv(a.table, sep="\t", usecols=["species","count","K"])
ta = t[(t["count"] > 0) & (t.K < 5)]
act = ta.groupby("species").size().rename("S_active")
act_copies = ta.groupby("species")["count"].sum().rename("N_active")      # total copies in active subfamilies
c = pd.read_csv(a.counts, sep="\t", usecols=["species","subfamily_length"]).dropna()
te = c.set_index("species").subfamily_length.map(lambda s: sum(float(x) for x in s.split(","))).rename("te_bp")
asm = pd.read_csv(a.stats, sep="\t")[["species","assembly_length"]].drop_duplicates("species").set_index("species")
q = pd.read_csv(a.clades, sep="\t")[["species","clade"]].drop_duplicates("species").set_index("species")
m = pd.read_csv(a.master, sep="\t")[["species","tree_tip"]].drop_duplicates("species").set_index("species")
# active TE bp from the Kimura table (fused lines repaired); negative divergences are artefacts and excluded
txt = gzip.open(a.kimura, "rt").read()
k = pd.read_csv(io.StringIO(re.sub(r"(?<=\d)(?=[A-Z][a-z]+_[^\t\n]+\t)", "\n", txt)), sep="\t", dtype=str)
k["abs"] = pd.to_numeric(k.absLen, errors="coerce"); k["K"] = pd.to_numeric(k.Mean_Kimura, errors="coerce")
active_bp = k[(k.K >= 0) & (k.K < 5)].groupby("species")["abs"].sum().rename("active_bp")
d = pd.concat([act, act_copies, te, active_bp, asm, q, m], axis=1, join="inner")
d["active_bp"] = d.active_bp.fillna(0)
d = d.reset_index().rename(columns={"index": "species"})
n0 = len(d)
d = d[(d.te_bp < d.assembly_length) & (d.S_active >= 1)].copy()
alga = d.species.apply(lambda s: any(str(s).startswith(x) for x in ALGAE))
d["grp"] = np.where((d.clade == "Viridiplantae") & ~alga, "Land plants", d.clade)
d["nonTE"] = d.assembly_length - d.te_bp
d["nonActive"] = d.assembly_length - d.active_bp
d["alpha"] = [fisher_alpha(x, y) for x, y in zip(d.S_active, d.N_active)]
d["lS"] = np.log10(d.S_active); d["lC"] = np.log10(d.N_active); d["la"] = np.log10(d.alpha); d["lG"] = np.log10(d.assembly_length); d["lN"] = np.log10(d.nonTE); d["lA"] = np.log10(d.nonActive)
d.to_csv(a.out, sep="\t", index=False)
print(f"{n0} genomes with all fields -> {len(d)} kept (S_active>=1, TE bp < assembly)")
print(d.groupby("grp").agg(n=("lS","size"), G_range_orders=("lG", lambda v: v.max()-v.min())).round(2).sort_values("n",ascending=False).to_string())
