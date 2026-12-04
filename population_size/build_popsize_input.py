from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]               # repository root
DATA = ROOT / "data"; FIG = ROOT / "figures"; OUT = ROOT / "results" / "population_size"
OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
#!/usr/bin/env python3
"""
Rebuild popsize_dnds_input.tsv with TE columns computed from the full per-subfamily table.

dN/dS, clade and genome size cannot be recomputed here, so they are carried over from the
existing input file (species, clade, dnds, genome_size_bp). The TE columns are recomputed from
arrival/subfamily_table.tsv.gz (all subfamilies >=6 copies, zero-BLAST-hit subfamilies kept):
  te_total_copies   N = summed copy number
  te_richness       S = number of subfamilies
  n_recent_arrivals orphan subfamilies with mean Kimura divergence < 5%
  arrival_fraction  n_recent_arrivals / te_richness

Usage (repo root):
  python3 population_size/build_popsize_input.py      (defaults read data/ and write results/population_size/popsize_dnds_input.tsv)
"""
import argparse
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--table", default=str(DATA / "derived" / "subfamily_table.tsv.gz"))
ap.add_argument("--dnds", default=str(DATA / "external" / "popsize_dnds_source.tsv"))
ap.add_argument("--out", default=str(OUT / "popsize_dnds_input.tsv"))
ap.add_argument("--thr", type=float, default=5.0)
a = ap.parse_args()

t = pd.read_csv(a.table, sep="\t", usecols=["species", "count", "orphan", "K"])
te = t.groupby("species").apply(lambda d: pd.Series({
    "te_total_copies": d["count"].sum(), "te_richness": len(d),
    "n_recent_arrivals": int(((d.orphan == 1) & (d.K < a.thr)).sum())}))
te["arrival_fraction"] = te.n_recent_arrivals / te.te_richness

old = pd.read_csv(a.dnds, sep="\t")[["species", "clade", "dnds", "genome_size_bp"]]
new = old.merge(te.reset_index(), on="species", how="left")
missing = new[new.te_richness.isna()].species.tolist()
print(f"species in dN/dS file: {len(old)}; with subfamily data: {len(old) - len(missing)}; dropped: {missing}")
new = new.dropna(subset=["te_richness"])
new = new[["species", "clade", "dnds", "te_total_copies", "te_richness", "n_recent_arrivals",
           "arrival_fraction", "genome_size_bp"]]
new.to_csv(a.out, sep="\t", index=False)
print(f"wrote {a.out} ({len(new)} species)")
