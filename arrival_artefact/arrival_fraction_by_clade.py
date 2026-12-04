#!/usr/bin/env python3
"""Arrival fraction (n_arr / S, t = 5%) by major clade: median, range, share of genomes with zero arrivals.
Usage: python3 arrival_fraction_by_clade.py --master arrival/arrival_master.tsv \
         --clades phylogenetic_correction/pgls_clades.tsv --out arrival_artefact/results"""
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]               # repository root
DATA = ROOT / "data"; FIG = ROOT / "figures"; OUT = ROOT / "results" / "arrival_artefact"
OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
import argparse, os
import pandas as pd
ap = argparse.ArgumentParser()
ap.add_argument("--master", default=str(DATA / "derived" / "arrival_master.tsv"))
ap.add_argument("--clades", default=str(DATA / "derived" / "pgls_clades.tsv"))
ap.add_argument("--out", default=str(OUT))
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
M = pd.read_csv(a.master, sep="\t")
q = pd.read_csv(a.clades, sep="\t")[["species", "clade"]].drop_duplicates("species")
d = M.merge(q, on="species", how="inner").dropna(subset=["clade"])
print(f"genomes with a clade label: {len(d)} of {len(M)}")
d["frac_corrected"] = d.n_arr_t5 / d.S
d["frac_original"] = d.n_arr_t5_legacy / d.S_legacy
g = d.groupby("clade").agg(n=("frac_corrected", "size"),
        median=("frac_corrected", "median"), min=("frac_corrected", "min"), max=("frac_corrected", "max"),
        median_original=("frac_original", "median"), min_original=("frac_original", "min"), max_original=("frac_original", "max"),
        share_zero_arrivals=("n_arr_t5", lambda v: (v == 0).mean())).sort_values("median", ascending=False)
g.round(4).to_csv(f"{a.out}/arrival_fraction_by_clade.csv")
print(g.round(3).to_string())
