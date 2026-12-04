#!/usr/bin/env python3
"""
Rebuild the arrival-analysis inputs so that subfamilies with no BLAST hits are kept.

Problem: subfamily_blast_results.tsv.gz omits subfamilies with zero BLAST hits (they are
~59% of subfamilies; 163 of 589 in D. melanogaster, all >=6 copies). Because
n_arr, n_exp, S, Gini and J were all computed from that table, the isolated (orphan)
subfamilies, which are the arrival candidates, were dropped from both numerator and
denominator, and S differed from the S used in the Gini/N analysis.

A second defect: ~1,100 lines of the Kimura table have two records fused together; a
lenient parse skips them, silently dropping ~2,200 subfamily rows (1-2 per affected genome).
This script repairs those lines.

A third: negative Kimura divergences (432 subfamilies, artefacts) are set to missing in the corrected inputs.

Fix: take the full list of named subfamilies with copy numbers from
genome_size_vs_richness/TE_subfamily_counts_by_species.tsv.gz (>=6 copies), mark every
subfamily absent from the BLAST table as orphan (zero hits), take divergence from the
Kimura table, and recompute everything.

Usage:  python3 arrival/build_arrival_inputs.py      (reads data/, writes data/derived/{subfamily_table.tsv.gz, arrival_master.tsv} and results/arrival/)
Outputs: pgls_arrival2_input.tsv, arr_thr{3..7}.tsv  (drop-in replacements, same columns
         as before; pgls_arrival2_input.tsv has extra trailing columns),
         arrival_master.tsv (all quantities, new and legacy), subfamily_table.tsv.gz (per-subfamily table
         for all downstream analyses), build_report.txt
"""
import argparse, gzip, io, os, re
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]               # repository root
DATA = ROOT / "data"; OUT = ROOT / "results" / "arrival"
import numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--derived", default=str(DATA / "derived"), help="where subfamily_table.tsv.gz and arrival_master.tsv are written")
ap.add_argument("--out", default=str(OUT), help="where the arrival inputs (arr_thr*.tsv, pgls_arrival2_input.tsv, report) are written")
a = ap.parse_args()
DER, OUT = a.derived, a.out
os.makedirs(DER, exist_ok=True)
os.makedirs(OUT, exist_ok=True)
T = [3, 4, 5, 6, 7]
log = []
def say(s): print(s); log.append(s)

# ---------------------------------------------------------------- load
cnt = pd.read_csv(str(DATA / "raw" / "TE_subfamily_counts_by_species.tsv.gz"), sep="\t")
cnt = cnt.dropna(subset=["subfamilies", "subfamily_counts"])
rows = []
for sp, names, counts in zip(cnt.species, cnt.subfamilies, cnt.subfamily_counts):
    n, c = names.split(","), counts.split(",")
    assert len(n) == len(c), sp
    rows.append(pd.DataFrame({"species": sp, "sub": n, "count": np.array(c, float)}))
L = pd.concat(rows, ignore_index=True)
assert not L.duplicated(["species", "sub"]).any()
species = set(L.species)

bl = pd.read_csv(str(DATA / "raw" / "subfamily_blast_results.tsv.gz"), sep="\t")
bl["sub"] = bl.subfamily.str.split("#").str[0]
bl = bl[["species", "sub", "orphan", "count"]].rename(columns={"count": "count_blast"})
assert not bl.duplicated(["species", "sub"]).any()

# Kimura table: ~1,000 rows are fused onto the previous line; split them back apart
txt = gzip.open(str(DATA / "raw" / "kimura_subfam_summaries.tsv.gz"), "rt").read()
pat = re.compile(r"(?<=\d)(?=[A-Z][a-z]+_[^\t\n]+\t)")   # digit directly followed by 'Genus_species<TAB>' marks a fused line
km = pd.read_csv(io.StringIO(pat.sub("\n", txt)), sep="\t", dtype=str)
km["K"] = pd.to_numeric(km.Mean_Kimura, errors="coerce")
km = km.rename(columns={"subfam": "sub"})[["species", "sub", "Class/fam", "K"]].drop_duplicates(["species", "sub"])

# what a default lenient read of the Kimura table keeps: fused lines are SKIPPED (2 rows each)
kl = pd.read_csv(str(DATA / "raw" / "kimura_subfam_summaries.tsv.gz"), sep="\t", on_bad_lines="skip", dtype=str)
kl["K_lenient"] = pd.to_numeric(kl.Mean_Kimura, errors="coerce")
kl = kl.rename(columns={"subfam": "sub"})[["species", "sub", "K_lenient"]].drop_duplicates(["species", "sub"])
say(f"Kimura rows: repaired parse {len(km)}, lenient parse {len(kl)} -> {len(km)-len(kl)} rows silently lost to fused lines")

L = L.merge(bl, on=["species", "sub"], how="left").merge(km, on=["species", "sub"], how="left") \
     .merge(kl, on=["species", "sub"], how="left")
L["in_blast"] = L.orphan.notna()
chk = L[L.in_blast]
say(f"genomes in counts table: {L.species.nunique()}; subfamilies: {len(L)}; in BLAST table: {L.in_blast.sum()} "
    f"({100*L.in_blast.mean():.1f}%); copy numbers agree where both exist: {(chk['count']==chk.count_blast).mean():.4f}")
say(f"BLAST rows not found in counts table: {len(bl.merge(L[['species','sub']], on=['species','sub'], how='left', indicator=True).query('_merge==\"left_only\"'))}")
# Negative divergences (down to -4212) are artefacts of RepeatMasker/RepeatModeler. In the CORRECTED
# inputs they are set to missing, i.e. not counted as young. The reconstruction of the ORIGINAL inputs
# (K_lenient) deliberately keeps them, so the validation below still reproduces the original exactly.
n_neg = int((L.K < 0).sum()); n_neg_genomes = L[L.K < 0].species.nunique()
L["K"] = L.K.where(~(L.K < 0))
say(f"subfamilies with no Kimura divergence: {L.K.isna().sum()} (incl. {n_neg} negative values in {n_neg_genomes} genomes set to missing)")

def gini(x):
    x = np.sort(np.asarray(x, float)); n = len(x)
    return 2 * np.sum(np.arange(1, n + 1) * x) / (n * x.sum()) - (n + 1) / n
def pielou(x):
    x = np.asarray(x, float); p = x / x.sum()
    return -(p * np.log(p)).sum() / np.log(len(x)) if len(x) > 1 else np.nan

def summarise(d):
    o = {"S": len(d), "N": d["count"].sum(), "gini": gini(d["count"]), "J": pielou(d["count"])}
    for t in T:
        y = d.K < t                              # NaN divergence -> not young
        o[f"n_arr_t{t}"] = int(((d.orphan == 1) & y).sum())
        o[f"n_exp_t{t}"] = int(((d.orphan == 0) & y).sum())
    return pd.Series(o)

# ---------------------------------------------------------------- legacy reconstruction (validation)
leg = L[L.in_blast & L.K_lenient.notna()].copy()  # what the original pipeline analysed
leg["K"] = leg.K_lenient
legacy = leg.groupby("species").apply(summarise).add_suffix("_legacy")
old = pd.read_csv(str(DATA / "external" / "pgls_arrival2_input_original.tsv"), sep="\t").set_index("species")
v = old.join(legacy, how="left")
say("\nValidation: reconstructing the ORIGINAL inputs from the same tables")
say(f"  S        equal in {100*(v.S==v.S_legacy).mean():.1f}% of {len(v)} genomes")
say(f"  n_arr(5) equal in {100*(v.n_arr==v.n_arr_t5_legacy).mean():.1f}%;  n_exp(5) equal in {100*(v.n_exp==v.n_exp_t5_legacy).mean():.1f}%")
say(f"  Gini     equal (1e-6) in {100*np.isclose(v.gini,v.gini_legacy,atol=1e-6).mean():.1f}%;  J equal in {100*np.isclose(v.J,v.J_legacy,atol=1e-6).mean():.1f}%")

# ---------------------------------------------------------------- corrected inputs
L["orphan"] = L.orphan.fillna(1).astype(int)     # no BLAST hit -> isolated -> orphan
tab = L[["species", "sub", "Class/fam", "count", "orphan", "in_blast", "K"]].rename(columns={"Class/fam": "class_fam", "in_blast": "had_blast_hit"})
tab.to_csv(f"{DER}/subfamily_table.tsv.gz", sep="\t", index=False)   # one row per subfamily (>=6 copies); read by every downstream analysis
new = L.groupby("species").apply(summarise)
new["n_zero_hit_added"] = L[~L.in_blast].groupby("species").size().reindex(new.index, fill_value=0)
new["n_zero_hit_young_t5"] = L[(~L.in_blast) & (L.K < 5)].groupby("species").size().reindex(new.index, fill_value=0)
M = old[["tree_tip", "binomial"]].join(new, how="inner").join(legacy, how="left")
M["logS"] = np.log(M.S)
for t in T:
    M[f"l_arr_t{t}"] = np.log1p(M[f"n_arr_t{t}"]); M[f"l_exp_t{t}"] = np.log1p(M[f"n_exp_t{t}"])
M.reset_index().to_csv(f"{DER}/arrival_master.tsv", sep="\t", index=False)

d = M.reset_index()
main = d[["species", "tree_tip", "binomial", "J", "gini"]].copy()
main["l_arr"], main["l_exp"], main["logS"] = d.l_arr_t5, d.l_exp_t5, d.logS
main["n_arr"], main["n_exp"], main["S"] = d.n_arr_t5, d.n_exp_t5, d.S
main["n_zero_hit_added"] = d.n_zero_hit_added
main.to_csv(f"{OUT}/pgls_arrival2_input.tsv", sep="\t", index=False)
for t in T:
    o = d[["species", "tree_tip", "gini"]].copy()
    o["l_arr"], o["l_exp"], o["logS"] = d[f"l_arr_t{t}"], d[f"l_exp_t{t}"], d.logS
    o.to_csv(f"{OUT}/arr_thr{t}.tsv", sep="\t", index=False)

say(f"\nCorrected inputs written for {len(d)} genomes (same genomes as the original input)")
say(f"  median S: original {old.S.median():.0f} -> corrected {M.S.median():.0f}")
for t in T:
    say(f"  t={t}%: mean arrivals/genome  original {M[f'n_arr_t{t}_legacy'].mean():.1f} -> corrected {M[f'n_arr_t{t}'].mean():.1f}"
        f"   (genomes with >=1: {100*(M[f'n_arr_t{t}_legacy']>0).mean():.0f}% -> {100*(M[f'n_arr_t{t}']>0).mean():.0f}%)")
open(f"{OUT}/build_report.txt", "w").write("\n".join(log) + "\n")
