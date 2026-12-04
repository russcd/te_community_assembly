from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]               # repository root
DATA = ROOT / "data"; FIG = ROOT / "figures"; OUT = ROOT / "results" / "genome_size_vs_richness"
OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
#!/usr/bin/env python3
"""
Richness-size slope expected if the supply of families were constant (Fisher's alpha constant), compared with the observed slope.
For a log-series, S = alpha * ln(1 + N/alpha), so at fixed alpha  d ln S / d ln N = N*alpha / ((alpha + N) * S)  (evaluated at the
lineage's median N, S, alpha). Expected richness slope on genome size = that elasticity x the PGLS slope of active copies on genome size.
Inputs (working dir): all_species_active_richness.tsv, active_lC_pgls_results.csv, active_richness_pgls_results.csv
Output: expected_richness_slope.csv.   Usage: python3 expected_slope_constant_alpha.py
"""
import numpy as np, pandas as pd
d = pd.read_csv(OUT / "all_species_active_richness.tsv", sep="\t")
rs = pd.read_csv(OUT / "active_richness_pgls_results.csv"); rs = rs[(rs.size_var == "lA") & (rs.model == "clade")].set_index("grp")
rc = pd.read_csv(OUT / "active_lC_pgls_results.csv"); rc = rc[(rc.size_var == "lA") & (rc.model == "clade")].set_index("grp")
rows = []
for g in ["Fish", "Insecta", "Fungi", "Protists", "OtherInvertebrates", "Land plants"]:
    s = d[d.grp == g].dropna(subset=["alpha"]); N, S, a = s.N_active.median(), s.S_active.median(), s.alpha.median()
    eps = (N * a / (a + N)) / S; exp = eps * rc.loc[g, "slope"]; obs = rs.loc[g, "slope"]
    rows.append(dict(lineage=g, copies_slope=rc.loc[g, "slope"], elasticity=eps, expected_richness_slope=exp, observed_richness_slope=obs, ratio=obs / exp if exp > 0 else np.nan))
out = pd.DataFrame(rows).round(3); out.to_csv(OUT / "expected_richness_slope.csv", index=False); print(out.to_string(index=False))
