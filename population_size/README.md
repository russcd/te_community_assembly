# population_size: does a host population-size proxy (dN/dS) explain TE community structure?
1. `build_popsize_input.py` recomputes the TE columns (copies, richness, arrival counts) from `data/derived/subfamily_table.tsv.gz` and joins them to the dN/dS and genome size in `data/external/popsize_dnds_source.tsv` (dN/dS comes from another group's published manuscript, to be cited, and is not recomputed here). Writes `results/population_size/popsize_dnds_input.tsv`.
2. `popsize_dnds_analysis.py` relates dN/dS to TE copies, richness and arrival fraction across species and within clades, and draws `figures/dnds_arrival`.

Within-clade correlations are null except a nominal Fish arrival-fraction correlation (rho about 0.36, P about 0.02, uncorrected for the eight within-clade tests). The arrival fraction is not a reliable measure of transfer (see `arrival/README.md`).
Run: `python3 population_size/build_popsize_input.py && python3 population_size/popsize_dnds_analysis.py` (log in `results/population_size_dnds_analysis.log`).
