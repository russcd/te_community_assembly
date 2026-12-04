# genome_size_vs_richness: active TE richness, copies and genome size (Figs. 1 and 2)
Run order (or `bash run_all.sh`):
1. `build_all_species_table.py` builds `results/genome_size_vs_richness/all_species_active_richness.tsv`, one row per genome: active richness (subfamilies with mean Kimura divergence 0-5% and at least 6 copies), active copies, genome size minus active TE bp, lineage, Fisher's alpha.
2. `fit_active_richness_pgls.R <cores> <response> <sizevars>`: PGLS (lambda by maximum likelihood) per lineage with at least 15 genomes, across all species, and across all species with lineage intercepts.
   - `1 lS lA` active subfamilies on genome size (Fig. 1a) -> `active_richness_pgls_results.csv`
   - `1 lC lA` active copies on genome size (Fig. 1b) -> `active_lC_pgls_results.csv`
   - `1 lS lC` active subfamilies on active copies (Fig. 1c) -> `active_lS_vs_lC_pgls_results.csv`
   - optional: `lS lA,lG,lN` (all genome-size definitions), `la lA` (Fisher's alpha on genome size).
3. `fit_lineage_offsets.R lS lC` richness of each lineage at the mean number of active copies, as a fold change from the average lineage, with 95% CIs (Fig. 2) -> `richness_given_copies_offsets.csv`. `fit_lineage_offsets.R la none` gives Fisher's alpha by lineage.
4. `plot_active_richness_clades.py` draws Fig. 1 (`..._combined`), Fig. 2 (`..._map`) and the per-lineage supplement (`active_richness_clades`).
5. `expected_slope_constant_alpha.py` the richness-size slope expected if Fisher's alpha were constant, against the observed slope (`results/.../expected_richness_slope.csv`).

`earlier_ols_analysis/` holds the earlier per-clade OLS version of this analysis (superseded; kept for completeness).
Lines in the figures use each fit's slope drawn through the group's centroid (the results store slopes, not intercepts). Intervals are slope +/- 1.96 SE; P-values are the `caper::pgls` t-tests.
Software: R 4.3.3 (ape 5.7.1, caper 1.0.4), Python 3.12.
