#!/usr/bin/env bash
# Reproduce the analyses and figures.
#   bash run_all.sh fast    Python analyses, regenerated derived tables, and all figures drawn from the committed R results (minutes)
#   bash run_all.sh full    as above, but first rerun every R model fit (PGLS, about 1-2 h on one core; CORES=8 bash run_all.sh full)
set -euo pipefail
MODE=${1:-fast}; CORES=${CORES:-4}
cd "$(cd "$(dirname "$0")" && pwd)"; mkdir -p results figures

echo "== derived tables (identical to data/derived) and dominance statistics"
python3 arrival/build_arrival_inputs.py            > results/arrival_build.log
python3 analysis/process_counts.py                 | tee results/analysis_process_counts.log
python3 analysis/sampling_depth_controls.py        | tee results/analysis_sampling_depth_controls.log
python3 composition/within_superfamily.py          | tee results/composition_within_superfamily.log
python3 population_size/build_popsize_input.py
python3 population_size/popsize_dnds_analysis.py   | tee results/population_size_dnds_analysis.log
python3 genome_size_vs_richness/build_all_species_table.py

if [ "$MODE" = "full" ]; then
  echo "== R model fits (slow)"
  Rscript phylogenetic_correction/fit_pgls.R                              # add RUN_BRMS=1 for the Bayesian model
  Rscript phylogenetic_correction/fit_timetree.R
  Rscript phylogenetic_correction/check_otl_tree.R                         # offline checks of the shipped tree
  Rscript phylogenetic_correction/build_pgls_input.R                       # rebuilds data/derived/pgls_clades.tsv and compares
  Rscript genome_size_vs_richness/fit_active_richness_pgls.R "$CORES" lS lA
  Rscript genome_size_vs_richness/fit_active_richness_pgls.R "$CORES" lC lA
  Rscript genome_size_vs_richness/fit_active_richness_pgls.R "$CORES" lS lC
  Rscript genome_size_vs_richness/fit_lineage_offsets.R lS lC
  Rscript arrival/fit_arrival_pgls.R "$CORES"
fi

echo "== secondary analyses"
python3 genome_size_vs_richness/expected_slope_constant_alpha.py > /dev/null
python3 genome_size_vs_richness/earlier_ols_analysis/island_nonTE_analysis.py > /dev/null
python3 genome_size_vs_richness/earlier_ols_analysis/island_genomesize_analysis.py > /dev/null
python3 arrival_artefact/arrival_richness_check.py > /dev/null
python3 arrival_artefact/arrival_fraction_by_clade.py > /dev/null
python3 arrival/arrival_vs_genome_size.py > /dev/null

echo "== figures"
python3 concept/plot_conceptual_muller.py
python3 analysis/plot_prediction.py
python3 analysis/plot_supplement_genome_size.py
python3 phylogenetic_correction/plot_phylo.py
python3 genome_size_vs_richness/plot_active_richness_clades.py
python3 arrival/plot_arrival_result.py
echo "done; figures are in figures/"
