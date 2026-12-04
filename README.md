# te_community_assembly

Code, data and figures for *Transposable element communities assemble by ecological rules across eukaryotic genomes*:
each genome is treated as a habitat patch for TE families (a metacommunity), and two predictions are tested across
eukaryotic genomes: (1) expansion concentrates activity in a few families as abundance rises, and (2) because a genome is a
habitat that grows with its residents, active richness rises with genome size, with lineages differing in how many families they hold at a given abundance.

## Where each result comes from
| Paper section | Folder | Main scripts | Figures (`figures/`) |
|---|---|---|---|
| Conceptual schematic | `concept/` | `plot_conceptual_muller.py` | `conceptual_muller` |
| Community size predicts community structure (dominance, broken-stick null) | `analysis/` | `process_counts.py`, `plot_prediction.py`, `plot_supplement_genome_size.py` | `TE_prediction1_counts`, `SuppFig_genomesize` |
| Robustness to phylogeny and sampling depth | `phylogenetic_correction/`, `analysis/` | `fit_pgls.R`, `fit_timetree.R`, `plot_phylo.py`; `sampling_depth_controls.py` | `phylo_stacked` |
| Robustness to element class | `composition/` | `within_superfamily.py` | `within_superfamily` |
| Genomes are islands that grow (active richness, copies, lineage differences) | `genome_size_vs_richness/` | `build_all_species_table.py`, `fit_active_richness_pgls.R`, `fit_lineage_offsets.R`, `plot_active_richness_clades.py` | `active_richness_clades_combined` (Fig. 1), `active_richness_clades_map` (Fig. 2), `active_richness_clades` (supplement) |
| Host population size (Discussion) | `population_size/` | `build_popsize_input.py`, `popsize_dnds_analysis.py` | `dnds_arrival` |
| Arrival proxy (**exploratory, not used in the paper's claims**) | `arrival/`, `arrival_artefact/` | see their READMEs | `arrival_result` |

`data/` holds every input (see `data/README.md`), `results/` the tables each script writes, and `figures/` the figures (PNG and PDF).
Precomputed outputs are committed, so the figures can be redrawn without rerunning the slow phylogenetic fits.

## Quick start
```bash
pip install -r environment/requirements.txt          # Python: pandas numpy scipy matplotlib statsmodels tabulate
Rscript environment/install_R_packages.R             # R: ape nlme caper phytools (brms optional)
bash run_all.sh fast                                 # minutes: everything except the slow R model fits; redraws the figures
bash run_all.sh full                                 # hours: also reruns every PGLS fit (CORES=8 bash run_all.sh full to parallelize)
```
Run scripts from anywhere; every script resolves paths from the repository root.

## Key definitions
- **Active subfamily:** mean Kimura divergence of 0 to 5% and at least 6 copies; negative divergences (RepeatMasker/RepeatModeler artefacts) are treated as missing.
- **Genome size** in the richness analysis is assembly length minus the base pairs of the active elements.
- **PGLS:** phylogenetic generalized least squares (`caper::pgls`) with Pagel's lambda by maximum likelihood on the Open Tree of Life tree.

## Not in this repository (cited in the manuscript text, so the claims are not reproducible from here)
- The annotation pipeline that produced `data/raw/` (RepeatModeler/RepeatMasker output summaries). The BLAST step behind `subfamily_blast_results.tsv.gz` is to be described by another contributor, and the dN/dS values in `population_size/` come from another group's published manuscript, to be cited (they are inputs, not analyses of this repository).
- The Bayesian model fit object (`brms_fit.rds`, about 120 MB, above GitHub's file limit): its posterior summary is stored in `data/external/bayesian_phylo_mm_estimate.csv` and can be recomputed from the fit with `phylogenetic_correction/extract_brms_summary.R`. The model code is in `fit_pgls.R` (opt-in, `RUN_BRMS=1`).

## Reconstructed code
`phylogenetic_correction/build_otl_tree.R` (tree and matching report from the Open Tree of Life) and `phylogenetic_correction/build_pgls_input.R` (the per-genome table with tree tips and the 11 lineage labels) were rebuilt because the originals were lost. `build_pgls_input.R` reproduces every column of `data/derived/pgls_clades.tsv` and all 1,042 lineage labels; `check_otl_tree.R` confirms the shipped tree matches the build rules (Grafen branch lengths to 5e-11, tip accounting, query set). The network steps of `build_otl_tree.R` need the Open Tree of Life API and were **not run** where they were written, so they are untested.

## Things to reconcile between the text and the analyses
- Genome counts: dominance statistics use 1,080 genomes (at least two subfamilies), the PGLS robustness fit 1,042 (placed on the tree), the richness analyses 928 (914 on the tree), against "1,097" in the text.
- The sampling-depth controls (`analysis/sampling_depth_controls.py`) are a reconstruction from the text, not the original script. The association is unchanged when mammals are rarefied to 100,000 copies or more (partial rho 0.81 against 0.81 unrarefied) but weakens at 10,000 copies (0.62) and 3,000 copies (0.24, still P = 0.005), so "unchanged when rarefied" holds only for moderate thinning.
- `composition/` reports five classes (LTR, LINE, DNA, SINE, RC); the text says "Helitrons", which are the RC class.
- `population_size/` includes an arrival-fraction test; the arrival proxy is not a reliable measure of transfer (see `arrival/README.md`), so the "no signature within lineages" statement should rest on the copy-number and richness tests.

See `VERIFICATION.md` for exactly what was rerun in this layout and how the output compares with the numbers in the text.
