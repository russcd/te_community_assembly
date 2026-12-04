# Verification log

Everything below was run in this repository layout (Python 3.12, R 4.3.3; ape 5.7.1, caper 1.0.4, phytools 2.1.1; one CPU core).

## Numbers in the manuscript text versus the code
| Quantity (text) | Regenerated here | Script |
|---|---|---|
| Spearman rho, Gini vs total copies (0.81) | 0.808 | `analysis/process_counts.py` |
| Partial effect of abundance controlling richness (t = 38) | t = 37.7 | same |
| Rank-abundance slope vs N (rho = -0.71) | -0.709 | same |
| Genomes below the broken-stick null (75%); median diversity lost (24%) | 75%; 24% | same |
| Deficit vs log richness (t = -21) | t = -21.4 | same |
| PGLS beta_logN (0.108); lambda (0.92, 95% CI 0.89-0.95); n (1,042) | 0.1077; 0.924 (0.888-0.948); 1,042 | `phylogenetic_correction/fit_pgls.R` |
| Richness slope on genome size: fish 0.90, insects 0.91, fungi 0.97, protists 1.31, other invertebrates 0.79, land plants 0.00, all species 0.71 | identical to two decimals (full table in `results/genome_size_vs_richness/active_richness_pgls_results.csv`) | `genome_size_vs_richness/fit_active_richness_pgls.R` |
| Time-calibrated PGLS on the matched subset (dominance coefficient "nearly identical") | beta_logN = 0.1064 (SE 0.0052), lambda 0.897, n = 605; reproduces the originally saved fit (`timetree_pgls_fits.rds`) to every printed digit | `phylogenetic_correction/fit_timetree.R` |
| Bayesian phylogenetic mixed model | beta_logN = 0.1077, 95% CrI 0.0994-0.1158; phylogenetic signal 0.92 (0.89-0.95), matching the original log | `phylogenetic_correction/extract_brms_summary.R` (from the saved fit) |
| Within mammals, depth-matched: partial rho = 0.81, P < 1e-32 | partial rho = 0.814, P = 3e-33 (135 genomes; copy numbers span 6.9-fold, against 3.7e5-fold overall) | `analysis/sampling_depth_controls.py` (reconstructed) |
| Mammals rarefied to a common depth: "unchanged" | 0.814 unrarefied; 0.812 at 1.6 million copies; 0.807 at 100,000; 0.622 at 10,000; 0.241 at 3,000 (P = 0.005) | same |
| Mammal richness at equal copy number 0.14 (0.05-0.38) | 0.135 (0.048-0.38) | `genome_size_vs_richness/fit_lineage_offsets.R` |

Differences from earlier hard-coded values: the Bayesian point estimate was typed as 0.110 (a rounding of 0.11) and is 0.1077; the equal-branch PGLS regenerates as 0.1164 (lambda 0.992) against 0.1154 (lambda 0.983) in the original log, probably package-version or optimizer differences with lambda near 1, and it is no longer drawn in the figure; the genome-size partial correlation regenerates as +0.48 (old figure label +0.46); the other typed values (OLS 0.0702, PGLS 0.1077, partial -0.45) agree.

## Reconstructed tree and lineage code (offline verification)
- `check_otl_tree.R`: 6 of 6 checks pass on the shipped files: the report queries are exactly the unique lower-case binomials of the genome list (excluding "sp." and "x" epithets; 1,079); the shipped branch lengths are Grafen (power 1) lengths on the shipped topology (maximum difference 4.7e-11); the tree is ultrametric; every in-tree match is a tip; the three extra tips are the `mrcaott` tips; and 1,046 tips = 1,043 unique in-tree OTT ids + 3.
- `build_pgls_input.R`: rebuilds `data/derived/pgls_clades.tsv`; all 17 columns identical for all 1,047 genomes, including all 1,042 lineage labels (the five bracketed *Candida* names, whose genus is lost when the tree is read, are unplaced and unlabelled, which is why 1,042 of 1,047 genomes enter the fits). The reference species for the lineages were chosen to reproduce the shipped labels, so this reconstructs the scheme, not the original code.
- Not verified: the rotl network calls in `build_otl_tree.R` (it would need to reproduce the 1,046-tip tree).

## Reproducibility checks
- `bash run_all.sh fast` on a clean copy with `figures/` and the Python-script results deleted: exit status 0, 21 figure files regenerated, run twice. In the first environment 11 of 12 PNGs were pixel-identical to the committed ones (the lineage map differed in 18 of 4.2 million pixels). After the test sandbox was reset and the libraries reinstalled, all 29 regenerated result tables were still identical to the committed ones (max difference below 1e-9), and the figures showed the same content with small anti-aliasing and font-metric differences in some PNGs (e.g. different tight-bounding-box sizes), so the pixel-identity statement applies to the first environment only.
- `data/derived/subfamily_table.tsv.gz` and `arrival_master.tsv` regenerate byte-for-byte from `arrival/build_arrival_inputs.py`; the build also reproduces the original arrival inputs exactly (S, n_arr, n_exp, Gini, J equal in 1,003 of 1,003 genomes).
- `genome_size_vs_richness/` R fits (`lS lA`, `lC lA`, `lS lC`) and `fit_lineage_offsets.R lS lC` rerun from scratch: every slope, standard error, P-value, lambda and offset agrees with the committed results to within 5e-7.
- A separate full run in an earlier packaging of the same scripts (`run_all.sh`, about 20 minutes) gave the same results and pixel-identical Fig. 1.
- `arrival/fit_arrival_pgls.R` rerun: rerun from scratch (five cut-offs, 986 genomes on the tree); every coefficient, standard error, P-value and lambda agrees with the committed `results/arrival/arrival_pgls_results.csv` to within 8e-8.

## Not rerun, or not reproducible from this repository
- `arrival/fit_arrival_decomposition.R`: slow (about an hour on one core) and stale after the negative-Kimura fix; the script is included, no committed result.
- Refitting the Bayesian phylogenetic mixed model (`RUN_BRMS=1`): `brms` was not installable in the test environment; the stored posterior summary was extracted from the original fit instead.
- `analysis/sampling_depth_controls.py` is a reconstruction from the manuscript text (the original script was not available), so its numbers confirm the quoted partial rho but cannot confirm the original rarefaction depth.
- Not runnable here: the network steps of `phylogenetic_correction/build_otl_tree.R` (Open Tree of Life API; the script is a reconstruction and untested). The annotation pipeline behind `data/raw/` is outside the repository, the BLAST step is to be described by another contributor, and the dN/dS values come from another group's manuscript. The Bayesian fit object is not committed (about 120 MB).

## Discrepancies between text and analyses to resolve before submission
1. Genome counts: dominance statistics use 1,080 genomes, the PGLS fit 1,042, the richness analyses 928 (914 on the tree), against "1,097" in the text.
2. (Resolved) Robustness figure panel c now shows the four models the caption lists: OLS, PGLS, PGLS on the time-calibrated tree, and the Bayesian model.
3. Within-clade slopes (robustness panel b): all point estimates are positive, but the Herptiles interval includes zero.
4. The composition analysis reports an "RC" class; the text calls it Helitrons.
5. The sampling-depth statement ("unchanged when rarefied to a common depth") holds down to about 100,000 copies per genome; at 10,000 and 3,000 copies the partial correlation weakens (0.62, 0.24) though it stays positive.
6. `population_size/` includes an arrival-fraction test; the arrival proxy is not a reliable measure of transfer.
