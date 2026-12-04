#!/usr/bin/env Rscript
# Build the Open Tree of Life phylogeny used for all PGLS fits.  RECONSTRUCTED: the original script was lost; this reproduces what the shipped
# files show. Needs internet access to the Open Tree of Life API and the `rotl` package. The network steps (1-3) could not be run where this
# script was written, so they are untested; the offline steps and the shipped outputs are checked by check_otl_tree.R.
#
#   1. binomial = first two underscore-separated tokens of each genome name; names whose second token is not a species epithet
#      ("sp.", or "x" for hybrids; five genomes) are dropped; query = lower-case binomial (1,079 unique queries)
#   2. rotl::tnrs_match_names(queries) -> matched OTT id; rotl::is_in_tree() flags ids present in the synthetic tree
#      -> data/phylogeny/otl_matching_report.csv  (query, matched_name, ott_id, approx_match, flags, in_tree)
#   3. rotl::tol_induced_subtree(unique in-tree ids, label_format = "name") -> topology with `mrcaott...` node labels
#   4. Grafen branch lengths: ape::compute.brlen(tree, method = "Grafen")   (shipped edge lengths are reproduced to 5e-11)
#   5. ape::write.tree -> data/phylogeny/otl_tree.nwk
# Tip labels are the matched name with spaces turned into underscores; "(species in kingdom X)" disambiguators appear as "_-species_in_kingdom_X"
# and a bracketed genus such as "[Candida] auris" loses it when the tree is read (Newick treats [...] as a comment).
# Usage: Rscript phylogenetic_correction/build_otl_tree.R [output_dir]    (default: results/phylogenetic_correction/rebuilt_tree; the shipped
# files in data/phylogeny/ are not overwritten)
suppressPackageStartupMessages({library(ape); library(rotl)})
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(normalizePath(script_path)))
a_ <- commandArgs(TRUE); out_dir <- if (length(a_) >= 1) a_[1] else file.path(root, "results", "phylogenetic_correction", "rebuilt_tree")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

species  <- read.delim(file.path(root, "data", "raw", "TE_diversity_stats.tsv"), stringsAsFactors = FALSE)$species
binomial <- vapply(strsplit(species, "_"), function(x) paste(x[1:2], collapse = " "), "")
epithet  <- vapply(strsplit(species, "_"), function(x) x[2], "")
queries  <- unique(tolower(binomial[!epithet %in% c("sp.", "x")]))
cat("genomes:", length(species), " unique queries:", length(queries), "\n")

m <- tnrs_match_names(queries, do_approximate_matching = TRUE)
ok <- !is.na(m$ott_id)
in_tree <- rep(NA, nrow(m)); in_tree[ok] <- is_in_tree(m$ott_id[ok])
report <- data.frame(query = m$search_string, matched_name = m$unique_name, ott_id = m$ott_id, approx_match = m$approximate_match,
                     flags = m$flags, in_tree = in_tree, stringsAsFactors = FALSE)
write.csv(report, file.path(out_dir, "otl_matching_report.csv"), row.names = FALSE)

ids <- unique(report$ott_id[report$in_tree %in% TRUE])
tr  <- tol_induced_subtree(ott_ids = ids, label_format = "name")
tr  <- compute.brlen(tr, method = "Grafen")
write.tree(tr, file.path(out_dir, "otl_tree.nwk"))
cat("unique in-tree OTT ids:", length(ids), " tips in induced subtree:", Ntip(tr), "(the shipped tree has 1,046)\n")
