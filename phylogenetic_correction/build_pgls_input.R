#!/usr/bin/env Rscript
# Rebuild data/derived/pgls_clades.tsv (the per-genome table used by every phylogenetic fit) and compare it with the shipped file.
# RECONSTRUCTED: the original code was lost; the rules below reproduce the shipped table (all columns, all 1,047 rows, and all 1,042 lineage labels).
#   - statistics (S, N, gini, ...) come from analysis/process_counts.py (results/analysis/p1_counts.tsv)
#   - binomial = first two underscore tokens; query = lower-case binomial; genomes whose match is in the tree (report in_tree = TRUE) are kept
#   - tree_tip = matched name, spaces -> underscores, "(" -> "-", ")" dropped;  tipc = tree_tip without the "_-species_in_..." disambiguator
#   - logGiniodds = log(gini / (1 - gini))
#   - lineage (clade): tips are assigned by the most recent common ancestor of two reference genomes per lineage on the Open Tree of Life tree,
#     applied in the order below so that narrower lineages overwrite broader ones; tips not covered stay "Protists"; genomes whose tip is not
#     in the tree (five bracketed Candida names) get NA. The reference genomes were chosen to reproduce the shipped labels, so this is a
#     reconstruction of the scheme, not the original code. Several labels are deliberately tree-defined, not taxonomic: "Insecta" is Hexapoda
#     (it includes the springtail Folsomia), "Nematoda" is the clade that contains the priapulid Priapulus on this tree, "Fish" is all
#     non-tetrapod vertebrates (including lamprey and coelacanth), "Fungi" includes microsporidia and Thecamonas, "OtherInvertebrates" includes
#     the unicellular holozoans (Capsaspora, Salpingoeca, Sphaeroforma), and "Viridiplantae" is green plus red algae.
# Usage: Rscript phylogenetic_correction/build_pgls_input.R      Output: results/phylogenetic_correction/pgls_clades_rebuilt.tsv (+ comparison printed)
suppressPackageStartupMessages(library(ape))
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]); root <- dirname(dirname(normalizePath(script_path)))
out_dir <- file.path(root, "results", "phylogenetic_correction"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
p1  <- read.delim(file.path(root, "results", "analysis", "p1_counts.tsv"), stringsAsFactors = FALSE)
rep <- read.csv(file.path(root, "data", "phylogeny", "otl_matching_report.csv"), stringsAsFactors = FALSE)
tr  <- read.tree(file.path(root, "data", "phylogeny", "otl_tree.nwk"))

p1$binomial <- vapply(strsplit(p1$species, "_"), function(x) paste(x[1:2], collapse = " "), "")
p1$query <- tolower(p1$binomial)
d <- merge(p1, rep, by = "query", all.x = TRUE, sort = FALSE)
d <- d[d$in_tree %in% TRUE, ]
lab <- function(x) sub("\\)", "", gsub("\\(", "-", gsub(" ", "_", x)))
d$tree_tip <- lab(d$matched_name)
d$tipc <- sub("_-species_in_.*$", "", d$tree_tip)
d$logGiniodds <- log(d$gini / (1 - d$gini))

refs <- list(                                   # ordered: later lineages overwrite earlier ones
  Viridiplantae      = list(c("Papaver_somniferum", "Chlamydomonas_reinhardtii"), c("Cyanidioschyzon_merolae_strain_10D", "Chondrus_crispus")),
  Fungi              = list(c("Thecamonas_trahens_ATCC_50062", "Tuber_melanosporum")),
  OtherInvertebrates = list(c("Capsaspora_owczarzaki_ATCC_30864", "Salpingoeca_rosetta")),
  Fish               = list(c("Petromyzon_marinus", "Gadus_morhua")),
  Herptiles          = list(c("Geotrypetes_seraphini", "Alligator_sinensis")),
  OtherArthropoda    = list(c("Penaeus_vannamei", "Varroa_jacobsoni")),
  Nematoda           = list(c("Necator_americanus", "Priapulus_caudatus")),
  Insecta            = list(c("Cryptotermes_secundus", "Folsomia_candida")),
  Aves               = list(c("Struthio_camelus_australis", "Tauraco_erythrolophus")),
  Mammalia           = list(c("Ornithorhynchus_anatinus", "Phascolarctos_cinereus")))
tip_of <- setNames(d$tree_tip, d$species)
lin <- setNames(rep("Protists", Ntip(tr)), tr$tip.label)
for (nm in names(refs)) for (pair in refs[[nm]]) {
  t <- tip_of[pair]; stopifnot(!anyNA(t), all(t %in% tr$tip.label))
  lin[extract.clade(tr, getMRCA(tr, t))$tip.label] <- nm
}
d$clade <- unname(lin[d$tree_tip])

cols <- c("species", "tree_tip", "binomial", "S", "N", "gini", "dom1", "H", "J", "effN", "asm", "logN", "logS", "dH_raw", "logGiniodds", "tipc", "clade")
new <- d[order(d$species), cols]; rownames(new) <- NULL
write.table(new, file.path(out_dir, "pgls_clades_rebuilt.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

old <- read.delim(file.path(root, "data", "derived", "pgls_clades.tsv"), stringsAsFactors = FALSE); old <- old[order(old$species), cols]; rownames(old) <- NULL
cat("rows: rebuilt", nrow(new), " shipped", nrow(old), " | same genomes:", setequal(new$species, old$species), "\n")
for (cn in cols) {
  a <- old[[cn]]; b <- new[[cn]][match(old$species, new$species)]
  if (!is.numeric(a)) { a <- as.character(a); b <- as.character(b); a[a %in% ""] <- NA; b[b %in% ""] <- NA }   # the shipped file stores a missing label as an empty string
  same <- if (is.numeric(a)) isTRUE(all.equal(a, b, tolerance = 1e-9)) else identical(a, b)
  cat(sprintf("  %-12s %s\n", cn, if (same) "identical" else sprintf("DIFFERS in %d rows", sum(a != b | xor(is.na(a), is.na(b)), na.rm = TRUE))))
}
