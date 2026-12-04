#!/usr/bin/env Rscript
# Offline consistency check of the shipped tree against the matching report and the genome list (no network needed).
# Confirms the rules build_otl_tree.R is built on: query set, tip-label rule, tip accounting, and Grafen branch lengths.
# Usage: Rscript phylogenetic_correction/check_otl_tree.R
suppressPackageStartupMessages(library(ape))
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]); root <- dirname(dirname(normalizePath(script_path)))
tr  <- read.tree(file.path(root, "data", "phylogeny", "otl_tree.nwk")); rep <- read.csv(file.path(root, "data", "phylogeny", "otl_matching_report.csv"), stringsAsFactors = FALSE)
species <- read.delim(file.path(root, "data", "raw", "TE_diversity_stats.tsv"), stringsAsFactors = FALSE)$species
chk <- function(label, ok, detail = "") cat(sprintf("%-4s %s %s\n", if (ok) "PASS" else "FAIL", label, detail))

bin <- vapply(strsplit(species, "_"), function(x) paste(x[1:2], collapse = " "), ""); epi <- vapply(strsplit(species, "_"), function(x) x[2], "")
q <- unique(tolower(bin[!epi %in% c("sp.", "x")]))                      # names with "sp." or "x" as the epithet were not queried
chk("report queries = unique lower-case binomials of the genome list (excluding \"sp.\" and \"x\" epithets)", setequal(q, rep$query), sprintf("(%d queries)", length(q)))
t0 <- tr; t0$edge.length <- NULL; g <- compute.brlen(t0, method = "Grafen")
chk("branch lengths are Grafen (power 1) on the shipped topology", identical(g$edge, tr$edge) && max(abs(g$edge.length - tr$edge.length)) < 1e-8,
    sprintf("(max difference %.1e; smallest edge %.10f = 1/%d)", max(abs(g$edge.length - tr$edge.length)), min(tr$edge.length), Ntip(tr) - 1))
chk("tree is ultrametric", is.ultrametric(tr, tol = 1e-6))
lab <- function(x) sub("\\)", "", gsub("\\(", "-", gsub(" ", "_", x)))
ok <- rep[!is.na(rep$ott_id) & rep$in_tree %in% TRUE, ]; ids <- unique(ok$ott_id)
expect <- unique(lab(ok$matched_name)); direct <- sum(expect %in% tr$tip.label)
bracket <- grepl("^\\[", expect); stripped <- sub("^\\[[^]]*\\]", "", expect[bracket])
chk("every in-tree match is a tip (label = name, spaces to underscores, '(' to '-', ')' dropped)", direct + sum(stripped %in% tr$tip.label) == length(expect),
    sprintf("(%d direct, %d bracketed-genus names appear without the genus)", direct, sum(stripped %in% tr$tip.label)))
extra <- setdiff(tr$tip.label, c(expect, stripped)); chk("tips beyond the matched ids are the 'mrcaott' tips the induced subtree adds", all(grepl("^mrcaott", extra)), sprintf("(%d tips: %s)", length(extra), paste(extra, collapse = ", ")))
chk("tip count = unique in-tree OTT ids + extra tips", Ntip(tr) == length(ids) + length(extra), sprintf("(%d = %d + %d)", Ntip(tr), length(ids), length(extra)))
