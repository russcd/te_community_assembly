#!/usr/bin/env Rscript
# Active TE richness vs genome size across ALL species, with phylogenetic correction (lambda-ML PGLS).
#   global        log10 S_active ~ log10 size
#   global_clade  log10 S_active ~ clade + log10 size     (common within-clade exponent)
#   per-clade     log10 S_active ~ log10 size, each clade with >= 15 genomes (OLS shown for comparison)
# size = assembly minus active TE bp (lA, headline), total assembly length (lG), or assembly minus all TE bp (lN).
# Inputs: results/genome_size_vs_richness/all_species_active_richness.tsv (build_all_species_table.py) and data/phylogeny/otl_tree.nwk (paths resolved from the repository root)
# Output: active_richness_pgls_results.csv (or active_<resp>_pgls_results.csv for another response).
# Usage: Rscript fit_active_richness_pgls.R [cores=4] [response=lS] [sizevars=lA,lG,lN]
#   sizevars may also be lC (log10 active copies): `Rscript fit_active_richness_pgls.R 1 lS lC` gives richness given copies
#   response lS = log10 active subfamilies (default); lC = log10 total copies in active subfamilies
suppressPackageStartupMessages({library(ape); library(caper); library(parallel)})
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(normalizePath(script_path)))                     # repository root
data_dir <- file.path(root, "data"); out_dir <- file.path(root, "results", "genome_size_vs_richness")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE); setwd(out_dir)   # inputs/outputs live in results/genome_size_vs_richness
a_ <- commandArgs(TRUE)
cores <- if (length(a_) >= 1) as.integer(a_[1]) else 4
resp <- if (length(a_) >= 2) a_[2] else "lS"
sizevars <- if (length(a_) >= 3) strsplit(a_[3], ",")[[1]] else c("lA", "lG", "lN")
clean <- function(x){ x <- sub("_-species_in_.*$", "", x); x <- gsub("\\[|\\]", "", x); trimws(gsub("_", " ", x)) }
d <- read.delim("all_species_active_richness.tsv", stringsAsFactors = FALSE)
d <- d[!is.na(d[[resp]]) & is.finite(d[[resp]]), ]            # e.g. Fisher's alpha is undefined for some genomes
tr0 <- read.tree(file.path(data_dir, "phylogeny", "otl_tree.nwk")); tr0$tip.label <- clean(tr0$tip.label)
d$tip <- clean(d$tree_tip); d <- d[!duplicated(d$tip), ]
common <- intersect(d$tip, tr0$tip.label); d <- d[d$tip %in% common, ]; rownames(d) <- d$tip
cat("genomes matched to tree:", nrow(d), "\n")
write.csv(data.frame(species = d$species), "tree_matched_species.csv", row.names = FALSE)   # genomes placed on the tree (used by the plot script)
prep <- function(dd) {
  tr <- drop.tip(tr0, setdiff(tr0$tip.label, dd$tip)); tr$node.label <- NULL; tr <- multi2di(tr)
  tr$edge.length[tr$edge.length <= 0] <- 1e-8; tr <- reorder(tr, "cladewise")
  dd <- dd[tr$tip.label, ]; dd$grp <- factor(dd$grp)
  comparative.data(tr, dd[, unique(c("tip", resp, "lG", "lN", "lA", "lC", "grp"))], names.col = "tip", vcv = TRUE)
}
fitpgls <- function(f, cd) {
  m <- tryCatch(pgls(f, data = cd, lambda = "ML"), error = function(e) NULL)
  fb <- FALSE
  if (is.null(m)) { m <- pgls(f, data = cd, lambda = 1); fb <- TRUE }
  list(m = m, fallback = fb)
}
row <- function(model, grp, sv, n, m, fb, ols, coefname) {
  co <- summary(m)$coefficients[coefname, ]; oc <- summary(ols)$coefficients[coefname, ]
  data.frame(model = model, grp = grp, size_var = sv, n = n, slope = co[1], se = co[2], t = co[3], p = co[4],
             lambda = unname(m$param["lambda"]), lambda_fallback = fb, ols_slope = oc[1], ols_se = oc[2], row.names = NULL)
}
jobs <- list()
for (sv in sizevars) {
  jobs[[length(jobs) + 1]] <- list(kind = "global", sv = sv)
  jobs[[length(jobs) + 1]] <- list(kind = "global_clade", sv = sv)
  for (g in names(which(table(d$grp) >= 15))) jobs[[length(jobs) + 1]] <- list(kind = "clade", sv = sv, g = g)
}
run <- function(j) {
  if (j$kind == "clade") { dd <- d[d$grp == j$g, ]; name <- j$g } else { dd <- d; name <- "ALL" }
  cd <- prep(dd); f <- as.formula(if (j$kind == "global_clade") sprintf("%s ~ grp + %s", resp, j$sv) else sprintf("%s ~ %s", resp, j$sv))
  fit <- fitpgls(f, cd); ols <- lm(f, data = cd$data)
  message("done: ", j$kind, " ", name, " ", j$sv)
  row(j$kind, name, j$sv, nrow(cd$data), fit$m, fit$fallback, ols, j$sv)
}
res <- do.call(rbind, mclapply(jobs, run, mc.cores = cores))
outf <- if (any(sizevars == "lC")) sprintf("active_%s_vs_lC_pgls_results.csv", resp) else if (resp == "lS") "active_richness_pgls_results.csv" else sprintf("active_%s_pgls_results.csv", resp)
write.csv(res, outf, row.names = FALSE)
options(width = 200); print(format(res[order(res$size_var, res$model, res$grp), c("model","grp","size_var","n","slope","se","t","p","lambda","ols_slope")], digits = 3, scientific = FALSE), row.names = FALSE)
