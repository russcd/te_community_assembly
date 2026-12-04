#!/usr/bin/env Rscript
# Lineage differences in a response, with phylogenetic correction (lambda-ML PGLS, lineage intercepts).
#   response ~ lineage + covariate      (covariate "none": response ~ lineage)
# For each lineage with >= 15 genomes: the response at the overall mean covariate as a fold change (10^difference) relative
# to the average lineage, with 95% CI from the coefficient covariance (rebuilt from the GLS fit and checked against the
# reported standard errors).
#   Rscript fit_lineage_offsets.R lS lC     richness at fixed active copies -> richness_given_copies_offsets.csv
#   Rscript fit_lineage_offsets.R la none   Fisher's alpha by lineage        -> lineage_offsets_la_none.csv
# Inputs: results/genome_size_vs_richness/all_species_active_richness.tsv (build_all_species_table.py) and data/phylogeny/otl_tree.nwk.
suppressPackageStartupMessages({library(ape); library(caper)})
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(normalizePath(script_path)))                     # repository root
data_dir <- file.path(root, "data"); out_dir <- file.path(root, "results", "genome_size_vs_richness")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE); setwd(out_dir)   # inputs/outputs live in results/genome_size_vs_richness
a_ <- commandArgs(TRUE); resp <- if (length(a_) >= 1) a_[1] else "lS"; cov <- if (length(a_) >= 2) a_[2] else "lC"
clean <- function(x){ x <- sub("_-species_in_.*$", "", x); x <- gsub("\\[|\\]", "", x); trimws(gsub("_", " ", x)) }
d <- read.delim("all_species_active_richness.tsv", stringsAsFactors = FALSE)
d <- d[!is.na(d[[resp]]) & is.finite(d[[resp]]), ]
keep <- names(which(table(d$grp) >= 15)); d <- d[d$grp %in% keep, ]
tr0 <- read.tree(file.path(data_dir, "phylogeny", "otl_tree.nwk")); tr0$tip.label <- clean(tr0$tip.label)
d$tip <- clean(d$tree_tip); d <- d[!duplicated(d$tip) & d$tip %in% tr0$tip.label, ]; rownames(d) <- d$tip
tr <- drop.tip(tr0, setdiff(tr0$tip.label, d$tip)); tr$node.label <- NULL; tr <- multi2di(tr)
tr$edge.length[tr$edge.length <= 0] <- 1e-8; tr <- reorder(tr, "cladewise"); d <- d[tr$tip.label, ]; d$grp <- factor(d$grp)
use_cov <- cov != "none"
cd <- comparative.data(tr, d[, unique(c("tip", resp, if (use_cov) cov, "grp"))], names.col = "tip", vcv = TRUE)
m <- pgls(as.formula(paste(resp, "~ grp", if (use_cov) paste("+", cov))), data = cd, lambda = "ML")
b <- coef(m); lv <- levels(d$grp); x0 <- if (use_cov) mean(d[[cov]]) else 0
V <- summary(m)$sigma^2 * solve(t(m$x) %*% solve(m$Vt) %*% m$x)
stopifnot(isTRUE(all.equal(unname(sqrt(diag(V))), unname(m$sterr), tolerance = 1e-6)))
cat(sprintf("n = %d, lambda = %.2f%s\n", nrow(d), m$param["lambda"], if (use_cov) sprintf(", common slope = %.3f", b[cov]) else ""))
X <- t(sapply(lv, function(g) { r <- setNames(rep(0, length(b)), names(b)); r["(Intercept)"] <- 1; nm <- paste0("grp", g); if (nm %in% names(r)) r[nm] <- 1; if (use_cov) r[cov] <- x0; r }))
Xc <- sweep(X, 2, colMeans(X)); est <- as.numeric(Xc %*% b); se <- sqrt(diag(Xc %*% V %*% t(Xc)))
out <- data.frame(lineage = lv, n = as.integer(table(d$grp)[lv]), fold = 10^est, lo = 10^(est - 1.96 * se), hi = 10^(est + 1.96 * se),
                  common_slope = if (use_cov) unname(b[cov]) else NA, lambda = unname(m$param["lambda"]), covariate_at = if (use_cov) 10^x0 else NA)
outf <- if (resp == "lS" && cov == "lC") "richness_given_copies_offsets.csv" else sprintf("lineage_offsets_%s_%s.csv", resp, cov)
write.csv(out, outf, row.names = FALSE); print(format(out[order(-out$fold), ], digits = 3), row.names = FALSE)
