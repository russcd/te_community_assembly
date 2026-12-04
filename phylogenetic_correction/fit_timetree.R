#!/usr/bin/env Rscript
# ============================================================
# Prediction 1 under phylogenetic control, using a TIME-CALIBRATED tree.
# Cross-check of the OTL/Grafen PGLS on the subset of taxa present in a
# TimeTree phylogeny (real divergence-time branch lengths).
#
# Inputs (read from data/):
#   phylogeny/timetree_processed.nwk   time-calibrated TimeTree (branch lengths in million years)
#   phylogeny/timetree_species.txt     the species list submitted to TimeTree (provenance only)
#   derived/pgls_clades.tsv            per-genome stats (species, tree_tip, gini, logN, logS, binomial, ...)
# Outputs (results/phylogenetic_correction/): timetree_gini_logN_results.csv (read by plot_phylo.py), timetree_pgls_fits.rds
# Usage: Rscript phylogenetic_correction/fit_timetree.R
# ============================================================
for (p in c("ape", "nlme", "caper", "phytools"))
  if (!requireNamespace(p, quietly = TRUE)) stop("package '", p, "' is required (see environment/install_R_packages.R)")
suppressPackageStartupMessages({library(ape); library(nlme); library(caper); library(phytools)})
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(normalizePath(script_path)))                     # repository root
data_dir <- file.path(root, "data"); out_dir <- file.path(root, "results", "phylogenetic_correction")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

d  <- read.delim(file.path(data_dir, "derived", "pgls_clades.tsv"), stringsAsFactors=FALSE)
d  <- d[!is.na(d$gini) & !is.na(d$logN) & !is.na(d$logS), ]
tr <- read.tree(file.path(data_dir, "phylogeny", "timetree_processed.nwk"))
cat("TimeTree tips:", Ntip(tr), " | analysis rows:", nrow(d), "\n")

## ---- match data to timetree tips ----
norm <- function(x){ x <- sub("_-species_in_.*$","",x); trimws(x) }
d$tt   <- norm(d$tree_tip)
d$binu <- gsub(" ","_", d$binomial)

tips <- tr$tip.label
pick <- function(a,b){
  if(a %in% tips) return(a)
  if(b %in% tips) return(b)
  la <- match(tolower(a), tolower(tips)); if(!is.na(la)) return(tips[la])
  lb <- match(tolower(b), tolower(tips)); if(!is.na(lb)) return(tips[lb])
  NA
}
d$tt_tip <- mapply(pick, d$tt, d$binu)
d <- d[!is.na(d$tt_tip), ]
cat("matched to TimeTree:", nrow(d), "\n")

## ---- one row per tip (drop duplicate binomials: keep first) ----
d <- d[!duplicated(d$tt_tip), ]
rownames(d) <- d$tt_tip

## ---- prune tree to matched tips ----
tr <- drop.tip(tr, setdiff(tr$tip.label, d$tt_tip))
tr$node.label <- NULL
tr <- multi2di(tr)
tr$edge.length[tr$edge.length<=0] <- 1e-8
tr <- reorder(tr, "cladewise")
d  <- d[tr$tip.label, ]
cat("final N for fit:", Ntip(tr), "\n")
cat("tree depth (My):", round(max(node.depth.edgelength(tr)),1), "\n")

## ================= PGLS on the dated tree =================
cd <- comparative.data(tr, d[,c("tt_tip","gini","logN","logS")],
                       names.col="tt_tip", vcv=TRUE, warn.dropped=TRUE)

cat("\n--- TimeTree PGLS: gini ~ logN + logS, lambda ML ---\n")
m_lam <- pgls(gini ~ logN + logS, data=cd, lambda="ML")
print(summary(m_lam))
cat("\nlambda:", m_lam$param["lambda"], "\n")

cat("\n--- OLS baseline (same taxa) ---\n")
print(summary(lm(gini ~ logN + logS, data=d))$coefficients)

## side-by-side beta_logN
cmp <- rbind(
  TimeTree_lambdaML = summary(m_lam)$coefficients["logN",],
  OLS_sameTaxa      = summary(lm(gini~logN+logS,data=d))$coefficients["logN",]
)
cat("\n--- beta_logN: TimeTree (dated) vs OLS on the same",nrow(d),"taxa ---\n")
print(round(cmp,5))
saveRDS(list(timetree=m_lam, tree=tr, data=d), file.path(out_dir, "timetree_pgls_fits.rds"))
ci_lam <- tryCatch(pgls.confint(m_lam, "lambda")$ci.val, error = function(e) c(NA, NA))
co <- summary(m_lam)$coefficients["logN", ]; ols <- summary(lm(gini ~ logN + logS, data = d))$coefficients["logN", ]
write.csv(data.frame(model = c("PGLS, time-calibrated tree (TimeTree)", "OLS, same taxa"), n = nrow(d),
                     beta_logN = c(co[1], ols[1]), se = c(co[2], ols[2]), t = c(co[3], ols[3]), p = c(co[4], ols[4]),
                     lambda = c(unname(m_lam$param["lambda"]), NA), lambda_lo = c(ci_lam[1], NA), lambda_hi = c(ci_lam[2], NA)),
          file.path(out_dir, "timetree_gini_logN_results.csv"), row.names = FALSE)
cat("\nCompare this beta_logN (dated branch lengths) to the OTL/Grafen value (0.108).\n",
    "Agreement across an independent, time-calibrated tree further rules out\n",
    "branch-length and topology artifacts.\n")
