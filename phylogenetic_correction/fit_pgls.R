#!/usr/bin/env Rscript
# ============================================================
# Prediction 1 under phylogenetic control.
#   Response : Gini coefficient of family copy numbers
#   Predictors: log total copies (abundance) + log richness
#   Tree     : Open Tree of Life (Grafen branch lengths)
#
# Fits (a) PGLS via caper/nlme with Brownian + lambda models,
#      (b) a Bayesian phylogenetic mixed model via brms as robustness.
#
# Inputs (read from data/):
#   phylogeny/otl_tree.nwk    Open Tree of Life tree (the script that built it, build_otl_tree.R, is not in this repository)
#   derived/pgls_clades.tsv   species, tree_tip, gini, logN, logS, clade, ... (from analysis/process_counts.py + tree matching)
# Outputs (results/phylogenetic_correction/): pgls_gini_logN_results.csv (read by plot_phylo.py), pgls_fits.rds, pgls_equalbranch.rds
# The Bayesian model is slow (30-90 min) and needs brms; run it only with  RUN_BRMS=1 Rscript phylogenetic_correction/fit_pgls.R
# Usage: Rscript phylogenetic_correction/fit_pgls.R
# ============================================================

for (p in c("ape", "nlme", "caper", "phytools"))
  if (!requireNamespace(p, quietly = TRUE)) stop("package '", p, "' is required (see environment/install_R_packages.R)")
suppressPackageStartupMessages({library(ape); library(nlme); library(caper); library(phytools)})
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(normalizePath(script_path)))                     # repository root
data_dir <- file.path(root, "data"); out_dir <- file.path(root, "results", "phylogenetic_correction")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## ---- data ----
d <- read.delim(file.path(data_dir, "derived", "pgls_clades.tsv"), stringsAsFactors=FALSE)
d <- d[!is.na(d$gini) & !is.na(d$logN) & !is.na(d$logS), ]
tr <- read.tree(file.path(data_dir, "phylogeny", "otl_tree.nwk"))

# tidy tree tip labels to match d$tree_tip: strip OTL qualifier residue, underscores->spaces
clean <- function(x){
  x <- gsub("_", " ", x)
  x <- sub("\\s*-?\\s*species in .*$", "", x, ignore.case=TRUE)
  x <- gsub("\\[|\\]", "", x)
  trimws(gsub("\\s+", " ", x))
}
tr$tip.label <- clean(tr$tip.label)
d$tip <- clean(d$tree_tip)

## ---- split subspecies collapsed onto shared tips ----
# for tips used by >1 genome, duplicate the tip into distinct near-zero-length sisters
dups <- names(which(table(d$tip) > 1))
cat("shared tips to split:", length(dups), "\n")
eps <- 1e-8
for(tp in dups){
  rows <- which(d$tip == tp)
  # rename each duplicate to a unique label
  newlabs <- paste0(tp, "__", seq_along(rows))
  d$tip[rows] <- newlabs
  # bind new zero-length tips at the existing tip's position
  if(tp %in% tr$tip.label){
    for(k in seq_along(rows)){
      tr <- bind.tip(tr, tip.label=newlabs[k],
                     where=which(tr$tip.label==tp), edge.length=eps,
                     position=eps)
    }
    tr <- drop.tip(tr, tp)   # remove the original now-internal label
  }
}

## ---- prune to intersection ----
common <- intersect(d$tip, tr$tip.label)
cat("matched rows for fit:", length(common), "\n")
d <- d[d$tip %in% common, ]
tr <- drop.tip(tr, setdiff(tr$tip.label, common))
tr <- multi2di(tr)                       # resolve polytomies (zero-length)
tr$edge.length[tr$edge.length<=0] <- 1e-8
tr$node.label <- NULL                     # caper: drop internal labels (avoids tip/node clash)
tr <- reorder(tr, "cladewise")
stopifnot(!any(duplicated(tr$tip.label))) # guard against duplicate tips from splitting
rownames(d) <- d$tip
d <- d[tr$tip.label, ]                    # align order

## ================= PGLS (caper) =================
cd <- comparative.data(tr, d[,c("tip","gini","logN","logS")], names.col="tip",
                       vcv=TRUE, warn.dropped=TRUE)
cat("\n--- PGLS: gini ~ logN + logS, lambda ML ---\n")
m_lam <- pgls(gini ~ logN + logS, data=cd, lambda="ML")
print(summary(m_lam))
cat("\nlambda estimate:", m_lam$param["lambda"], "\n")

cat("\n--- PGLS: Brownian (lambda=1) for comparison ---\n")
m_bm <- pgls(gini ~ logN + logS, data=cd, lambda=1)
print(summary(m_bm)$coefficients)

# non-phylo OLS baseline
cat("\n--- OLS baseline (no phylogeny) ---\n")
print(summary(lm(gini ~ logN + logS, data=d))$coefficients)

saveRDS(list(lambda=m_lam, bm=m_bm), file.path(out_dir, "pgls_fits.rds"))

## ---- branch-length sensitivity: all branches = 1 -------------------
## Maximal departure from Grafen: discard all depth info, keep only
## topological node-distance. If beta_logN survives this, the branch-
## length assumption is not driving the result.
cat("\n===== BRANCH-LENGTH SENSITIVITY: all branches = 1 =====\n")
tr_eq <- tr
tr_eq$edge.length <- rep(1, nrow(tr_eq$edge))
cd_eq <- comparative.data(tr_eq, d[,c("tip","gini","logN","logS")],
                          names.col="tip", vcv=TRUE, warn.dropped=TRUE)
m_eq <- pgls(gini ~ logN + logS, data=cd_eq, lambda="ML")
cat("lambda (equal-branch tree):", m_eq$param["lambda"], "\n")
print(summary(m_eq)$coefficients)

## side-by-side comparison of beta_logN across branch-length assumptions
cmp <- rbind(
  Grafen_lambdaML = summary(m_lam)$coefficients["logN",],
  Grafen_Brownian = summary(m_bm)$coefficients["logN",],
  EqualBranch_ML  = summary(m_eq)$coefficients["logN",],
  OLS             = summary(lm(gini~logN+logS,data=d))$coefficients["logN",]
)
cat("\n--- beta_logN across branch-length / model assumptions ---\n")
print(round(cmp,5))
saveRDS(m_eq, file.path(out_dir, "pgls_equalbranch.rds"))

## ---- machine-readable results (read by plot_phylo.py) ----
ci_lam <- tryCatch(pgls.confint(m_lam, "lambda")$ci.val, error = function(e) c(NA, NA))
get <- function(co, model, lam) data.frame(model = model, n = nrow(d), beta_logN = co["logN", 1], se = co["logN", 2], t = co["logN", 3], p = co["logN", 4], lambda = lam)
res <- rbind(get(summary(lm(gini ~ logN + logS, data = d))$coefficients, "OLS (no phylogeny)", NA),
             get(summary(m_lam)$coefficients, "PGLS, lambda-ML", unname(m_lam$param["lambda"])),
             get(summary(m_bm)$coefficients, "PGLS, Brownian (lambda = 1)", 1),
             get(summary(m_eq)$coefficients, "PGLS, equal branches", unname(m_eq$param["lambda"])))
res$lambda_lo <- c(NA, ci_lam[1], NA, NA); res$lambda_hi <- c(NA, ci_lam[2], NA, NA)
write.csv(res, file.path(out_dir, "pgls_gini_logN_results.csv"), row.names = FALSE)

## ================= brms robustness =================
if (!identical(Sys.getenv("RUN_BRMS"), "1")) {
  message("\nBayesian model skipped (set RUN_BRMS=1 to run it; needs brms).")
} else if (!requireNamespace("brms", quietly=TRUE)) {
  message("\nbrms is not installed; skipping Bayesian model.")
} else {
  suppressPackageStartupMessages(library(brms))
  # phylo covariance (NOT correlation) matrix, rows/cols named by tip
  A <- ape::vcv.phylo(tr)
  A <- A / max(A)                          # scale for numerical stability
  d$phylo <- d$tip                         # grouping factor must match rownames(A)
  stopifnot(all(d$phylo %in% rownames(A)))
  cat("\n--- brms phylogenetic mixed model (SLOW: 30-90 min) ---\n")
  bf1 <- bf(gini ~ logN + logS + (1|gr(phylo, cov=A)))
  # weakly-informative priors keep sampling stable on a big dense cov matrix
  pri <- c(prior(normal(0,1), class="b"),
           prior(normal(0,1), class="Intercept"),
           prior(exponential(2), class="sd"),
           prior(exponential(2), class="sigma"))
  fit <- brm(bf1, data=d, data2=list(A=A),
             family=gaussian(), prior=pri,
             chains=4, cores=4, iter=3000, warmup=1500,
             control=list(adapt_delta=0.99, max_treedepth=12), seed=1)
  print(summary(fit))
  saveRDS(fit, file.path(out_dir, "brms_fit.rds"))
  # phylogenetic signal as a variance partition (Bayesian analogue of lambda)
  h <- hypothesis(fit,
        "sd_phylo__Intercept^2 / (sd_phylo__Intercept^2 + sigma^2) = 0",
        class=NULL)
  cat("\nPhylogenetic signal (variance partition, ~lambda):\n"); print(h)
  ci <- posterior_interval(fit, pars="b_logN"); cat("\nlogN 95% CrI:\n"); print(ci)
  write.csv(data.frame(model="Bayesian phylogenetic mixed model", beta_logN=fixef(fit)["logN","Estimate"], lo=ci[1,1], hi=ci[1,2]), file.path(out_dir, "bayesian_gini_logN_results.csv"), row.names=FALSE)
}

cat("\nDONE. Key question: does the logN coefficient stay positive & significant\n",
    "under lambda-ML PGLS (and brms)?  If yes, Prediction 1 is not a phylogenetic artifact.\n")
