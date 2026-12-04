#!/usr/bin/env Rscript
# PGLS test of the arrival -> dominance result (Gini only). Replaces fit_arrival2.R and
# fit_arrival_thresholds.R.
#   Gini ~ log(1 + n_arrival) + log(1 + n_expansion) + logS     OLS and lambda-ML PGLS
# fitted at Kimura cut-offs of 3-7% for "recent".
# Inputs: data/phylogeny/otl_tree.nwk and results/arrival/arr_thr3.tsv ... arr_thr7.tsv (build_arrival_inputs.py)
#   (written by build_arrival_inputs.py; columns species, tree_tip, gini, l_arr, l_exp, logS)
# Output: results/arrival/arrival_pgls_results.csv (read by plot_arrival_result.py) and a printed summary.
# Usage:  Rscript fit_arrival_pgls.R [cores=5]
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(normalizePath(script_path)))                     # repository root
data_dir <- file.path(root, "data"); out_dir <- file.path(root, "results", "arrival")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE); setwd(out_dir)   # inputs/outputs live in results/arrival
suppressPackageStartupMessages({
  for (p in c("ape", "caper", "parallel"))
    if (!requireNamespace(p, quietly = TRUE)) stop("package '", p, "' is not installed")
  library(ape); library(caper); library(parallel)
})
args  <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args) >= 1) as.integer(args[1]) else 5

clean <- function(x){ x <- sub("_-species_in_.*$", "", x); x <- gsub("\\[|\\]", "", x); trimws(gsub("_", " ", x)) }
tr0 <- read.tree(file.path(data_dir, "phylogeny", "otl_tree.nwk")); tr0$tip.label <- clean(tr0$tip.label)

fit_thr <- function(thr) {
  d <- read.delim(sprintf("arr_thr%d.tsv", thr), stringsAsFactors = FALSE)
  d$tip <- clean(d$tree_tip); d <- d[!duplicated(d$tip), ]
  common <- intersect(d$tip, tr0$tip.label)
  d <- d[d$tip %in% common, ]; rownames(d) <- d$tip
  tr <- drop.tip(tr0, setdiff(tr0$tip.label, common))
  tr$node.label <- NULL; tr <- multi2di(tr); tr$edge.length[tr$edge.length <= 0] <- 1e-8
  tr <- reorder(tr, "cladewise"); d <- d[tr$tip.label, ]
  row <- function(model, co, lambda) data.frame(
    thr = thr, n = nrow(d), model = model,
    b_arr = co[2, 1], se_arr = co[2, 2], t_arr = co[2, 3], p_arr = co[2, 4],
    b_exp = co[3, 1], se_exp = co[3, 2], t_exp = co[3, 3], p_exp = co[3, 4],
    b_S   = co[4, 1], lambda = lambda, row.names = NULL)
  ols <- summary(lm(gini ~ l_arr + l_exp + logS, data = d))$coefficients
  cd  <- comparative.data(tr, d[, c("tip", "gini", "l_arr", "l_exp", "logS")], names.col = "tip", vcv = TRUE)
  m   <- pgls(gini ~ l_arr + l_exp + logS, data = cd, lambda = "ML")
  message(sprintf("done: threshold %d%%", thr))
  rbind(row("OLS", ols, NA), row("PGLS", summary(m)$coefficients, unname(m$param["lambda"])))
}
res <- do.call(rbind, mclapply(c(3, 4, 5, 6, 7), fit_thr, mc.cores = max(1, min(cores, 5))))
write.csv(res, "arrival_pgls_results.csv", row.names = FALSE)
options(width = 200)
print(format(res[res$model == "PGLS", c("thr", "n", "b_arr", "t_arr", "p_arr", "b_exp", "t_exp", "p_exp", "lambda")],
             digits = 3, scientific = FALSE), row.names = FALSE)
cat("\nwritten: arrival_pgls_results.csv\n")
