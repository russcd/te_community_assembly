#!/usr/bin/env Rscript
# Decompose the change in the PGLS arrival result between the ORIGINAL and CORRECTED inputs.
# Three things changed: (1) the arrival/expansion counts (n_arr, n_exp), (2) richness S,
# (3) the response (Gini, J, now computed on all subfamilies). This fits every combination
#   Gini or J ~ log(1+n_arr) + log(1+n_exp) + logS      (lambda-ML PGLS)
# with each of the three pieces taken from the original ("orig") or corrected ("corr") inputs
# (16 fits). The all-orig row should reproduce the published result and the all-corr row the
# corrected one. Fits are independent and run in parallel.
#
# Inputs: data/derived/arrival_master.tsv, data/phylogeny/otl_tree.nwk; output results/arrival/decomposition_thr<thr>.csv
# Usage:
#   Rscript fit_arrival_decomposition.R [thr=5] [cores=8] [mode=full|check] [n_sub=0]
#     thr    Kimura cut-off (3-7)
#     cores  parallel workers (each fit is slow, ~minutes on one core)
#     mode   full = all 16 fits; check = only the all-orig and all-corr Gini fits
#     n_sub  random subsample of genomes for a fast test (0 = use all)
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(normalizePath(script_path)))                     # repository root
data_dir <- file.path(root, "data"); out_dir <- file.path(root, "results", "arrival")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE); setwd(out_dir)   # inputs/outputs live in results/arrival
suppressPackageStartupMessages({library(ape); library(caper); library(parallel)})
args  <- commandArgs(trailingOnly = TRUE)
thr   <- if (length(args) >= 1) as.integer(args[1]) else 5
cores <- if (length(args) >= 2) as.integer(args[2]) else 8
mode  <- if (length(args) >= 3) args[3] else "full"
n_sub <- if (length(args) >= 4) as.integer(args[4]) else 0
master <- file.path(data_dir, "derived", "arrival_master.tsv"); treef <- file.path(data_dir, "phylogeny", "otl_tree.nwk")
outf <- sprintf("decomposition_thr%d.csv", thr)

clean <- function(x){ x <- sub("_-species_in_.*$", "", x); x <- gsub("\\[|\\]", "", x); trimws(gsub("_", " ", x)) }
d   <- read.delim(master, stringsAsFactors = FALSE)
tr0 <- read.tree(treef); tr0$tip.label <- clean(tr0$tip.label)
d$tip <- clean(d$tree_tip); d <- d[!duplicated(d$tip), ]
common <- intersect(d$tip, tr0$tip.label)
if (n_sub > 0) { set.seed(1); common <- sample(common, min(n_sub, length(common))) }
d <- d[d$tip %in% common, ]; rownames(d) <- d$tip
tr <- drop.tip(tr0, setdiff(tr0$tip.label, common))
tr$node.label <- NULL; tr <- multi2di(tr); tr$edge.length[tr$edge.length <= 0] <- 1e-8
tr <- reorder(tr, "cladewise"); d <- d[tr$tip.label, ]
cat(sprintf("genomes matched to tree: %d; threshold: %d%%; cores: %d; mode: %s\n", nrow(d), thr, cores, mode))

a <- sprintf("n_arr_t%d", thr); e <- sprintf("n_exp_t%d", thr)
d$larr_o <- log1p(d[[paste0(a, "_legacy")]]); d$larr_c <- log1p(d[[a]])
d$lexp_o <- log1p(d[[paste0(e, "_legacy")]]); d$lexp_c <- log1p(d[[e]])
d$logS_o <- log(d$S_legacy);                 d$logS_c <- log(d$S)
d$gini_o <- d$gini_legacy; d$gini_c <- d$gini
d$J_o    <- d$J_legacy;    d$J_c    <- d$J
cols <- c("tip", grep("^(larr|lexp|logS|gini|J)_[oc]$", names(d), value = TRUE))
cd <- comparative.data(tr, d[, cols], names.col = "tip", vcv = TRUE)

lab <- c(o = "orig", c = "corr")
grid <- expand.grid(resp = c("gini", "J"), arr = c("o", "c"), S = c("o", "c"), rsp = c("o", "c"),
                    stringsAsFactors = FALSE)
if (mode == "check")
  grid <- grid[grid$resp == "gini" & ((grid$arr == "o" & grid$S == "o" & grid$rsp == "o") |
                                      (grid$arr == "c" & grid$S == "c" & grid$rsp == "c")), ]

fit1 <- function(i) {
  g <- grid[i, ]
  f <- as.formula(sprintf("%s_%s ~ larr_%s + lexp_%s + logS_%s", g$resp, g$rsp, g$arr, g$arr, g$S))
  m <- pgls(f, data = cd, lambda = "ML"); co <- summary(m)$coefficients
  message(sprintf("done: %s arr=%s S=%s resp=%s", g$resp, lab[g$arr], lab[g$S], lab[g$rsp]))
  data.frame(response = g$resp, arrival_counts = lab[g$arr], richness = lab[g$S], response_values = lab[g$rsp],
             b_arr = co[2, 1], t_arr = co[2, 3], p_arr = co[2, 4],
             b_exp = co[3, 1], t_exp = co[3, 3], p_exp = co[3, 4], b_S = co[4, 1],
             lambda = unname(m$param["lambda"]), row.names = NULL)
}
fits <- mclapply(seq_len(nrow(grid)), fit1, mc.cores = max(1, min(cores, nrow(grid))))
bad <- vapply(fits, function(x) inherits(x, "try-error") || is.null(x), logical(1))
if (any(bad)) stop("some fits failed: ", paste(which(bad), collapse = ","))
out <- do.call(rbind, fits); out <- out[order(out$response, out$arrival_counts, out$richness, out$response_values), ]
write.csv(out, outf, row.names = FALSE)
options(width = 220); print(format(out, digits = 3, scientific = FALSE), row.names = FALSE)
cat("\nwritten:", outf, "\n")
