#!/usr/bin/env Rscript
# Summarize a saved brms fit of  gini ~ logN + logS + (1 | gr(phylo, cov = A))  without needing brms or rstan:
# reads the stanfit's stored draws directly. The fit object (brms_fit.rds, about 120 MB) is too large for GitHub and is not in the repository;
# this script records the numbers taken from it in data/external/bayesian_phylo_mm_estimate.csv.
# Usage: Rscript phylogenetic_correction/extract_brms_summary.R path/to/brms_fit.rds
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(normalizePath(script_path)))
a_ <- commandArgs(TRUE); if (length(a_) < 1) stop("usage: Rscript extract_brms_summary.R path/to/brms_fit.rds")
fit <- readRDS(a_[1]); sim <- attr(fit$fit, "sim"); w <- sim$warmup
draws <- function(p) unlist(lapply(sim$samples, function(ch) ch[[p]][(w + 1):length(ch[[p]])]))
b <- draws("b_logN"); sdp <- draws("sd_phylo__Intercept"); sg <- draws("sigma"); sig <- sdp^2 / (sdp^2 + sg^2)   # variance partition, the Bayesian analogue of lambda
q <- function(x) quantile(x, c(.025, .975))
out <- data.frame(model = "Bayesian phylogenetic mixed model", beta_logN = mean(b), median = median(b), sd = sd(b), lo = q(b)[1], hi = q(b)[2],
                  phylo_signal = mean(sig), phylo_signal_lo = q(sig)[1], phylo_signal_hi = q(sig)[2], n_draws = length(b),
                  note = paste0("Posterior of beta_logN from the original brms run (", deparse(fit$formula$formula), "; 4 chains, 3000 iterations, 1500 warmup). ",
                                "Regenerate with RUN_BRMS=1 Rscript phylogenetic_correction/fit_pgls.R, or recompute from the saved fit with this script."))
write.csv(out, file.path(root, "data", "external", "bayesian_phylo_mm_estimate.csv"), row.names = FALSE)
print(format(out[, -ncol(out)], digits = 5), row.names = FALSE)
