# Required: ape, nlme, caper, phytools.  Optional (Bayesian model only): brms.
need <- c("ape", "nlme", "caper", "phytools")
miss <- need[!need %in% rownames(installed.packages())]
if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")
cat("installed:", paste(need, sapply(need, function(p) as.character(packageVersion(p))), collapse = ", "), "\n")
