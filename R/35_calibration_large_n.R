# 35_calibration_large_n.R -- rate of false alarms under the conditions of the worked example. Table 1 measures the
# rate at 500 and 2,000 cases with continuous variables. Here the data come from the reference model fitted to one
# subsample of Section 5: each pseudo-dataset is a twin of that subsample (so it has the observed scores, ties
# included, the sample size of the analysis, and normal dependence), and it is tested exactly as the data are:
# its own twins are generated from it, and the median count over the fourteen covariance models is compared with
# them, all fits with the full-sample start of 33_full_sample_start.R and G = 1:20.
# Seeds: pseudo-dataset j is gen_copula_null(subsample) after set.seed(36000000 + j); its twin r after
# set.seed(36000000 + 1000 * j + r). Env: P2, AN (analysis, default NEO120_domain), M (pseudo-datasets, 50),
# R (twins of each, 40). Several processes share the jobs through lock directories.
# Output: out/calib_large_n/<analysis>_m<jj>_r<rr>.rds (r = 00 is the pseudo-dataset itself), 14 x 20 BIC matrices.
suppressMessages(library(mclust))
P2 <- Sys.getenv("P2"); stopifnot(nzchar(P2)); GMAX <- 20L
a <- Sys.getenv("AN", "NEO120_domain"); M <- as.integer(Sys.getenv("M", "50")); R <- as.integer(Sys.getenv("R", "40"))
models <- c("EII","VII","EEI","VEI","EVI","VVI","EEE","EVE","VEE","VVE","EEV","VEV","EVV","VVV")
an <- list(NEO120_domain = 8000, IPIP50_domain = 8000, HEXACO_domain = 8000, NEO120_facet = 5000, HEXACO_facet = 5000)
gen_copula_null <- function(dd) { nn <- nrow(dd); pp <- ncol(dd)
  Cn <- cor(dd); L <- tryCatch(chol(Cn), error = function(e) chol(Cn + diag(1e-6, pp)))
  Z <- matrix(rnorm(nn * pp), nn, pp) %*% L
  m <- matrix(0, nn, pp); for (j in 1:pp) { s <- sort(dd[, j]); m[, j] <- s[rank(Z[, j], ties.method = "first")] }; m }
fit_bic <- function(x) { hp <- hc(x, modelName = mclust.options("hcModelName"), use = mclust.options("hcUse"))
  B <- t(sapply(models, function(mm) {
    r <- tryCatch(Mclust(x, G = 1:GMAX, modelNames = mm, initialization = list(hcPairs = hp), verbose = FALSE), error = function(e) NULL)
    if (is.null(r) || is.null(r$BIC)) return(rep(NA_real_, GMAX)); as.numeric(r$BIC[, 1]) })); rownames(B) <- models; B }
med <- function(B, K) median(apply(B[, 1:K, drop = FALSE], 1, function(v) if (all(is.na(v))) NA else which.max(v)), na.rm = TRUE)
outdir <- file.path(P2, "out", "calib_large_n"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
d <- as.matrix(read.table(file.path(P2, "data", paste0("conf_", a, ".csv")), sep = ",", header = FALSE))
set.seed(20260620); sub <- d[sample(nrow(d), min(an[[a]], nrow(d))), , drop = FALSE]; rm(d)
for (r in 0:R) for (j in 1:M) {          # all pseudo-datasets first, then their twins round by round
  f <- file.path(outdir, sprintf("%s_m%02d_r%02d.rds", a, j, r)); lock <- paste0(f, ".lock")
  if (file.exists(f) || !dir.create(lock, showWarnings = FALSE)) next
  set.seed(36000000 + j); x <- gen_copula_null(sub); if (r > 0) { set.seed(36000000 + 1000 * j + r); x <- gen_copula_null(x) }
  t0 <- Sys.time(); B <- fit_bic(x); saveRDS(B, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f); unlink(lock, recursive = TRUE)
  cat(sprintf("%s pseudo-dataset %02d %s | median 1:10 %s | 1:20 %s | failed cells %d | %.0fs | %s\n", a, j, if (r == 0) "itself" else sprintf("twin %02d", r),
              format(med(B, 10)), format(med(B, 20)), sum(is.na(B)), as.numeric(difftime(Sys.time(), t0, units = "secs")), format(Sys.time(), "%m-%d %H:%M"))) }
cat(sprintf("=== calibration: this process done %s ===\n", format(Sys.time(), "%m-%d %H:%M")))
