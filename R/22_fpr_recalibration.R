# 22_fpr_recalibration.R -- false-positive calibration of the count test WITHOUT a binding search cap.
# The archived calibration (14_fpr_calibration.R, G = 1:10, n = 2000) left the skewed typeless datasets
# at the cap: the twins' 97.5th percentile was 10 in all 100 datasets, so the test could not fire.
# This script repeats the calibration with the same datasets (seeds 31000000 + m, same correlation
# matrix, same margin transforms), the same statistic (14-model median BIC-selected count), the same
# firing rule (real median > twins' 97.5th percentile) and the same R = 40 twins per dataset, with
# a search range that the counts do not reach. Also recorded, on the data only: the BIC-best and
# ICL-best counts over the 14 models (uncapped analogues of the Table 1 columns), p_exceed, and how
# many of the 14 models sit at the cap in the data and in the twins.
# Env: P2, SCEN ("skew" or "gauss"), N (2000), GMAX (20), M (100), R (40), NC, BLOCK (10).
suppressMessages({library(mclust); library(parallel)})
P2 <- Sys.getenv("P2"); if (P2 == "") P2 <- "."
scen <- Sys.getenv("SCEN", "skew"); n <- as.integer(Sys.getenv("N", "2000"))
GMAX <- as.integer(Sys.getenv("GMAX", "20")); M <- as.integer(Sys.getenv("M", "100"))
R <- as.integer(Sys.getenv("R", "40")); NC <- as.integer(Sys.getenv("NC", "10"))
BLOCK <- as.integer(Sys.getenv("BLOCK", "10"))
models <- c("EII","VII","EEI","VEI","EVI","VVI","EEE","EVE","VEE","VVE","EEV","VEV","EVV","VVV")
d <- as.matrix(read.table(file.path(P2, "data", "conf_NEO120_domain.csv"), sep = ",", header = FALSE))
set.seed(20260620); C <- cor(d[sample(nrow(d), 8000), ]); Lc <- chol(C); p <- ncol(C)
gen_copula_null <- function(dd) { nn <- nrow(dd); pp <- ncol(dd)
  Cn <- cor(dd); L <- tryCatch(chol(Cn), error = function(e) chol(Cn + diag(1e-6, pp)))
  Z <- matrix(rnorm(nn * pp), nn, pp) %*% L
  m <- matrix(0, nn, pp); for (j in 1:pp) { s <- sort(dd[, j]); m[, j] <- s[rank(Z[, j], ties.method = "first")] }; m }
skew_margins <- function(Z) { U <- pnorm(Z)
  X <- cbind(qchisq(U[,1], df = 3), qchisq(U[,2], df = 5), qbeta(U[,3], 2, 5), qchisq(U[,4], df = 4), U[,5]^2)
  scale(X) }
fit_bic <- function(x) { perm <- sapply(models, function(mm) {
    r <- tryCatch(Mclust(x, G = 1:GMAX, modelNames = mm, verbose = FALSE), error = function(e) NULL)
    if (is.null(r) || is.null(r$BIC)) return(c(k = NA, bb = NA))
    B <- as.numeric(r$BIC[, 1]); if (all(is.na(B))) c(k = NA, bb = NA) else c(k = which.max(B), bb = max(B, na.rm = TRUE)) })
  list(med = median(perm["k", ], na.rm = TRUE), best = unname(perm["k", which.max(perm["bb", ])]),
       at_cap = sum(perm["k", ] >= GMAX, na.rm = TRUE), n_na = sum(is.na(perm["k", ]))) }
fit_icl <- function(x) { perm <- sapply(models, function(mm) {
    r <- tryCatch(mclustICL(x, G = 1:GMAX, modelNames = mm, verbose = FALSE), error = function(e) NULL)
    if (is.null(r)) return(c(k = NA, v = NA))
    v <- as.numeric(r[, 1]); if (all(is.na(v))) c(k = NA, v = NA) else c(k = which.max(v), v = max(v, na.rm = TRUE)) })
  c(icl_best = unname(perm["k", which.max(perm["v", ])]), icl_med = median(perm["k", ], na.rm = TRUE)) }
one <- function(m) {
  t0 <- Sys.time()
  set.seed(31000000 + m); Z <- matrix(rnorm(n * p), n, p) %*% Lc
  X <- if (scen == "gauss") Z else skew_margins(Z)
  real <- fit_bic(X); ic <- fit_icl(X)
  nul <- t(sapply(1:R, function(r) { set.seed(31000000 + m * 1000 + r); f <- fit_bic(gen_copula_null(X)); c(f$med, f$at_cap) }))
  thr <- quantile(nul[, 1], .975, na.rm = TRUE)
  data.frame(scenario = scen, n = n, GMAX = GMAX, m = m, R = R,
             real_med = real$med, real_best = real$best, real_icl_best = ic[["icl_best"]], real_icl_med = ic[["icl_med"]],
             real_models_at_cap = real$at_cap, real_models_na = real$n_na,
             null975 = thr, null_med_mean = mean(nul[, 1], na.rm = TRUE), null_twins_at_cap = mean(nul[, 2] > 0),
             fired = real$med > thr, p_exceed = (1 + sum(nul[, 1] >= real$med, na.rm = TRUE)) / (R + 1),
             secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
outfile <- file.path(P2, "out", sprintf("fpr_recal_%s_n%d_G%d_R%d.rds", scen, n, GMAX, R))
acc <- if (file.exists(outfile)) readRDS(outfile) else NULL
done <- if (is.null(acc)) integer(0) else acc$m
todo <- setdiff(1:M, done)
cat(sprintf("%s n=%d G=1:%d M=%d R=%d NC=%d | already done: %d | start %s\n", scen, n, GMAX, M, R, NC, length(done), format(Sys.time(), "%Y-%m-%d %H:%M")))
for (blk in split(todo, ceiling(seq_along(todo) / BLOCK))) {
  rows <- mclapply(blk, one, mc.cores = NC)
  acc <- rbind(acc, do.call(rbind, rows)); saveRDS(acc, outfile)
  cat(sprintf("  done %d/%d | fired so far %d/%d | real_med mean %.2f | null975 mean %.2f | twins at cap %.0f%% | %s\n",
              nrow(acc), M, sum(acc$fired), nrow(acc), mean(acc$real_med), mean(acc$null975),
              100 * mean(acc$null_twins_at_cap), format(Sys.time(), "%H:%M")))
}
o <- acc
cat(sprintf("RESULT %s n=%d G=1:%d | M=%d | fired %d (%.1f%%; nominal 2.5%%) | real median count mean %.2f (at cap in %d) | BIC-best k>1 %.0f%% (mean %.1f) | ICL-best k>1 %.0f%% (mean %.1f) | p_exceed <= .05 in %d\n",
            scen, n, GMAX, nrow(o), sum(o$fired), 100 * mean(o$fired), mean(o$real_med), sum(o$real_med >= GMAX),
            100 * mean(o$real_best > 1), mean(o$real_best), 100 * mean(o$real_icl_best > 1, na.rm = TRUE), mean(o$real_icl_best, na.rm = TRUE),
            sum(o$p_exceed <= .05)))
cat("=== FPR RECALIBRATION DONE ===\n")
