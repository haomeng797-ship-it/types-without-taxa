# 28_fpr_generators.R -- 26_fpr_two_statistics.R with a choice of twin generator (GEN, see gen_twin.R) and of margins
# (MARG = "table1": the skewed margins of Table 1; MARG = "lognormal": exp of each normal variable). Same data and twin seeds as 26.
# Env: P2, GEN (normal_scores), MARG (table1), N (500), GMAX (10), M (100), R (200), NC (10), BLOCK (10).
# (from 26:)
# the median count over the fourteen covariance models (the statistic of Table 1) and the count of the
# single best model by BIC (what pick_k() in the tutorial returns). Same datasets and twins as
# 22_fpr_recalibration.R (data seed 31000000 + m, twin seed 31000000 + m * 1000 + r), so the median
# results must reproduce the archived run. Rule for both: data above the .975 quantile of the twins.
# Env: P2, N (500), GMAX (10), M (100), R (200), NC (10), BLOCK (10).
suppressMessages({library(mclust); library(parallel)})
P2 <- Sys.getenv("P2"); stopifnot(nzchar(P2)); n <- as.integer(Sys.getenv("N", "500"))
GMAX <- as.integer(Sys.getenv("GMAX", "10")); M <- as.integer(Sys.getenv("M", "100"))
R <- as.integer(Sys.getenv("R", "200")); NC <- as.integer(Sys.getenv("NC", "10")); BLOCK <- as.integer(Sys.getenv("BLOCK", "10"))
models <- c("EII","VII","EEI","VEI","EVI","VVI","EEE","EVE","VEE","VVE","EEV","VEV","EVV","VVV")
d <- as.matrix(read.table(file.path(P2, "data", "conf_NEO120_domain.csv"), sep = ",", header = FALSE))
set.seed(20260620); C <- cor(d[sample(nrow(d), 8000), ]); Lc <- chol(C); p <- ncol(C)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "gen_twin.R"))
GEN <- Sys.getenv("GEN", "normal_scores"); MARG <- Sys.getenv("MARG", "table1")
gen_copula_null <- function(dd) gen_twin(dd, GEN)
skew_margins <- function(Z) { if (MARG == "lognormal") return(scale(exp(Z))); U <- pnorm(Z)
  X <- cbind(qchisq(U[,1], df = 3), qchisq(U[,2], df = 5), qbeta(U[,3], 2, 5), qchisq(U[,4], df = 4), U[,5]^2)
  scale(X) }
fit_bic <- function(x) { perm <- sapply(models, function(mm) {
    r <- tryCatch(Mclust(x, G = 1:GMAX, modelNames = mm, verbose = FALSE), error = function(e) NULL)
    if (is.null(r) || is.null(r$BIC)) return(c(k = NA, bb = NA, b1 = NA, k10 = NA, bb10 = NA))
    B <- as.numeric(r$BIC[, 1]); if (all(is.na(B))) c(k = NA, bb = NA, b1 = NA, k10 = NA, bb10 = NA) else
      c(k = which.max(B), bb = max(B, na.rm = TRUE), b1 = B[1], k10 = which.max(B[1:min(10, GMAX)]), bb10 = max(B[1:min(10, GMAX)], na.rm = TRUE)) })
  # with GMAX > 10 the statistics for 1:10 come from the same fits (n <= 2,000: no random subset, BIC for G <= 10 unchanged)
  c(med = median(perm["k", ], na.rm = TRUE), best = unname(perm["k", which.max(perm["bb", ])]),
    dBIC = max(perm["bb", ], na.rm = TRUE) - max(perm["b1", ], na.rm = TRUE), n_na = sum(is.na(perm["k", ])),
    med10 = median(perm["k10", ], na.rm = TRUE), dBIC10 = max(perm["bb10", ], na.rm = TRUE) - max(perm["b1", ], na.rm = TRUE)) }
one <- function(m) { t0 <- Sys.time()
  set.seed(31000000 + m); Z <- matrix(rnorm(n * p), n, p) %*% Lc; X <- skew_margins(Z)
  real <- fit_bic(X)
  nul <- t(sapply(1:R, function(r) { set.seed(31000000 + m * 1000 + r); fit_bic(gen_copula_null(X)) }))
  q <- function(v) unname(quantile(v, .975, na.rm = TRUE)); pe <- function(v, x) (1 + sum(v >= x, na.rm = TRUE)) / (R + 1)
  data.frame(n = n, GMAX = GMAX, m = m, R = R,
    real_med = real[["med"]], q975_med = q(nul[, "med"]), exceeds_med = real[["med"]] > q(nul[, "med"]), p_med = pe(nul[, "med"], real[["med"]]),
    real_best = real[["best"]], q975_best = q(nul[, "best"]), exceeds_best = real[["best"]] > q(nul[, "best"]), p_best = pe(nul[, "best"], real[["best"]]),
    twins_best_min = min(nul[, "best"]), twins_best_max = max(nul[, "best"]), twins_best_at_limit = mean(nul[, "best"] >= GMAX),
    real_dBIC = real[["dBIC"]], dBIC_q95 = unname(quantile(nul[, "dBIC"], .95, na.rm = TRUE)),
    dBIC_exceeds = real[["dBIC"]] > unname(quantile(nul[, "dBIC"], .95, na.rm = TRUE)),
    failed = sum(nul[, "n_na"]) + real[["n_na"]], secs = as.numeric(difftime(Sys.time(), t0, units = "secs")),
    real_med_at_limit = real[["med"]] >= GMAX, twins_med_at_limit = mean(nul[, "med"] >= GMAX, na.rm = TRUE),
    real_med10 = real[["med10"]], q975_med10 = q(nul[, "med10"]), exceeds_med10 = real[["med10"]] > q(nul[, "med10"]),
    real_dBIC10 = real[["dBIC10"]], dBIC_q95_10 = unname(quantile(nul[, "dBIC10"], .95, na.rm = TRUE)),
    dBIC_exceeds10 = real[["dBIC10"]] > unname(quantile(nul[, "dBIC10"], .95, na.rm = TRUE))) }
outfile <- file.path(P2, "out", sprintf("fpr_%s_%s_n%d_G%d_R%d.rds", GEN, MARG, n, GMAX, R))
acc <- if (file.exists(outfile)) readRDS(outfile) else NULL
todo <- setdiff(1:M, if (is.null(acc)) integer(0) else acc$m)
cat(sprintf("[%s, %s] skew n=%d G=1:%d M=%d R=%d NC=%d | already done %d | start %s\n", GEN, MARG, n, GMAX, M, R, NC, M - length(todo), format(Sys.time(), "%Y-%m-%d %H:%M")))
for (blk in split(todo, ceiling(seq_along(todo) / BLOCK))) {
  rows <- mclapply(blk, one, mc.cores = NC); acc <- rbind(acc, do.call(rbind, rows)); saveRDS(acc, outfile)
  cat(sprintf("  done %d/%d | median statistic exceeds %d | best-model statistic exceeds %d | dBIC exceeds %d | %s\n",
              nrow(acc), M, sum(acc$exceeds_med), sum(acc$exceeds_best), sum(acc$dBIC_exceeds), format(Sys.time(), "%m-%d %H:%M")))
  if (GMAX > 10) cat(sprintf("    1:10 from the same fits: median exceeds %d | dBIC exceeds %d | twins' median count at 1:%d limit, mean share %.2f\n",
              sum(acc$exceeds_med10), sum(acc$dBIC_exceeds10), GMAX, mean(acc$twins_med_at_limit))) }
cat(sprintf("=== TWO-STATISTIC CALIBRATION DONE n=%d G=1:%d R=%d | median %d/%d | best %d/%d | dBIC %d/%d ===\n", n, GMAX, R,
            sum(acc$exceeds_med), nrow(acc), sum(acc$exceeds_best), nrow(acc), sum(acc$dBIC_exceeds), nrow(acc)))
