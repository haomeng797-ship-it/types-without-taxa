# 28b_fpr_dataset_with_time_limit.R -- one dataset of 28_fpr_generators.R with a time limit on every mclust fit.
# In the run of 2026-12-04 (GEN = normal_scores, MARG = table1) one fit of dataset 77 did not terminate: the M-step of
# model VVE iterated for 14 hours. Here every fit runs in a forked process, and a fit that has not returned after
# LIMIT seconds (300; a fit of 500 cases takes a few seconds) is stopped and counted as a failed fit, exactly as a fit
# that returns an error. Seeds, data, and twins are those of 28. Env: P2, GEN, MARG, N, GMAX, R, MS (datasets), LIMIT.
suppressMessages({library(mclust); library(parallel)})
P2 <- Sys.getenv("P2"); stopifnot(nzchar(P2)); n <- as.integer(Sys.getenv("N", "500"))
GMAX <- as.integer(Sys.getenv("GMAX", "10")); R <- as.integer(Sys.getenv("R", "200")); LIMIT <- as.numeric(Sys.getenv("LIMIT", "300"))
MS <- as.integer(strsplit(Sys.getenv("MS"), ",")[[1]])
models <- c("EII","VII","EEI","VEI","EVI","VVI","EEE","EVE","VEE","VVE","EEV","VEV","EVV","VVV")
d <- as.matrix(read.table(file.path(P2, "data", "conf_NEO120_domain.csv"), sep = ",", header = FALSE))
set.seed(20260620); C <- cor(d[sample(nrow(d), 8000), ]); Lc <- chol(C); p <- ncol(C)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "gen_twin.R"))
GEN <- Sys.getenv("GEN", "normal_scores"); MARG <- Sys.getenv("MARG", "table1")
gen_copula_null <- function(dd) gen_twin(dd, GEN)
skew_margins <- function(Z) { if (MARG == "lognormal") return(scale(exp(Z))); U <- pnorm(Z)
  X <- cbind(qchisq(U[,1], df = 3), qchisq(U[,2], df = 5), qbeta(U[,3], 2, 5), qchisq(U[,4], df = 4), U[,5]^2)
  scale(X) }
stopped <- character(0)
limited <- function(x, mm, tag) { j <- mcparallel(tryCatch(Mclust(x, G = 1:GMAX, modelNames = mm, verbose = FALSE)$BIC[, 1], error = function(e) NULL))
  r <- mccollect(j, wait = FALSE, timeout = LIMIT)
  if (is.null(r)) { tools::pskill(j$pid, tools::SIGKILL); mccollect(j, wait = TRUE); stopped <<- c(stopped, paste(tag, mm)); cat("  stopped after", LIMIT, "s:", tag, mm, "\n"); return(NULL) }
  r[[1]] }
fit_bic <- function(x, tag) { force(x)   # the twin must be generated here, in this process and with the seed just set, and not inside a fork
  perm <- sapply(models, function(mm) { B <- limited(x, mm, tag)
    if (is.null(B) || inherits(B, "try-error")) return(c(k = NA, bb = NA, b1 = NA, k10 = NA, bb10 = NA))
    B <- as.numeric(B); if (all(is.na(B))) c(k = NA, bb = NA, b1 = NA, k10 = NA, bb10 = NA) else
      c(k = which.max(B), bb = max(B, na.rm = TRUE), b1 = B[1], k10 = which.max(B[1:min(10, GMAX)]), bb10 = max(B[1:min(10, GMAX)], na.rm = TRUE)) })
  c(med = median(perm["k", ], na.rm = TRUE), best = unname(perm["k", which.max(perm["bb", ])]),
    dBIC = max(perm["bb", ], na.rm = TRUE) - max(perm["b1", ], na.rm = TRUE), n_na = sum(is.na(perm["k", ])),
    med10 = median(perm["k10", ], na.rm = TRUE), dBIC10 = max(perm["bb10", ], na.rm = TRUE) - max(perm["b1", ], na.rm = TRUE)) }
one <- function(m) { t0 <- Sys.time()
  set.seed(31000000 + m); Z <- matrix(rnorm(n * p), n, p) %*% Lc; X <- skew_margins(Z)
  real <- fit_bic(X, sprintf("dataset %d data", m))
  nul <- t(sapply(1:R, function(r) { set.seed(31000000 + m * 1000 + r); fit_bic(gen_copula_null(X), sprintf("dataset %d twin %d", m, r)) }))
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
for (m in MS) { row <- one(m); attr(row, "stopped") <- stopped
  saveRDS(row, file.path(P2, "out", sprintf("fpr_%s_%s_n%d_G%d_R%d_m%03d_limit.rds", GEN, MARG, n, GMAX, R, m)))
  cat(sprintf("dataset %d | median %s vs %.2f exceeds %s | best exceeds %s | dBIC exceeds %s | failed fits %d | %.0fs\n", m, format(row$real_med), row$q975_med,
              row$exceeds_med, row$exceeds_best, row$dBIC_exceeds, row$failed, row$secs)) }
