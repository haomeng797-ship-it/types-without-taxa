# 21_pilot_ceiling.R -- PILOT ONLY (logged in the design note): does the false-positive calibration of
# the count test on skewed typeless data survive when the search range does not cap the count?
# In the archived calibration (14_fpr_calibration.R, G = 1:10, n = 2000) the twins' 97.5th percentile
# equals 10 in all 100 skewed datasets, so an exceedance was impossible by construction.
# This script regenerates the same skewed typeless datasets (same seeds, same transforms, same
# NEO-120 correlation matrix) and repeats the comparison with a chosen n and search range GMAX.
# Statistic: the 14-model median BIC-selected count (as in Table 1); the BIC-best count is recorded too.
# Env: P2, N (2000), GMAX (10), MS ("1:8": dataset indices), R (0 = data only; >0 = twins), NC.
suppressMessages({library(mclust); library(parallel)})
P2 <- Sys.getenv("P2"); if (P2 == "") P2 <- "."
n <- as.integer(Sys.getenv("N", "2000")); GMAX <- as.integer(Sys.getenv("GMAX", "10"))
ms <- eval(parse(text = Sys.getenv("MS", "1:8"))); R <- as.integer(Sys.getenv("R", "0"))
NC <- as.integer(Sys.getenv("NC", "8")); TAG <- Sys.getenv("TAG", "pilot")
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
counts <- function(x) { perm <- sapply(models, function(mm) {
    r <- tryCatch(Mclust(x, G = 1:GMAX, modelNames = mm, verbose = FALSE), error = function(e) NULL)
    if (is.null(r) || is.null(r$BIC)) return(c(k = NA, bb = NA))
    B <- as.numeric(r$BIC[, 1]); if (all(is.na(B))) c(k = NA, bb = NA) else c(k = which.max(B), bb = max(B, na.rm = TRUE)) })
  c(med = median(perm["k", ], na.rm = TRUE), best = unname(perm["k", which.max(perm["bb", ])]),
    at_cap = sum(perm["k", ] == GMAX, na.rm = TRUE)) }
t0 <- Sys.time()
rows <- mclapply(ms, function(m) {
  set.seed(31000000 + m); Z <- matrix(rnorm(n * p), n, p) %*% Lc; X <- skew_margins(Z)
  cr <- counts(X)
  if (R > 0) {
    nul <- t(sapply(1:R, function(r) { set.seed(31000000 + m * 1000 + r); counts(gen_copula_null(X)) }))
    q <- quantile(nul[, "med"], .975, na.rm = TRUE)
    data.frame(m = m, n = n, GMAX = GMAX, real_med = cr[["med"]], real_best = cr[["best"]], real_models_at_cap = cr[["at_cap"]],
               null975 = q, null_med_mean = mean(nul[, "med"]), null_med_at_cap = mean(nul[, "med"] >= GMAX),
               fired = cr[["med"]] > q, p_exceed = (1 + sum(nul[, "med"] >= cr[["med"]])) / (R + 1))
  } else data.frame(m = m, n = n, GMAX = GMAX, real_med = cr[["med"]], real_best = cr[["best"]], real_models_at_cap = cr[["at_cap"]])
}, mc.cores = NC)
out <- do.call(rbind, rows)
saveRDS(out, file.path(P2, "out", sprintf("pilot_ceiling_%s_n%d_G%d_R%d.rds", TAG, n, GMAX, R)))
print(out, row.names = FALSE)
cat(sprintf("n=%d GMAX=%d R=%d | datasets=%d | real median count: mean %.2f, at cap in %d | %s | %.1f min\n", n, GMAX, R, nrow(out),
            mean(out$real_med), sum(out$real_med >= GMAX),
            if (R > 0) sprintf("fired %d/%d, null975 at cap in %d", sum(out$fired), nrow(out), sum(out$null975 >= GMAX)) else "data only",
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))
