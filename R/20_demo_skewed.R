# 20_demo_skewed.R -- tutorial Example 2: skewed data with no groups.
# A Gaussian copula with equal correlations of .3 and five skewed margins (chi-square with 3, 5 and
# 4 df, beta(2, 5), and a squared uniform), the same transforms as the skewed scenario of the
# false-positive calibration (14_fpr_calibration.R). There are no groups by construction. BIC
# selection on such data reports several components (Bauer & Curran, 2003); the question is
# whether the twins, which keep the same skewed margins, report as many.
# The pipeline is the tutorial's: Mclust(x, G = 1:10), statistic = the BIC-selected count.
# Env: P2 (phase-2 dir, output to P2/out), N (2000), R (200), SEEDS ("42000001,42000002,42000003"),
#      WORKERS (8).
suppressMessages({library(mclust); library(matchednull); library(diptest); library(future)})
P2 <- Sys.getenv("P2"); if (P2 == "") P2 <- "."
n <- as.integer(Sys.getenv("N", "2000")); R <- as.integer(Sys.getenv("R", "200"))
seeds <- as.integer(strsplit(Sys.getenv("SEEDS", "42000001,42000002,42000003"), ",")[[1]])
workers <- as.integer(Sys.getenv("WORKERS", "8"))
plan(multisession, workers = workers)

gen_skew <- function(n, seed) {
  set.seed(seed)
  S <- matrix(.3, 5, 5); diag(S) <- 1
  u <- pnorm(matrix(rnorm(n * 5), n, 5) %*% chol(S))
  cbind(qchisq(u[, 1], 3), qchisq(u[, 2], 5), qbeta(u[, 3], 2, 5), qchisq(u[, 4], 4), u[, 5]^2)
}
pick_k <- function(d) Mclust(d, G = 1:10, verbose = FALSE)$G

out <- list(); tag <- sprintf("n%d_R%d", n, R)
for (s in seeds) {
  t0 <- Sys.time(); X <- gen_skew(n, s)
  dips <- apply(X, 2, function(v) dip.test(v)$p.value)
  fit <- Mclust(X, G = 1:10, verbose = FALSE)
  ic <- mclustICL(X, G = 1:10, verbose = FALSE)
  icl_k <- as.integer(which(ic == max(ic, na.rm = TRUE), arr.ind = TRUE)[1, 1])
  set.seed(s)
  res <- matched_null_test(X, pick_k, R = R, parallel = TRUE)
  verdict <- if (res$real > res$interval[2]) "exceeds" else if (res$within) "within" else "below"
  rec <- list(seed = s, n = n, R = R, real = res$real, null_values = res$null, interval = res$interval,
              p = res$p_exceed, verdict = verdict, bic_model = fit$modelName, icl_k = icl_k,
              skew = apply(X, 2, function(v) mean((v - mean(v))^3) / sd(v)^3), dip_p = dips,
              secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  out[[as.character(s)]] <- rec
  saveRDS(out, file.path(P2, "out", paste0("demo_skewed_", tag, ".rds")))
  cat(sprintf("seed %d | n=%d R=%d | real k=%s (%s) | twins: %s | interval [%s, %s] | p=%.4f | %s | ICL k=%d | skew: %s | dip p: %s | %.0fs\n",
              s, n, R, format(res$real), fit$modelName,
              paste(names(table(res$null)), table(res$null), sep = ":", collapse = " "),
              format(res$interval[1]), format(res$interval[2]), res$p_exceed, verdict, icl_k,
              paste(sprintf("%.2f", rec$skew), collapse = " "), paste(sprintf("%.2f", dips), collapse = " "), rec$secs))
}
cat("=== DEMO SKEWED DONE ===\n")
