# 19_icl_calibration.R -- an ICL column for the false-positive calibration (Table 1).
# Regenerates the same 200 typeless datasets as 14_fpr_calibration.R from the archived seeds
# (31000000 + m) and records the number of components ICL selects: icl_k is the G of the model with
# the highest ICL over the 14 covariance models and G = 1:10, the analogue of bic_k in Table 1;
# icl_med is the median ICL-selected G across the 14 models, the analogue of the test statistic.
# bic_k is recomputed and must match the archived value for every dataset (reproduction check).
# Env: P2 (phase-2 dir), M (100), NC (cores).
suppressMessages({library(mclust); library(parallel)})
P2 <- Sys.getenv("P2"); if (P2 == "") P2 <- "."
M <- as.integer(Sys.getenv("M", "100")); n <- 2000L
NC <- as.integer(Sys.getenv("NC", max(1L, detectCores() - 2L)))
models <- c("EII","VII","EEI","VEI","EVI","VVI","EEE","EVE","VEE","VVE","EEV","VEV","EVV","VVV")
d <- as.matrix(read.table(file.path(P2, "data", "conf_NEO120_domain.csv"), sep = ",", header = FALSE))
set.seed(20260620); C <- cor(d[sample(nrow(d), 8000), ]); Lc <- chol(C); p <- ncol(C)
skew_margins <- function(Z) { U <- pnorm(Z)
  X <- cbind(qchisq(U[,1], df = 3), qchisq(U[,2], df = 5), qbeta(U[,3], 2, 5), qchisq(U[,4], df = 4), U[,5]^2)
  scale(X) }
bic_k <- function(x) { perm <- sapply(models, function(mm) {
    r <- tryCatch(Mclust(x, G = 1:10, modelNames = mm, verbose = FALSE), error = function(e) NULL)
    if (is.null(r) || is.null(r$BIC)) return(c(k = NA, bb = NA))
    B <- as.numeric(r$BIC[, 1]); c(k = which.max(B), bb = max(B, na.rm = TRUE)) })
  unname(perm["k", which.max(perm["bb", ])]) }
icl_both <- function(x) { perm <- sapply(models, function(mm) {
    r <- tryCatch(mclustICL(x, G = 1:10, modelNames = mm, verbose = FALSE), error = function(e) NULL)
    if (is.null(r)) return(c(k = NA, v = NA))
    v <- as.numeric(r[, 1]); if (all(is.na(v))) c(k = NA, v = NA) else c(k = which.max(v), v = max(v, na.rm = TRUE)) })
  c(icl_k = unname(perm["k", which.max(perm["v", ])]), icl_med = median(perm["k", ], na.rm = TRUE)) }
arch <- readRDS(file.path(P2, "out", "fpr_calibration.rds"))
run_scenario <- function(name) {
  rows <- mclapply(1:M, function(m) {
    set.seed(31000000 + m); Z <- matrix(rnorm(n * p), n, p) %*% Lc
    X <- if (name == "gauss") Z else skew_margins(Z)
    kb <- bic_k(X); ic <- icl_both(X)
    a0 <- arch$bic_k[arch$scenario == name & arch$m == m]
    data.frame(scenario = name, m = m, bic_k = kb, bic_k_archived = a0, reproduced = identical(as.integer(kb), as.integer(a0)),
               icl_k = ic[["icl_k"]], icl_med = ic[["icl_med"]]) }, mc.cores = NC)
  do.call(rbind, rows) }
acc <- list()
for (sc in c("gauss", "skew")) {
  t0 <- Sys.time(); acc[[sc]] <- run_scenario(sc)
  saveRDS(do.call(rbind, acc), file.path(P2, "out", "icl_calibration.rds"))
  o <- acc[[sc]]
  cat(sprintf("%-6s M=%d | bic_k reproduced: %d/%d | BIC k>1: %.0f%% (mean %.1f) | ICL k>1: %.0f%% (mean %.1f) | ICL median k>1: %.0f%% (mean %.1f) | %.0f min\n",
              sc, nrow(o), sum(o$reproduced), nrow(o), 100*mean(o$bic_k > 1), mean(o$bic_k),
              100*mean(o$icl_k > 1, na.rm = TRUE), mean(o$icl_k, na.rm = TRUE),
              100*mean(o$icl_med > 1, na.rm = TRUE), mean(o$icl_med, na.rm = TRUE),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
cat("=== ICL CALIBRATION DONE ===\n")
