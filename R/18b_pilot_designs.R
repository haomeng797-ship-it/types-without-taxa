# 18b_pilot_designs.R -- PILOT ONLY (logged in the design note): compare candidate designs for the
# tutorial's four-group example on one dataset each, with a small number of twins.
#   corners: four components with means on the corners of a square in dims 1-2 (side 2a), sd 1.
#   dep4:    four components with identical N(0, 1) margins; group = sign pattern of the correlation
#            rho in pair (1, 2) and pair (3, 4): (+, +), (+, -), (-, +), (-, -).
# For each candidate: BIC-best G over the 14 covariance models (the tutorial pipeline) and the
# 14-model median G (the manuscript's statistic), dip p per margin, and both statistics on R twins.
suppressMessages({library(mclust); library(matchednull); library(diptest); library(parallel)})
P2 <- Sys.getenv("P2"); if (P2 == "") P2 <- "."
R <- as.integer(Sys.getenv("R", "20")); NC <- as.integer(Sys.getenv("NC", "3")); p <- 5L
models <- c("EII","VII","EEI","VEI","EVI","VVI","EEE","EVE","VEE","VVE","EEV","VEV","EVV","VVV")

fit_all <- function(x) {
  perm <- sapply(models, function(mm) {
    r <- tryCatch(Mclust(x, G = 1:10, modelNames = mm, verbose = FALSE), error = function(e) NULL)
    if (is.null(r) || is.null(r$BIC)) return(c(k = NA, bb = NA))
    B <- as.numeric(r$BIC[, 1]); c(k = which.max(B), bb = max(B, na.rm = TRUE)) })
  list(best = unname(perm["k", which.max(perm["bb", ])]), best_model = models[which.max(perm["bb", ])],
       med = median(perm["k", ], na.rm = TRUE))
}
gen_corners <- function(n, a, seed) { set.seed(seed); z <- sample(4, n, TRUE)
  ctr <- rbind(c(a, a), c(a, -a), c(-a, a), c(-a, -a)); X <- matrix(rnorm(n * p), n, p)
  X[, 1:2] <- X[, 1:2] + ctr[z, ]; list(X = X, z = z) }
gen_dep4 <- function(n, rho, seed) { set.seed(seed); z <- sample(4, n, TRUE)
  X <- matrix(rnorm(n * p), n, p)
  Lp <- chol(matrix(c(1, rho, rho, 1), 2)); Lm <- chol(matrix(c(1, -rho, -rho, 1), 2))
  s12 <- c(1, 1, -1, -1)[z]; s34 <- c(1, -1, 1, -1)[z]
  for (g in 1:4) { i <- z == g
    X[i, 1:2] <- X[i, 1:2] %*% (if (s12[which(i)[1]] > 0) Lp else Lm)
    X[i, 3:4] <- X[i, 3:4] %*% (if (s34[which(i)[1]] > 0) Lp else Lm) }
  list(X = X, z = z) }

cands <- list(
  list(name = "corners a=1.0", n = 2000L, gen = function(s) gen_corners(2000L, 1.0, s)),
  list(name = "corners a=1.2", n = 2000L, gen = function(s) gen_corners(2000L, 1.2, s)),
  list(name = "corners a=1.5", n = 2000L, gen = function(s) gen_corners(2000L, 1.5, s)),
  list(name = "dep4 rho=.70 n=2000", n = 2000L, gen = function(s) gen_dep4(2000L, 0.70, s)),
  list(name = "dep4 rho=.85 n=2000", n = 2000L, gen = function(s) gen_dep4(2000L, 0.85, s)),
  list(name = "dep4 rho=.85 n=4000", n = 4000L, gen = function(s) gen_dep4(4000L, 0.85, s)))
seed <- 41000001L
out <- list()
for (cd in cands) {
  t0 <- Sys.time(); dat <- cd$gen(seed); X <- dat$X
  dips <- apply(X, 2, function(v) dip.test(v)$p.value)
  real <- fit_all(X)
  fitb <- Mclust(X, G = 1:10, verbose = FALSE); ari <- adjustedRandIndex(fitb$classification, dat$z)
  tw <- mclapply(1:R, function(r) { set.seed(seed + r); f <- fit_all(copula_null(X)); c(f$best, f$med) }, mc.cores = NC)
  tw <- do.call(rbind, tw)
  rec <- list(name = cd$name, real_best = real$best, real_model = real$best_model, real_med = real$med, ari = ari,
              dip_p = dips, twin_best = tw[, 1], twin_med = tw[, 2],
              secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  out[[cd$name]] <- rec
  saveRDS(out, file.path(P2, "out", "pilot_designs.rds"))
  cat(sprintf("%-22s | real: best G=%d (%s, ARI %.2f), median G=%.1f | twins best: %s | twins median: %s | dip p: %s | %.0fs\n",
              cd$name, real$best, real$best_model, ari, real$med,
              paste(names(table(tw[, 1])), table(tw[, 1]), sep = ":", collapse = " "),
              paste(names(table(tw[, 2])), table(tw[, 2]), sep = ":", collapse = " "),
              paste(sprintf("%.2f", dips), collapse = " "), rec$secs))
}
cat("=== PILOT DESIGNS DONE ===\n")
