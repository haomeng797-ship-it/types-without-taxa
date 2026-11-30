# 18_demo_four_types.R -- tutorial Example 1: four groups built into the data.
# Four equally weighted groups with identical N(0, 1) margins on all five variables. The groups
# differ only in how the traits go together: the correlation in pair (1, 2) and in pair (3, 4) is
# +rho or -rho, and the four groups are the four sign patterns (+,+), (+,-), (-,+), (-,-).
# Nothing about the groups shows in any histogram; it shows only in the joint structure.
# (A first design with groups separated in their means was abandoned after a pilot; see the
# design note DESIGN_NOTE_SIMS_2026-10.md and R/18b_pilot_designs.R.)
# The pipeline is the tutorial's: Mclust(x, G = 1:10), statistic = the BIC-selected count.
# Twins: matchednull (CRAN 0.2.1), Gaussian copula, R twins, seeded.
# Also recorded: the adjusted Rand index of the BIC solution against the true groups, and the
# oracle ARI of classifying with the true parameters, the ceiling any method could reach.
# Env: P2 (phase-2 dir, output goes to P2/out), RHO (0.70), N (2000), R (200),
#      SEEDS ("41000001,41000002,41000003"), WORKERS (8).
suppressMessages({library(mclust); library(matchednull); library(diptest); library(future)})
P2 <- Sys.getenv("P2"); if (P2 == "") P2 <- "."
rho <- as.numeric(Sys.getenv("RHO", "0.70")); n <- as.integer(Sys.getenv("N", "2000")); p <- 5L
R <- as.integer(Sys.getenv("R", "200"))
seeds <- as.integer(strsplit(Sys.getenv("SEEDS", "41000001,41000002,41000003"), ",")[[1]])
workers <- as.integer(Sys.getenv("WORKERS", "8"))
plan(multisession, workers = workers)

gen_dep4 <- function(n, rho, seed) {
  set.seed(seed); z <- sample(4, n, replace = TRUE)
  X <- matrix(rnorm(n * p), n, p)
  Lp <- chol(matrix(c(1, rho, rho, 1), 2)); Lm <- chol(matrix(c(1, -rho, -rho, 1), 2))
  s12 <- c(1, 1, -1, -1); s34 <- c(1, -1, 1, -1)
  for (g in 1:4) { i <- z == g
    X[i, 1:2] <- X[i, 1:2] %*% (if (s12[g] > 0) Lp else Lm)
    X[i, 3:4] <- X[i, 3:4] %*% (if (s34[g] > 0) Lp else Lm) }
  list(X = X, z = z)
}
ld2 <- function(x, r) { q <- (x[, 1]^2 - 2 * r * x[, 1] * x[, 2] + x[, 2]^2) / (1 - r^2)
  -log(2 * pi) - 0.5 * log(1 - r^2) - 0.5 * q }
oracle_ari <- function(X, z, rho) {
  sg <- rbind(c(1, 1), c(1, -1), c(-1, 1), c(-1, -1))
  L <- sapply(1:4, function(g) ld2(X[, 1:2], sg[g, 1] * rho) + ld2(X[, 3:4], sg[g, 2] * rho))
  adjustedRandIndex(max.col(L), z)
}
pick_k <- function(d) Mclust(d, G = 1:10, verbose = FALSE)$G

out <- list()
tag <- sprintf("dep4_rho%.2f_n%d_R%d", rho, n, R)
for (s in seeds) {
  t0 <- Sys.time()
  dat <- gen_dep4(n, rho, s); X <- dat$X
  dips <- apply(X, 2, function(v) dip.test(v)$p.value)
  fit <- Mclust(X, G = 1:10, verbose = FALSE)
  ari <- adjustedRandIndex(fit$classification, dat$z)
  ic <- mclustICL(X, G = 1:10, verbose = FALSE)
  icl_k <- as.integer(which(ic == max(ic, na.rm = TRUE), arr.ind = TRUE)[1, 1])
  set.seed(s)
  res <- matched_null_test(X, pick_k, R = R, parallel = TRUE)
  verdict <- if (res$real > res$interval[2]) "exceeds" else if (res$within) "within" else "below"
  rec <- list(seed = s, rho = rho, n = n, p = p, R = R, real = res$real, null_values = res$null,
              interval = res$interval, p = res$p_exceed, verdict = verdict, bic_model = fit$modelName,
              ari = ari, oracle_ari = oracle_ari(X, dat$z, rho), icl_k = icl_k, dip_p = dips,
              cor12 = cor(X[, 1], X[, 2]), cor34 = cor(X[, 3], X[, 4]),
              secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  out[[as.character(s)]] <- rec
  saveRDS(out, file.path(P2, "out", paste0("demo_four_types_", tag, ".rds")))
  cat(sprintf("seed %d | rho=%.2f n=%d R=%d | real k=%s (%s, ARI %.2f, oracle %.2f) | twins: %s | interval [%s, %s] | p=%.4f | %s | ICL k=%d | dip p: %s | %.0fs\n",
              s, rho, n, R, format(res$real), fit$modelName, ari, rec$oracle_ari,
              paste(names(table(res$null)), table(res$null), sep = ":", collapse = " "),
              format(res$interval[1]), format(res$interval[2]), res$p_exceed, verdict, icl_k,
              paste(sprintf("%.2f", dips), collapse = " "), rec$secs))
}
cat("=== DEMO FOUR TYPES DONE ===\n")
