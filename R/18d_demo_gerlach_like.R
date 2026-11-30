# 18d_demo_gerlach_like.R -- tutorial Example 1: four types shaped like those reported by
# Gerlach et al. (2018). Four equally weighted normal components whose centers are the type profiles
# read from their Fig. 2d (Z scores on N, E, O, A, C, read to about 0.05) and whose within-type
# standard deviations are that figure's error bars (diagonal covariance). The values approximate
# the published figure; they are not the authors' data.
# Pipeline: Mclust(x, G = 1:10), statistic = the BIC-selected count. Twins: matchednull 0.2.1.
# Env: P2, N (4000), R (200), SEEDS ("43000001,43000002,43000003"), WORKERS (10).
suppressMessages({library(mclust); library(matchednull); library(diptest); library(future)})
P2 <- Sys.getenv("P2"); if (P2 == "") P2 <- "."
n <- as.integer(Sys.getenv("N", "4000")); R <- as.integer(Sys.getenv("R", "200"))
seeds <- as.integer(strsplit(Sys.getenv("SEEDS", "43000001,43000002,43000003"), ",")[[1]])
plan(multisession, workers = as.integer(Sys.getenv("WORKERS", "10")))
#            N      E      O      A      C
mu <- rbind(average      = c( 0.55,  0.50, -0.60,  0.25,  0.25),
            self_centred = c(-0.20,  0.70, -0.72, -0.55, -0.45),
            reserved     = c(-0.53, -0.05, -0.75,  0.12,  0.20),
            role_model   = c(-0.68,  0.52,  0.22,  0.62,  0.78))
sdv <- rbind(average      = c(0.72, 0.65, 0.65, 0.72, 0.78),
             self_centred = c(0.80, 0.75, 0.80, 0.80, 0.85),
             reserved     = c(0.62, 0.65, 0.65, 0.70, 0.70),
             role_model   = c(0.65, 0.60, 0.70, 0.60, 0.65))
gen <- function(n) { z <- sample(4, n, replace = TRUE)
  list(X = mu[z, ] + matrix(rnorm(n * 5), n, 5) * sdv[z, ], z = z) }
oracle <- function(X, z) { L <- sapply(1:4, function(g) rowSums(dnorm(t((t(X) - mu[g, ]) / sdv[g, ]), log = TRUE) - log(rep(sdv[g, ], each = nrow(X)))))
  zh <- max.col(L); c(ari = adjustedRandIndex(zh, z), acc = mean(zh == z)) }
pick_k <- function(d) Mclust(d, G = 1:10, verbose = FALSE)$G
out <- list()
for (s in seeds) {
  t0 <- Sys.time(); set.seed(s); d <- gen(n); X <- d$X
  dips <- apply(X, 2, function(v) dip.test(v)$p.value)
  fit <- Mclust(X, G = 1:10, verbose = FALSE); ari <- adjustedRandIndex(fit$classification, d$z); orc <- oracle(X, d$z)
  ic <- mclustICL(X, G = 1:10, verbose = FALSE); icl_k <- as.integer(which(ic == max(ic, na.rm = TRUE), arr.ind = TRUE)[1, 1])
  set.seed(s); res <- matched_null_test(X, pick_k, R = R, parallel = TRUE)
  verdict <- if (res$real > res$interval[2]) "exceeds" else if (res$within) "within" else "below"
  out[[as.character(s)]] <- list(seed = s, n = n, R = R, real = res$real, null_values = res$null, interval = res$interval,
    p = res$p_exceed, verdict = verdict, bic_model = fit$modelName, ari = ari, oracle = orc, icl_k = icl_k, dip_p = dips,
    cor = cor(X), secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  saveRDS(out, file.path(P2, "out", sprintf("demo_gerlach_like_n%d_R%d.rds", n, R)))
  cat(sprintf("seed %d | n=%d R=%d | data k=%s (%s, ARI %.2f; oracle ARI %.2f, acc %.2f) | twins: %s | interval [%s, %s] | p=%.4f | %s | ICL k=%d | dip p: %s | %.0fs\n",
    s, n, R, format(res$real), fit$modelName, ari, orc[["ari"]], orc[["acc"]],
    paste(names(table(res$null)), table(res$null), sep = ":", collapse = " "),
    format(res$interval[1]), format(res$interval[2]), res$p_exceed, verdict, icl_k,
    paste(sprintf("%.2f", dips), collapse = " "), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
cat("=== DEMO GERLACH-LIKE DONE ===\n")
