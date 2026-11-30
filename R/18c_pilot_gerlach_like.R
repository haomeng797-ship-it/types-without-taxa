# 18c_pilot_gerlach_like.R -- PILOT ONLY (logged in the design note): would four mean-profile types
# like those reported by Gerlach et al. (2018) be detected? Four equally weighted normal components
# whose centers are the type profiles read from their Fig. 2d (Z scores on N, E, O, A, C) and whose
# within-type standard deviations are the error bars of that figure (diagonal covariance).
# Values are read off the published figure to about 0.05 and are an approximation, not their data.
suppressMessages({library(mclust); library(matchednull); library(diptest); library(parallel)})
P2 <- Sys.getenv("P2"); if (P2 == "") P2 <- "."
R <- as.integer(Sys.getenv("R", "20")); NC <- as.integer(Sys.getenv("NC", "8"))
ns <- as.integer(strsplit(Sys.getenv("NS", "1000,2000"), ",")[[1]])
models <- c("EII","VII","EEI","VEI","EVI","VVI","EEE","EVE","VEE","VVE","EEV","VEV","EVV","VVV")
#            N      E      O      A      C
mu <- rbind(average      = c( 0.55,  0.50, -0.60,  0.25,  0.25),
            self_centred = c(-0.20,  0.70, -0.72, -0.55, -0.45),
            reserved     = c(-0.53, -0.05, -0.75,  0.12,  0.20),
            role_model   = c(-0.68,  0.52,  0.22,  0.62,  0.78))
sdv <- rbind(average      = c(0.72, 0.65, 0.65, 0.72, 0.78),
             self_centred = c(0.80, 0.75, 0.80, 0.80, 0.85),
             reserved     = c(0.62, 0.65, 0.65, 0.70, 0.70),
             role_model   = c(0.65, 0.60, 0.70, 0.60, 0.65))
gen <- function(n, seed) { set.seed(seed); z <- sample(4, n, replace = TRUE)
  X <- mu[z, ] + matrix(rnorm(n * 5), n, 5) * sdv[z, ]; list(X = X, z = z) }
oracle <- function(X, z) { L <- sapply(1:4, function(g) rowSums(dnorm(t((t(X) - mu[g, ]) / sdv[g, ]), log = TRUE) - log(rep(sdv[g, ], each = nrow(X)))))
  zh <- max.col(L); c(ari = adjustedRandIndex(zh, z), acc = mean(zh == z)) }
fit_all <- function(x) { perm <- sapply(models, function(mm) {
    r <- tryCatch(Mclust(x, G = 1:10, modelNames = mm, verbose = FALSE), error = function(e) NULL)
    if (is.null(r) || is.null(r$BIC)) return(c(k = NA, bb = NA))
    B <- as.numeric(r$BIC[, 1]); c(k = which.max(B), bb = max(B, na.rm = TRUE)) })
  c(best = unname(perm["k", which.max(perm["bb", ])]), med = median(perm["k", ], na.rm = TRUE)) }
seed <- 43000001L; out <- list()
for (n in ns) {
  t0 <- Sys.time(); d <- gen(n, seed); X <- d$X
  real <- fit_all(X); fb <- Mclust(X, G = 1:10, verbose = FALSE); orc <- oracle(X, d$z)
  dips <- apply(X, 2, function(v) dip.test(v)$p.value)
  tw <- do.call(rbind, mclapply(1:R, function(r) { set.seed(seed + r); fit_all(copula_null(X)) }, mc.cores = NC))
  out[[as.character(n)]] <- list(n = n, real = real, model = fb$modelName, ari = adjustedRandIndex(fb$classification, d$z),
                                 oracle = orc, dips = dips, twins = tw, cor = round(cor(X), 2))
  saveRDS(out, file.path(P2, "out", "pilot_gerlach_like.rds"))
  cat(sprintf("n=%d | data: best G=%d (%s, ARI %.2f; oracle ARI %.2f, acc %.2f), median G=%.1f | twins best: %s | twins median: %s | dip p: %s | %.0fs\n",
              n, real[["best"]], fb$modelName, adjustedRandIndex(fb$classification, d$z), orc[["ari"]], orc[["acc"]], real[["med"]],
              paste(names(table(tw[, "best"])), table(tw[, "best"]), sep = ":", collapse = " "),
              paste(names(table(tw[, "med"])), table(tw[, "med"]), sep = ":", collapse = " "),
              paste(sprintf("%.2f", dips), collapse = " "), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
cat("=== PILOT GERLACH-LIKE DONE ===\n")
