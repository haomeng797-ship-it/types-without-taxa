# 24_revision_reruns.R -- two simulations repeated with the statistic and the number of twins of the
# worked example: the median BIC-selected count over the fourteen mclust covariance models (G = 1:10),
# 200 twins per dataset, rule = data above the .975 quantile of the twins.
#   (a) four overlapping groups with the profiles of Gerlach et al. (2018, Fig. 2d), n = 8000 and 4000
#       (generator as in 18d_demo_gerlach_like.R, which used the BIC-best count instead of the median);
#   (b) the rotated skew-normal construction of Katahira et al. (2020) and four comparison
#       constructions, n = 500 and 2000 (generators and seed rules as in the September benchmark, which
#       used 3 datasets and 40 twins per cell; replicates 1 to 3 here are those same datasets).
# One file per dataset is written to P2/out/rerun_R1/, so an interrupted run resumes where it stopped.
# Also stored for data and twins: the gain in BIC over one component (best BIC over all models and
# counts minus best one-component BIC).
# Env: P2, NC (10), R (200), REPS ("1:20"), CELLS (comma-separated cell ids, default all, in order).
suppressMessages({library(mclust); library(sn); library(diptest); library(parallel)})
P2 <- Sys.getenv("P2"); if (P2 == "") P2 <- "."
NC <- as.integer(Sys.getenv("NC", "10")); R <- as.integer(Sys.getenv("R", "200"))
reps <- eval(parse(text = Sys.getenv("REPS", "1:20")))
outdir <- file.path(P2, "out", "rerun_R1"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
models <- c("EII","VII","EEI","VEI","EVI","VVI","EEE","EVE","VEE","VVE","EEV","VEV","EVV","VVV")

fit14 <- function(x) { perm <- sapply(models, function(mm) {
    r <- tryCatch(Mclust(x, G = 1:10, modelNames = mm, verbose = FALSE), error = function(e) NULL)
    if (is.null(r) || is.null(r$BIC)) return(c(k = NA, bb = NA, b1 = NA))
    B <- as.numeric(r$BIC[, 1]); if (all(is.na(B))) return(c(k = NA, bb = NA, b1 = NA))
    c(k = which.max(B), bb = max(B, na.rm = TRUE), b1 = B[1]) })
  list(kvec = perm["k", ], med = median(perm["k", ], na.rm = TRUE),
       best_k = unname(perm["k", which.max(perm["bb", ])]), best_model = models[which.max(perm["bb", ])],
       dBIC = max(perm["bb", ], na.rm = TRUE) - max(perm["b1", ], na.rm = TRUE)) }
gen_copula_null <- function(dd) { nn <- nrow(dd); pp <- ncol(dd)
  Cn <- cor(dd); L <- tryCatch(chol(Cn), error = function(e) chol(Cn + diag(1e-6, pp)))
  Z <- matrix(rnorm(nn * pp), nn, pp) %*% L
  m <- matrix(0, nn, pp); for (j in 1:pp) { s <- sort(dd[, j]); m[, j] <- s[rank(Z[, j], ties.method = "first")] }; m }

## (a) overlapping groups ------------------------------------------------------------------------
mu <- rbind(c( 0.55,  0.50, -0.60,  0.25,  0.25), c(-0.20,  0.70, -0.72, -0.55, -0.45),
            c(-0.53, -0.05, -0.75,  0.12,  0.20), c(-0.68,  0.52,  0.22,  0.62,  0.78))
sdv <- rbind(c(0.72, 0.65, 0.65, 0.72, 0.78), c(0.80, 0.75, 0.80, 0.80, 0.85),
             c(0.62, 0.65, 0.65, 0.70, 0.70), c(0.65, 0.60, 0.70, 0.60, 0.65))
gen_overlap <- function(n, seed) { set.seed(seed); z <- sample(4, n, replace = TRUE)
  X <- mu[z, ] + matrix(rnorm(n * 5), n, 5) * sdv[z, ]; attr(X, "z") <- z; X }

## (b) benchmark constructions (as in the September benchmark) -------------------------------------
rot <- function(dat) { th <- -pi/4; Rm <- matrix(c(cos(th), -sin(th), sin(th), cos(th)), 2, 2, byrow = TRUE)
  unname(scale(dat) %*% t(Rm)) }
gen_katahira_rot <- function(n, seed) { set.seed(seed); x1 <- rsn(n = n, dp = c(-1, 1, 4)); x2 <- rsn(n = n, dp = c(-1, 1, -4)); rot(cbind(x1, x2)) }
gen_skew_norot   <- function(n, seed) { set.seed(seed); x1 <- rsn(n = n, dp = c(-1, 1, 4)); x2 <- rsn(n = n, dp = c(-1, 1, -4)); unname(scale(cbind(x1, x2))) }
gen_gauss_rot    <- function(n, seed) { set.seed(seed); rot(cbind(rnorm(n), rnorm(n))) }
gen_sep_clusters <- function(n, seed) { set.seed(seed); lab <- rep(c(0, 1), length.out = n)
  cbind(rnorm(n, mean = ifelse(lab == 0, -3, 3), sd = 1), rnorm(n, 0, 1)) }
gen_dep_types    <- function(n, seed) { set.seed(seed); p <- 5L; rho <- 0.85
  z <- sample(2, n, replace = TRUE); X <- matrix(rnorm(n * p), n, p)
  L1 <- chol(matrix(c(1, rho, rho, 1), 2, 2)); L2 <- chol(matrix(c(1, -rho, -rho, 1), 2, 2))
  i1 <- z == 1; i2 <- z == 2
  X[i1, 1:2] <- X[i1, 1:2] %*% L1; X[i1, 3:4] <- X[i1, 3:4] %*% L1
  X[i2, 1:2] <- X[i2, 1:2] %*% L2; X[i2, 3:4] <- X[i2, 3:4] %*% L2; X }
bench <- list(katahira_rot = gen_katahira_rot, skew_norot = gen_skew_norot, gauss_rot = gen_gauss_rot,
              sep_clusters = gen_sep_clusters, dep_types = gen_dep_types)
bench_n <- c(500L, 2000L); overlap_n <- c(4000L, 8000L)

## cells, in the order they are run ----------------------------------------------------------------
cells <- list()
add <- function(id, make, seed_real, seed_twin) cells[[id]] <<- list(make = make, seed_real = seed_real, seed_twin = seed_twin)
for (ni in 2:1) local({ ni <- ni; n <- overlap_n[ni]
  add(sprintf("overlap_n%d", n), function(r) gen_overlap(n, 43000000L + r),
      function(r) 45000000L + ni * 1000L + r, function(r, t) 44000000L + ni * 100000L + r * 1000L + t) })
for (si in seq_along(bench)) for (ni in seq_along(bench_n)) local({ si <- si; ni <- ni; n <- bench_n[ni]
  add(sprintf("%s_n%d", names(bench)[si], n), function(r) bench[[si]](n, 915100000L + si * 10000L + ni * 100L + r),
      function(r) 915300000L + si * 1000L + ni * 100L + r,
      function(r, t) 915200000L + si * 1000000L + ni * 100000L + r * 1000L + t) })
sel <- Sys.getenv("CELLS", ""); ids <- if (sel == "") names(cells) else strsplit(sel, ",")[[1]]

cat(sprintf("start %s | cells: %s | reps %d-%d | R=%d NC=%d | mclust %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"),
            paste(ids, collapse = " "), min(reps), max(reps), R, NC, as.character(packageVersion("mclust"))))
for (id in ids) { cl <- cells[[id]]
  for (r in reps) {
    f <- file.path(outdir, sprintf("%s_rep%02d.rds", id, r)); if (file.exists(f)) next
    t0 <- Sys.time(); X <- cl$make(r); z <- attr(X, "z"); attr(X, "z") <- NULL
    dips <- apply(X, 2, function(v) dip.test(v)$p.value)
    set.seed(cl$seed_real(r)); real <- fit14(X)
    tw <- mclapply(seq_len(R), function(t) { set.seed(cl$seed_twin(r, t))
      g <- tryCatch(fit14(gen_copula_null(X)), error = function(e) NULL)
      if (is.null(g)) c(med = NA, dBIC = NA, best_k = NA) else c(med = g$med, dBIC = g$dBIC, best_k = g$best_k) }, mc.cores = NC)
    bad <- !vapply(tw, is.numeric, TRUE); tw[bad] <- list(c(med = NA, dBIC = NA, best_k = NA)); tw <- do.call(rbind, tw)
    q <- quantile(tw[, "med"], c(.025, .975), na.rm = TRUE)
    res <- list(cell = id, rep = r, n = nrow(X), p = ncol(X), R = R, real_med = real$med, real_kvec = real$kvec,
      real_best_k = real$best_k, real_best_model = real$best_model, real_dBIC = real$dBIC,
      twin_med = tw[, "med"], twin_dBIC = tw[, "dBIC"], twin_best_k = tw[, "best_k"], twin_failed = sum(is.na(tw[, "med"])),
      q025 = unname(q[1]), q975 = unname(q[2]), exceeds = real$med > q[2],
      p_exceed = (1 + sum(tw[, "med"] >= real$med, na.rm = TRUE)) / (sum(!is.na(tw[, "med"])) + 1),
      best_exceeds = real$best_k > quantile(tw[, "best_k"], .975, na.rm = TRUE),
      dBIC_q95 = unname(quantile(tw[, "dBIC"], .95, na.rm = TRUE)),
      dBIC_exceeds = real$dBIC > quantile(tw[, "dBIC"], .95, na.rm = TRUE), dip_p = dips,
      secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
    saveRDS(res, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f)
    cat(sprintf("%s rep %02d | data median %s (best %d) | twins .975 q %s | p=%.3f | %s | dBIC %.0f vs twins' .95 q %.0f | failed twins %d | %.0fs | %s\n",
      id, r, format(real$med), real$best_k, format(q[2]), res$p_exceed, if (res$exceeds) "EXCEEDS" else "no excess",
      real$dBIC, res$dBIC_q95, res$twin_failed, res$secs, format(Sys.time(), "%m-%d %H:%M")))
  }
  cat(sprintf("--- cell %s finished through rep %d ---\n", id, max(reps)))
}
cat(sprintf("=== RERUN PASS DONE (reps %d-%d) %s ===\n", min(reps), max(reps), format(Sys.time(), "%Y-%m-%d %H:%M")))
