# 36_overlap_full_start.R -- detection of the four overlapping groups at 8,000 cases with the full-sample start.
# 24_revision_reruns.R ran this simulation with mclust's default start, which for n > 2,000 is a random subset of
# 2,000 cases. Here the first 20 datasets of that simulation (gen_overlap, seeds 43000000 + r) and the first 40 of
# their twins (seeds 44000000 + 2 * 100000 + r * 1000 + t, as in 24) are fitted with the full-sample start of
# 33_full_sample_start.R, G = 1:20. Env: P2, N (8000), REPS (1:20), R (40). Lock-sharing processes.
# Output: out/overlap_full_start/n<N>_rep<rr>_t<tt>.rds (t = 00 is the dataset), 14 x 20 BIC matrices.
suppressMessages(library(mclust))
P2 <- Sys.getenv("P2"); stopifnot(nzchar(P2)); GMAX <- 20L; n <- as.integer(Sys.getenv("N", "8000")); ni <- match(n, c(4000L, 8000L)); stopifnot(!is.na(ni))
reps <- eval(parse(text = Sys.getenv("REPS", "1:20"))); R <- as.integer(Sys.getenv("R", "40"))
models <- c("EII","VII","EEI","VEI","EVI","VVI","EEE","EVE","VEE","VVE","EEV","VEV","EVV","VVV")
mu <- rbind(c( 0.55,  0.50, -0.60,  0.25,  0.25), c(-0.20,  0.70, -0.72, -0.55, -0.45),
            c(-0.53, -0.05, -0.75,  0.12,  0.20), c(-0.68,  0.52,  0.22,  0.62,  0.78))
sdv <- rbind(c(0.72, 0.65, 0.65, 0.72, 0.78), c(0.80, 0.75, 0.80, 0.80, 0.85),
             c(0.62, 0.65, 0.65, 0.70, 0.70), c(0.65, 0.60, 0.70, 0.60, 0.65))
gen_overlap <- function(n, seed) { set.seed(seed); z <- sample(4, n, replace = TRUE); mu[z, ] + matrix(rnorm(n * 5), n, 5) * sdv[z, ] }
gen_copula_null <- function(dd) { nn <- nrow(dd); pp <- ncol(dd)
  Cn <- cor(dd); L <- tryCatch(chol(Cn), error = function(e) chol(Cn + diag(1e-6, pp)))
  Z <- matrix(rnorm(nn * pp), nn, pp) %*% L
  m <- matrix(0, nn, pp); for (j in 1:pp) { s <- sort(dd[, j]); m[, j] <- s[rank(Z[, j], ties.method = "first")] }; m }
fit_bic <- function(x) { hp <- hc(x, modelName = mclust.options("hcModelName"), use = mclust.options("hcUse"))
  B <- t(sapply(models, function(mm) {
    r <- tryCatch(Mclust(x, G = 1:GMAX, modelNames = mm, initialization = list(hcPairs = hp), verbose = FALSE), error = function(e) NULL)
    if (is.null(r) || is.null(r$BIC)) return(rep(NA_real_, GMAX)); as.numeric(r$BIC[, 1]) })); rownames(B) <- models; B }
med <- function(B, K) median(apply(B[, 1:K, drop = FALSE], 1, function(v) if (all(is.na(v))) NA else which.max(v)), na.rm = TRUE)
outdir <- file.path(P2, "out", "overlap_full_start"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
for (t in 0:R) for (r in reps) {
  f <- file.path(outdir, sprintf("n%d_rep%02d_t%02d.rds", n, r, t)); lock <- paste0(f, ".lock")
  if (file.exists(f) || !dir.create(lock, showWarnings = FALSE)) next
  x <- gen_overlap(n, 43000000L + r); if (t > 0) { set.seed(44000000L + ni * 100000L + r * 1000L + t); x <- gen_copula_null(x) }
  t0 <- Sys.time(); B <- fit_bic(x); saveRDS(B, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f); unlink(lock, recursive = TRUE)
  cat(sprintf("n %d dataset %02d %s | median 1:10 %s | 1:20 %s | failed cells %d | %.0fs | %s\n", n, r, if (t == 0) "itself" else sprintf("twin %02d", t),
              format(med(B, 10)), format(med(B, 20)), sum(is.na(B)), as.numeric(difftime(Sys.time(), t0, units = "secs")), format(Sys.time(), "%m-%d %H:%M"))) }
cat(sprintf("=== overlap, full-sample start: this process done %s ===\n", format(Sys.time(), "%m-%d %H:%M")))
