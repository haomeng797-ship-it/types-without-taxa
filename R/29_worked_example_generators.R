# 29_worked_example_generators.R -- 25_range_sensitivity.R with a choice of twin generator (GEN, see gen_twin.R);
# results go to out/range20_<GEN>. Same subsample and twin seeds as 25. Not preregistered.
# (from 25:)
# The registered analysis (05b_nullmedian.R in the phase-2 folder) used G = 1:10. This script uses the same
# subsample (seed 20260620) and the same twins (seed 20260620 + i) and fits every covariance model once with
# G = 1:20, keeping the whole vector of BIC values. The count under 1:10 is read from the first ten values,
# so the registered counts can be checked against the archived ones, and the count under 1:20 comes from
# the same fits. Not preregistered.
# usage: P2=<phase2 dir> NC=10 Rscript 25_range_sensitivity.R <slice> <n> <R> [GMAX]
suppressMessages({library(mclust); library(parallel)})
P2 <- Sys.getenv("P2"); stopifnot(nzchar(P2)); NC <- as.integer(Sys.getenv("NC", "10"))
a <- commandArgs(trailingOnly = TRUE); nm <- a[1]; n <- as.integer(a[2]); R <- as.integer(a[3])
GMAX <- if (length(a) >= 4) as.integer(a[4]) else 20L
models <- c("EII","VII","EEI","VEI","EVI","VVI","EEE","EVE","VEE","VVE","EEV","VEV","EVV","VVV")
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "gen_twin.R"))
GEN <- Sys.getenv("GEN", "normal_scores")
gen_copula_null <- function(d) gen_twin(d, GEN)
fit_bic <- function(x) {            # 14 x GMAX matrix of BIC values (NA where a fit is unavailable)
  B <- t(sapply(models, function(mm) {
    r <- tryCatch(Mclust(x, G = 1:GMAX, modelNames = mm, verbose = FALSE), error = function(e) NULL)
    if (is.null(r) || is.null(r$BIC)) return(rep(NA_real_, GMAX))
    as.numeric(r$BIC[, 1]) })); rownames(B) <- models; B }
summ <- function(B, K) { b <- B[, 1:K, drop = FALSE]
  k <- apply(b, 1, function(v) if (all(is.na(v))) NA else which.max(v))
  list(kvec = k, med = median(k, na.rm = TRUE), mean = mean(k, na.rm = TRUE), at_limit = sum(k == K, na.rm = TRUE),
       dBIC = max(b, na.rm = TRUE) - max(b[, 1], na.rm = TRUE)) }
outdir <- file.path(P2, "out", paste0("range20_", GEN)); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
d <- as.matrix(read.table(file.path(P2, "data", paste0("conf_", nm, ".csv")), sep = ",", header = FALSE))
set.seed(20260620); dr <- d[sample(nrow(d), min(n, nrow(d))), , drop = FALSE]
f0 <- file.path(outdir, sprintf("%s_real.rds", nm)); t0 <- Sys.time()
if (file.exists(f0)) Breal <- readRDS(f0) else { Breal <- fit_bic(dr); saveRDS(Breal, f0) }
cat(sprintf("%s real | 1:10 counts %s | 1:%d counts %s | %.0fs\n", nm, paste(summ(Breal, 10)$kvec, collapse = " "), GMAX,
            paste(summ(Breal, GMAX)$kvec, collapse = " "), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
todo <- Filter(function(i) !file.exists(file.path(outdir, sprintf("%s_twin%03d.rds", nm, i))), 1:R)
# With many variables the forked workers of mclapply crash on macOS (threaded linear algebra after a fork).
# IDX = "j/J" makes this process handle every J-th twin without forking, so J separate processes can share the work.
idx <- Sys.getenv("IDX", ""); if (nzchar(idx)) { jj <- as.integer(strsplit(idx, "/")[[1]])
  todo <- todo[(todo - 1L) %% jj[2] == jj[1] - 1L]; mclapply <- function(X, FUN, ...) lapply(X, FUN) }
invisible(mclapply(todo, function(i) { t1 <- Sys.time()
  set.seed(20260620 + i); B <- fit_bic(gen_copula_null(dr))
  saveRDS(B, file.path(outdir, sprintf("%s_twin%03d.rds", nm, i)))
  cat(sprintf("%s twin %03d | med 1:10 %s | med 1:%d %s | %.0fs | %s\n", nm, i, format(summ(B, 10)$med), GMAX,
              format(summ(B, GMAX)$med), as.numeric(difftime(Sys.time(), t1, units = "secs")), format(Sys.time(), "%m-%d %H:%M")))
  NULL }, mc.cores = NC, mc.preschedule = FALSE))
cat(sprintf("=== %s %s finished, %d twin files present, %s ===\n", nm, if (nzchar(idx)) paste("part", idx) else "", sum(file.exists(file.path(outdir, sprintf("%s_twin%03d.rds", nm, 1:R)))), format(Sys.time(), "%Y-%m-%d %H:%M")))
