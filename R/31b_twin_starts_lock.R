# 31b_twin_starts_lock.R -- 31_twin_starts.R with ONLY and LOCK (2026-12-03), for sharing the remaining jobs among extra processes.
# For n > 2,000 mclust starts each fit from a random subset of 2,000 cases, so a count is one draw of the start
# (30_data_count_starts.R shows how much the data's count moves). To compare data and twins with the same
# procedure, every twin of 25_range_sensitivity.R is refitted from further starts; start 1 of a twin is its fit in
# out/range20. The twin is regenerated exactly (seed 20260620 + i, Pearson correlation as in 25). Start s of twin i
# uses set.seed(20261203 + 1000 * i + s) before fitting, G = 1:20. Jobs run start by start, so after each round
# every twin has the same number of starts. Not preregistered.
# No forking (macOS crashes with many variables after a fork): IDX = "j/J" runs every J-th job in this process.
# Env: P2, S (5), IDX. Output: out/twin_starts/<analysis>_twin<iii>_start<s>.rds (14 x 20 BIC matrix).
suppressMessages(library(mclust))
P2 <- Sys.getenv("P2"); stopifnot(nzchar(P2)); S <- as.integer(Sys.getenv("S", "5")); GMAX <- 20L; R <- 200L
models <- c("EII","VII","EEI","VEI","EVI","VVI","EEE","EVE","VEE","VVE","EEV","VEV","EVV","VVV")
an <- c("NEO120_domain", "IPIP50_domain", "HEXACO_domain"); n <- 8000L
gen_copula_null <- function(d) { n <- nrow(d); p <- ncol(d)
  C <- cor(d); L <- tryCatch(chol(C), error = function(e) chol(C + diag(1e-6, p)))
  Z <- matrix(rnorm(n * p), n, p) %*% L
  m <- matrix(0, n, p); for (j in 1:p) { s <- sort(d[, j]); m[, j] <- s[rank(Z[, j], ties.method = "first")] }; m }
fit_bic <- function(x) { B <- t(sapply(models, function(mm) {
    r <- tryCatch(Mclust(x, G = 1:GMAX, modelNames = mm, verbose = FALSE), error = function(e) NULL)
    if (is.null(r) || is.null(r$BIC)) return(rep(NA_real_, GMAX)); as.numeric(r$BIC[, 1]) })); rownames(B) <- models; B }
med <- function(B, K) median(apply(B[, 1:K, drop = FALSE], 1, function(v) if (all(is.na(v))) NA else which.max(v)), na.rm = TRUE)
outdir <- file.path(P2, "out", "twin_starts"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
jobs <- expand.grid(i = 1:R, a = an, s = 2:S, stringsAsFactors = FALSE)   # i fastest, then analysis, then start
idx <- Sys.getenv("IDX", ""); sel <- seq_len(nrow(jobs))
if (nzchar(idx)) { jj <- as.integer(strsplit(idx, "/")[[1]]); sel <- sel[(sel - 1L) %% jj[2] == jj[1] - 1L] }
# ONLY = "9,10/10" keeps the jobs of those parts of a J-way split; LOCK = 1 claims each job with a lock directory,
# so several processes can share the same jobs without fitting any twice.
only <- Sys.getenv("ONLY", ""); if (nzchar(only)) { o <- strsplit(only, "/")[[1]]; keep <- as.integer(strsplit(o[1], ",")[[1]])
  sel <- sel[((sel - 1L) %% as.integer(o[2]) + 1L) %in% keep] }
lock <- Sys.getenv("LOCK", "") == "1"
dat <- list()
for (k in sel) { a <- jobs$a[k]; i <- jobs$i[k]; s <- jobs$s[k]
  f <- file.path(outdir, sprintf("%s_twin%03d_start%d.rds", a, i, s)); if (file.exists(f)) next
  if (lock) { if (!dir.create(paste0(f, ".lock"), showWarnings = FALSE)) next }
  if (is.null(dat[[a]])) { d <- as.matrix(read.table(file.path(P2, "data", paste0("conf_", a, ".csv")), sep = ",", header = FALSE))
    set.seed(20260620); dat[[a]] <- d[sample(nrow(d), min(n, nrow(d))), , drop = FALSE] }
  set.seed(20260620 + i); tw <- gen_copula_null(dat[[a]])
  t0 <- Sys.time(); set.seed(20261203 + 1000L * i + s); B <- fit_bic(tw)
  saveRDS(B, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f); if (lock) unlink(paste0(f, ".lock"), recursive = TRUE)
  cat(sprintf("%s twin %03d start %d | median 1:10 %s | median 1:20 %s | %.0fs | %s\n", a, i, s, format(med(B, 10)), format(med(B, 20)),
              as.numeric(difftime(Sys.time(), t0, units = "secs")), format(Sys.time(), "%m-%d %H:%M"))) }
cat(sprintf("=== twin starts %s done %s ===\n", if (nzchar(idx)) idx else "", format(Sys.time(), "%m-%d %H:%M")))
