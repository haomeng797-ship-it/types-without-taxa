# 33_full_sample_start.R -- the worked example with a deterministic start. For n > 2,000 mclust starts each fit from
# a hierarchical clustering of a random subset of 2,000 cases (mclust.options("subset")), so a count is one draw of
# that subset. Here the hierarchical clustering uses all cases, as mclust does by itself for n <= 2,000, so the fit
# is a function of the data alone. The clustering is computed once per dataset (hc with mclust's default model and
# transformation) and passed to every covariance model, which is what mclust.options(subset = nrow(x)) would do for
# each call separately (CHECK = 1 verifies this on 2,500 cases and stops).
# Data: same subsamples as 05b/25/30 (seed 20260620). Twins: regenerated exactly as in 25/31 (seed 20260620 + i,
# Pearson correlation). G = 1:20, so the counts under 1:10 and 1:20 come from the same fits.
# Env: P2, AN (comma-separated analyses, default all five), IDS (R expression, 0 = data, 1..200 = twins; default 0),
# CHECK. Several processes can share the jobs: a job is claimed by creating its lock directory.
# Output: out/full_start/<analysis>_real.rds and <analysis>_twinNNN.rds (14 x 20 BIC matrices).
suppressMessages(library(mclust))
P2 <- Sys.getenv("P2"); stopifnot(nzchar(P2)); GMAX <- 20L
models <- c("EII","VII","EEI","VEI","EVI","VVI","EEE","EVE","VEE","VVE","EEV","VEV","EVV","VVV")
an <- list(NEO120_domain = 8000, IPIP50_domain = 8000, HEXACO_domain = 8000, NEO120_facet = 5000, HEXACO_facet = 5000)
gen_copula_null <- function(dd) { nn <- nrow(dd); pp <- ncol(dd)
  Cn <- cor(dd); L <- tryCatch(chol(Cn), error = function(e) chol(Cn + diag(1e-6, pp)))
  Z <- matrix(rnorm(nn * pp), nn, pp) %*% L
  m <- matrix(0, nn, pp); for (j in 1:pp) { s <- sort(dd[, j]); m[, j] <- s[rank(Z[, j], ties.method = "first")] }; m }
fit_bic <- function(x, G = 1:GMAX) { hp <- hc(x, modelName = mclust.options("hcModelName"), use = mclust.options("hcUse"))
  B <- t(sapply(models, function(mm) {
    r <- tryCatch(Mclust(x, G = G, modelNames = mm, initialization = list(hcPairs = hp), verbose = FALSE), error = function(e) NULL)
    if (is.null(r) || is.null(r$BIC)) return(rep(NA_real_, length(G))); as.numeric(r$BIC[, 1]) })); rownames(B) <- models; B }
med <- function(B, K) median(apply(B[, 1:K, drop = FALSE], 1, function(v) if (all(is.na(v))) NA else which.max(v)), na.rm = TRUE)
if (Sys.getenv("CHECK") == "1") {
  d <- as.matrix(read.table(file.path(P2, "data", "conf_NEO120_domain.csv"), sep = ",", header = FALSE)); set.seed(1); x <- d[sample(nrow(d), 2500), ]
  A <- fit_bic(x, G = 1:6); old <- mclust.options(subset = nrow(x))
  B1 <- t(sapply(models, function(mm) as.numeric(Mclust(x, G = 1:6, modelNames = mm, verbose = FALSE)$BIC[, 1])))
  set.seed(99); B2 <- t(sapply(models, function(mm) as.numeric(Mclust(x, G = 1:6, modelNames = mm, verbose = FALSE)$BIC[, 1])))
  cat("hcPairs passed once vs mclust.options(subset = n): max abs BIC difference", max(abs(A - B1), na.rm = TRUE), "| NA pattern same", identical(is.na(A), is.na(B1)),
      "| second run with another seed identical", identical(B1, B2), "\n"); quit(save = "no") }
outdir <- file.path(P2, "out", "full_start"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
sel <- Sys.getenv("AN", ""); ans <- if (nzchar(sel)) strsplit(sel, ",")[[1]] else names(an)
ids <- eval(parse(text = Sys.getenv("IDS", "0"))); dat <- list()
for (a in ans) for (i in ids) {
  f <- file.path(outdir, if (i == 0) sprintf("%s_real.rds", a) else sprintf("%s_twin%03d.rds", a, i)); lock <- paste0(f, ".lock")
  if (file.exists(f) || !dir.create(lock, showWarnings = FALSE)) next
  if (is.null(dat[[a]])) { d <- as.matrix(read.table(file.path(P2, "data", paste0("conf_", a, ".csv")), sep = ",", header = FALSE))
    set.seed(20260620); dat[[a]] <- d[sample(nrow(d), min(an[[a]], nrow(d))), , drop = FALSE] }
  x <- dat[[a]]; if (i > 0) { set.seed(20260620 + i); x <- gen_copula_null(x) }
  t0 <- Sys.time(); B <- fit_bic(x); saveRDS(B, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f); unlink(lock, recursive = TRUE)
  cat(sprintf("%s %s | median 1:10 %s | median 1:20 %s | failed cells %d | %.0fs | %s\n", a, if (i == 0) "data" else sprintf("twin %03d", i),
              format(med(B, 10)), format(med(B, 20)), sum(is.na(B)), as.numeric(difftime(Sys.time(), t0, units = "secs")), format(Sys.time(), "%m-%d %H:%M"))) }
cat(sprintf("=== full-sample start: this process done %s ===\n", format(Sys.time(), "%m-%d %H:%M")))
