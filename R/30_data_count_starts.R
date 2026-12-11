# 30_data_count_starts.R -- how much the count in the data of the worked example depends on mclust's random
# start. For n > 2,000 mclust starts each fit from a hierarchical clustering of a random subset of 2,000 cases,
# so the data's count is one draw. Same subsamples as 05b/25 (seed 20260620); each of S starts uses
# set.seed(20261203 + s) before fitting, G = 1:20, so the counts under 1:10 and 1:20 come from the same fits.
# No forking (macOS crashes with many variables after a fork): IDX = "j/J" runs every J-th job in this process.
# Env: P2, S (20), IDX. Output: out/data_starts/<analysis>_start<ss>.rds (14 x 20 BIC matrix).
suppressMessages(library(mclust))
P2 <- Sys.getenv("P2"); stopifnot(nzchar(P2)); S <- as.integer(Sys.getenv("S", "20")); GMAX <- 20L
models <- c("EII","VII","EEI","VEI","EVI","VVI","EEE","EVE","VEE","VVE","EEV","VEV","EVV","VVV")
an <- list(NEO120_domain = 8000, IPIP50_domain = 8000, HEXACO_domain = 8000, NEO120_facet = 5000, HEXACO_facet = 5000)
fit_bic <- function(x) { B <- t(sapply(models, function(mm) {
    r <- tryCatch(Mclust(x, G = 1:GMAX, modelNames = mm, verbose = FALSE), error = function(e) NULL)
    if (is.null(r) || is.null(r$BIC)) return(rep(NA_real_, GMAX)); as.numeric(r$BIC[, 1]) })); rownames(B) <- models; B }
med <- function(B, K) median(apply(B[, 1:K, drop = FALSE], 1, function(v) if (all(is.na(v))) NA else which.max(v)), na.rm = TRUE)
outdir <- file.path(P2, "out", "data_starts"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
jobs <- expand.grid(s = 1:S, a = names(an), stringsAsFactors = FALSE)[, c("a", "s")]
idx <- Sys.getenv("IDX", ""); sel <- seq_len(nrow(jobs))
if (nzchar(idx)) { jj <- as.integer(strsplit(idx, "/")[[1]]); sel <- sel[(sel - 1L) %% jj[2] == jj[1] - 1L] }
cache <- list()
for (k in sel) { a <- jobs$a[k]; s <- jobs$s[k]; f <- file.path(outdir, sprintf("%s_start%02d.rds", a, s)); if (file.exists(f)) next
  if (is.null(cache[[a]])) { d <- as.matrix(read.table(file.path(P2, "data", paste0("conf_", a, ".csv")), sep = ",", header = FALSE))
    set.seed(20260620); cache[[a]] <- d[sample(nrow(d), min(an[[a]], nrow(d))), , drop = FALSE] }
  t0 <- Sys.time(); set.seed(20261203 + s); B <- fit_bic(cache[[a]]); saveRDS(B, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f)
  cat(sprintf("%s start %02d | median 1:10 %s | median 1:20 %s | %.0fs | %s\n", a, s, format(med(B, 10)), format(med(B, 20)),
              as.numeric(difftime(Sys.time(), t0, units = "secs")), format(Sys.time(), "%m-%d %H:%M"))) }
cat(sprintf("=== data starts %s done %s ===\n", if (nzchar(idx)) idx else "", format(Sys.time(), "%m-%d %H:%M")))
