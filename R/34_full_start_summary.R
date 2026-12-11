# 34_full_start_summary.R -- summary of the worked example with the full-sample start (33_full_sample_start.R).
# For each analysis and search range (1:10, 1:20, both from the fits over 1:20): the median count over the fourteen
# covariance models, the count of the best-fitting model (highest BIC over all models and counts), the gain in BIC
# over one component, and the count under each covariance model, each for the data and for the twins.
# Rules: a count above the .975 quantile of the twins; the gain in BIC above their .95 quantile.
# Also the count of the best-fitting model with the registered start and with five starts (out/range20, data_starts,
# twin_starts), for comparison. Env: P2. Output: printed lines and out/full_start_summary.rds.
P2 <- Sys.getenv("P2"); stopifnot(nzchar(P2)); rd <- function(...) readRDS(file.path(P2, "out", ...))
models <- c("EII","VII","EEI","VEI","EVI","VVI","EEE","EVE","VEE","VVE","EEV","VEV","EVV","VVV")
kvec <- function(B, K) apply(B[, 1:K, drop = FALSE], 1, function(v) if (all(is.na(v))) NA else which.max(v))
med  <- function(B, K) median(kvec(B, K), na.rm = TRUE)
best <- function(B, K) { B <- B[, 1:K, drop = FALSE]; which(B == max(B, na.rm = TRUE), arr.ind = TRUE)[1, 2] }
bestm <- function(B, K) { B <- B[, 1:K, drop = FALSE]; rownames(B)[which(B == max(B, na.rm = TRUE), arr.ind = TRUE)[1, 1]] }
dbic <- function(B, K) max(B[, 1:K], na.rm = TRUE) - max(B[, 1], na.rm = TRUE)
pmax_na <- function(L) { A <- simplify2array(L); r <- apply(A, c(1, 2), function(v) if (all(is.na(v))) NA else max(v, na.rm = TRUE)); dimnames(r) <- dimnames(L[[1]]); r }
cmp <- function(d, tw, q = .975) { r <- quantile(tw, c(.025, q), names = FALSE, na.rm = TRUE)
  list(data = d, lo = r[1], hi = r[2], p = (1 + sum(tw >= d, na.rm = TRUE)) / (sum(!is.na(tw)) + 1), above = d > r[2], below = d < r[1]) }
lab <- function(x) if (x$above) "departure" else if (x$below) "below" else "no detected excess"
out <- list()
for (a in c("NEO120_domain", "IPIP50_domain", "HEXACO_domain", "NEO120_facet", "HEXACO_facet")) {
  fr <- file.path(P2, "out", "full_start", sprintf("%s_real.rds", a)); if (!file.exists(fr)) next
  D <- readRDS(fr); ids <- Filter(function(i) file.exists(file.path(P2, "out", "full_start", sprintf("%s_twin%03d.rds", a, i))), 1:200)
  Tw <- lapply(ids, function(i) rd("full_start", sprintf("%s_twin%03d.rds", a, i)))
  cat(sprintf("\n== %s | full-sample start | twins %d of 200 | failed cells: data %d, twins %d\n", a, length(ids), sum(is.na(D)), sum(unlist(lapply(Tw, function(B) sum(is.na(B)))))))
  if (length(ids) < 20) next
  for (K in c(10, 20)) { r <- list(analysis = a, K = K, n_twins = length(ids))
    r$median <- cmp(med(D, K), sapply(Tw, med, K = K)); r$best <- cmp(best(D, K), sapply(Tw, best, K = K)); r$best_model <- bestm(D, K)
    r$dBIC <- cmp(dbic(D, K), sapply(Tw, dbic, K = K), q = .95); r$dBIC$above <- r$dBIC$data > quantile(sapply(Tw, dbic, K = K), .95, names = FALSE)
    kt <- sapply(Tw, kvec, K = K); r$models <- data.frame(model = models, data = kvec(D, K), lo = apply(kt, 1, quantile, .025, na.rm = TRUE), hi = apply(kt, 1, quantile, .975, na.rm = TRUE),
                                                        p = sapply(seq_along(models), function(m) (1 + sum(kt[m, ] >= kvec(D, K)[m], na.rm = TRUE)) / (sum(!is.na(kt[m, ])) + 1)), twins_at_limit = rowMeans(kt >= K, na.rm = TRUE))
    r$at_limit_data <- sum(kvec(D, K) >= K, na.rm = TRUE)
    cat(sprintf("  1:%-2d | median count %4.1f vs %.1f to %.2f, p %.3f, %s | best-model count %d (%s) vs %.0f to %.2f, p %.3f, %s | dBIC %.0f vs .95 q %.0f, %s | models at limit in data %d\n", K,
        r$median$data, r$median$lo, r$median$hi, r$median$p, lab(r$median), r$best$data, r$best_model, r$best$lo, r$best$hi, r$best$p, lab(r$best), r$dBIC$data, r$dBIC$hi,
        if (r$dBIC$above) "above" else "not above", r$at_limit_data))
    cat("       per model (data | twins' range):", paste(sprintf("%s %d|%s-%s%s", r$models$model, r$models$data, format(r$models$lo), format(r$models$hi), ifelse(r$models$data > r$models$hi, "*", "")), collapse = "  "), "\n")
    out[[sprintf("%s_%d", a, K)]] <- r }
  # the count of the best-fitting model under the random starts of the registered analysis, for comparison
  reg <- rd("range20", sprintf("%s_real.rds", a)); t1 <- lapply(1:200, function(i) rd("range20", sprintf("%s_twin%03d.rds", a, i)))
  st <- lapply(1:20, function(s) rd("data_starts", sprintf("%s_start%02d.rds", a, s)))
  t5 <- lapply(1:200, function(i) pmax_na(c(list(t1[[i]]), lapply(2:5, function(s) rd("twin_starts", sprintf("%s_twin%03d_start%d.rds", a, i, s))))))
  for (K in c(10, 20)) { x1 <- cmp(best(reg, K), sapply(t1, best, K = K)); x5 <- cmp(best(pmax_na(c(list(reg), st[1:4])), K), sapply(t5, best, K = K))
    s20 <- sapply(st, best, K = K); sets <- sapply(split(1:20, rep(1:5, each = 4)), function(ss) best(pmax_na(c(list(reg), st[ss])), K))
    cat(sprintf("  1:%-2d | best-model count, registered start: %d vs %.0f to %.2f, p %.3f, %s | 20 further starts: %d to %d, above in %d | five starts: %d vs %.0f to %.2f, p %.3f, %s; five sets %s, above in %d\n", K,
        x1$data, x1$lo, x1$hi, x1$p, lab(x1), min(s20), max(s20), sum(s20 > x1$hi), x5$data, x5$lo, x5$hi, x5$p, lab(x5), paste(sets, collapse = ","), sum(sets > x5$hi)))
    out[[sprintf("%s_%d", a, K)]]$best_registered <- x1; out[[sprintf("%s_%d", a, K)]]$best_five <- x5
    out[[sprintf("%s_%d", a, K)]]$best_20starts <- s20; out[[sprintf("%s_%d", a, K)]]$best_five_sets <- sets } }
saveRDS(out, file.path(P2, "out", "full_start_summary.rds"))
