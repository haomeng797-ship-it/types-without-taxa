# 32_starts_summary.R -- the worked example with the dependence on mclust's random start taken into account.
# For n > 2,000 mclust starts each fit from a random subset of 2,000 cases, so a count is one draw of the start.
# (1) Single start: the data's count under each of 20 further starts (30_data_count_starts.R), compared with the
#     registered twins (one start each, out/range20).
# (2) Five starts: data and every twin fitted from the same five starts per covariance model (start 1 = the registered
#     fit, out/range20; starts 2-5 = out/data_starts/<a>_start01..04 for the data, out/twin_starts for the twins).
#     "best" keeps, for each covariance model and number of components, the highest BIC over the five starts (the usual
#     remedy for local maxima) and takes the median count over the fourteen models; "medstart" is the median over the
#     five starts of the single-start statistic.
# (3) Stability of the data's five-start count: the registered fit with each of five disjoint sets of four further
#     starts (01-04, 05-08, ..., 17-20), each compared with the same twins.
# Rule: data above the .975 quantile of the twins. Env: P2. Output: printed lines and out/starts_summary.rds.
P2 <- Sys.getenv("P2"); stopifnot(nzchar(P2)); S <- 5L
med <- function(B, K) median(apply(B[, 1:K, drop = FALSE], 1, function(v) if (all(is.na(v))) NA else which.max(v)), na.rm = TRUE)
pmax_na <- function(L) { A <- simplify2array(L); apply(A, c(1, 2), function(v) if (all(is.na(v))) NA else max(v, na.rm = TRUE)) }
stat <- function(L, K) c(best = med(pmax_na(L), K), medstart = median(sapply(L, med, K = K)), single = med(L[[1]], K))
rd <- function(...) readRDS(file.path(P2, "out", ...))
out <- list()
for (a in c("NEO120_domain", "IPIP50_domain", "HEXACO_domain", "NEO120_facet", "HEXACO_facet")) {
  reg <- rd("range20", sprintf("%s_real.rds", a)); st <- lapply(1:20, function(s) rd("data_starts", sprintf("%s_start%02d.rds", a, s)))
  t1 <- lapply(1:200, function(i) rd("range20", sprintf("%s_twin%03d.rds", a, i)))
  tw <- Filter(function(i) all(file.exists(file.path(P2, "out", "twin_starts", sprintf("%s_twin%03d_start%d.rds", a, i, 2:S)))), 1:200)
  for (K in c(10, 20)) {
    q1 <- quantile(sapply(t1, med, K = K), c(.025, .975), names = FALSE); s20 <- sapply(st, med, K = K)
    r <- list(analysis = a, K = K, single_registered = med(reg, K), single_twins_range = q1, single_20 = s20, single_20_above = sum(s20 > q1[2]))
    cat(sprintf("%-14s 1:%-2d | single start: registered %.1f, twins %.1f to %.2f | 20 further starts: %s to %s, above in %d\n",
                a, K, r$single_registered, q1[1], q1[2], format(min(s20)), format(max(s20)), r$single_20_above))
    if (length(tw) == 200) {
      tL <- lapply(tw, function(i) c(list(t1[[i]]), lapply(2:S, function(s) rd("twin_starts", sprintf("%s_twin%03d_start%d.rds", a, i, s)))))
      tS <- t(sapply(tL, stat, K = K)); d <- stat(c(list(reg), st[1:4]), K)
      for (nm in c("best", "medstart")) { q <- quantile(tS[, nm], c(.025, .975), names = FALSE); p <- (1 + sum(tS[, nm] >= d[[nm]])) / 201
        r[[nm]] <- list(data = d[[nm]], twins_range = q, p = p, above = d[[nm]] > q[2])
        cat(sprintf("%-14s 1:%-2d | five starts, %-8s | data %4.1f | twins %.1f to %.2f | p %.3f | %s\n", a, K, nm, d[[nm]], q[1], q[2], p,
                    if (d[[nm]] > q[2]) "departure" else if (d[[nm]] < q[1]) "below" else "no detected excess")) }
      sets <- split(1:20, rep(1:5, each = 4)); bs <- sapply(sets, function(ss) med(pmax_na(c(list(reg), st[ss])), K))
      r$best_sets <- bs; r$best_sets_above <- sum(bs > r$best$twins_range[2])
      cat(sprintf("%-14s 1:%-2d | five starts, best, five disjoint sets of data starts: %s | above in %d of 5\n", a, K, paste(bs, collapse = ", "), r$best_sets_above))
    } else cat(sprintf("%-14s 1:%-2d | five starts: %d of 200 twins complete, not compared\n", a, K, length(tw)))
    out[[sprintf("%s_%d", a, K)]] <- r } }
saveRDS(out, file.path(P2, "out", "starts_summary.rds"))
