# 08_positive_control.R -- positive controls for the matched-null count test (Figure 2 of the article).
# Self-contained: generates its own synthetic data, so it runs with no external files.
#
# Two regimes, each compared to its OWN Gaussian-copula matched null:
#   A. dependence-structure types: two components with identical N(0,1) margins and
#      opposite correlation orientation on pairs (1,2) and (3,4), so the separation
#      lives only in the joint dependence. The test SHOULD detect these.
#   B. well-separated types: K components separated by Delta SD, so the separation
#      enters the univariate margins, which the margin-preserving null then reproduces.
#      The test SHOULD stay quiet here -- its honest, stated blind spot.
#
# Writes figures/fig2_positive_control.png. Seed of record: 20260620.
# Note: compute-heavy (mclust fit across 14 models x (1 real + R nulls) x grid points).

Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")  # one BLAS thread per worker so the parallel fork below does not oversubscribe the cores
suppressMessages({library(mclust); library(ggplot2)})
FIG <- "figures"; dir.create(FIG, showWarnings = FALSE)
models <- c("EII","VII","EEI","VEI","EVI","VVI","EEE","EVE","VEE","VVE","EEV","VEV","EVV","VVV")
SEED <- 20260620L; n <- 4000L; R <- as.integer(Sys.getenv("FIG_R", "40")); p <- 5L; NC <- max(1L, parallel::detectCores() - 1L)

# median selected k across the 14 covariance models (same statistic as the main analysis)
fit_med <- function(x){
  kv <- sapply(models, function(m){
    r <- tryCatch(Mclust(x, G = 1:10, modelNames = m, verbose = FALSE), error = function(e) NULL)
    if (is.null(r) || is.null(r$BIC)) return(NA_integer_)
    B <- as.numeric(r$BIC[, 1]); if (all(is.na(B))) NA_integer_ else which.max(B)
  }); median(kv, na.rm = TRUE)
}

# Gaussian-copula matched null: fix every margin and the full covariance, free the rest
gen_copula_null <- function(d){
  n <- nrow(d); p <- ncol(d); C <- cor(d)
  L <- tryCatch(chol(C), error = function(e) chol(C + diag(1e-6, p)))
  Z <- matrix(rnorm(n * p), n, p) %*% L; m <- matrix(0, n, p)
  for (j in 1:p){ s <- sort(d[, j]); m[, j] <- s[rank(Z[, j], ties.method = "first")] }; m
}

# A. types that live only in the dependence (identical margins, opposite correlation sign)
gen_dep <- function(n, p, rho){
  z <- sample(2, n, replace = TRUE); X <- matrix(rnorm(n * p), n, p)
  L1 <- chol(matrix(c(1, rho, rho, 1), 2, 2)); L2 <- chol(matrix(c(1, -rho, -rho, 1), 2, 2))
  i1 <- z == 1; i2 <- z == 2
  X[i1, 1:2] <- X[i1, 1:2] %*% L1; X[i1, 3:4] <- X[i1, 3:4] %*% L1
  X[i2, 1:2] <- X[i2, 1:2] %*% L2; X[i2, 3:4] <- X[i2, 3:4] %*% L2; X
}

# B. well-separated types (separation enters the margins)
gen_types <- function(n, p, K, Delta){
  M <- matrix(rnorm(K * p), K, p); M <- M / sqrt(rowSums(M^2)) * (Delta / sqrt(2))
  z <- sample(K, n, replace = TRUE); M[z, , drop = FALSE] + matrix(rnorm(n * p), n, p)
}

# one signal level: real median-k vs the matched-null median-k 95% interval
run_point <- function(X){
  set.seed(SEED); real <- fit_med(X)
  nm <- numeric(R); for (i in 1:R){ set.seed(SEED + i); nm[i] <- fit_med(gen_copula_null(X)) }
  q <- quantile(nm, c(.025, .5, .975), na.rm = TRUE)
  data.frame(real = real, lo = q[1], hi = q[3], fired = real > q[3])
}

rho_grid   <- c(0, 0.3, 0.5, 0.7, 0.85)   # panel A: within-component correlation
delta_grid <- c(0, 1, 1.5, 2, 3)          # panel B: centroid separation, in SD

CACHE <- file.path(FIG, "fig3_data.rds")
if (file.exists(CACHE)) {
  df <- readRDS(CACHE)   # cache hit: re-plot (font/labels) in seconds, no simulation. Delete the file to force a fresh run.
} else {
  # cold run: the heavy part. To cap math-library threads (which otherwise oversubscribe the fork),
  # set them on the COMMAND LINE, e.g.  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript R/08_positive_control.R
  A <- do.call(rbind, parallel::mclapply(rho_grid, function(rho){
    set.seed(SEED); X <- gen_dep(n, p, rho)
    cbind(panel = "A. dependence-structure types (margins identical)", signal = rho, run_point(X)) }, mc.cores = NC))
  B <- do.call(rbind, parallel::mclapply(delta_grid, function(D){
    set.seed(SEED); X <- gen_types(n, p, 2L, D)
    cbind(panel = "B. well-separated types (separation enters margins)", signal = D, run_point(X)) }, mc.cores = NC))
  df <- rbind(A, B)
  df$status <- ifelse(df$fired, "detected (real > null)", "null-like")
  saveRDS(df, CACHE)
}

# Plot. Panel B is drawn against the distance between the two group means: the means point in random directions
# (seed above), so the distance is a fixed multiple of Delta, 1.18 with this seed.
source(if (file.exists("R/fig_style.R")) "R/fig_style.R" else "fig_style.R")
stopifnot(identical(df$fired, df$real > df$hi))
set.seed(SEED); Mb <- matrix(rnorm(2 * p), 2, p); Mb <- Mb / sqrt(rowSums(Mb^2)) / sqrt(2)
dfac <- sqrt(sum((Mb[1, ] - Mb[2, ])^2)); isB <- !grepl("^A\\.", df$panel); df$signal[isB] <- df$signal[isB] * dfac
df$status <- factor(outcome(df$real, df$lo, df$hi), levels = c(lab_up, lab_in))
df$panel  <- factor(ifelse(grepl("^A\\.", df$panel),
                           "A. Groups defined only by dependence\n(identical margins)",
                           "B. Groups separated in their means\n(the separation enters the margins)"))
p3 <- ggplot(df, aes(signal, real)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = BAND) +
  geom_line(aes(y = lo), color = BAND, linewidth = 2.2) +   # keeps a range of zero width visible
  geom_line(color = "black", linewidth = .3) +
  geom_point(aes(shape = status, color = status, fill = status), size = 3, stroke = .8) +
  facet_wrap(~panel, scales = "free_x") +
  scale_shape_manual(values = setNames(c(21, 21), c(lab_up, lab_in)), name = NULL, drop = FALSE) +
  scale_color_manual(values = setNames(c(RED, "black"), c(lab_up, lab_in)), name = NULL, drop = FALSE) +
  scale_fill_manual(values = setNames(c(RED, "white"), c(lab_up, lab_in)), name = NULL, drop = FALSE) +
  scale_y_continuous(breaks = c(1, 2, 4, 6, 8, 10), limits = c(.5, 10.5)) +
  labs(x = "Strength of the group structure  (A: within-group correlation;  B: distance between the group means, in SD)",
       y = "Count  (median number of components)") + th +
  theme(panel.grid.major = element_line(colour = "#EDEDED", linewidth = .3))   # a faint grid, lighter than the band
ggsave(file.path(FIG, "fig2_positive_control.png"), p3, width = 9, height = 4.6, dpi = DPI, device = ragg::agg_png)
cat("wrote figures/fig2_positive_control.png\n")
