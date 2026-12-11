# Twin generator for the revision reruns (2026-12-03).
# GEN = "normal_scores": the latent correlation is the correlation of the normal scores of the data
#   (rank -> qnorm(rank / (n + 1)), average ranks for ties), as in Iman and Conover (1982).
# GEN = "pearson": the Pearson correlation of the raw data, the generator of matchednull 0.2.2 and of
#   every run before 2026-12-03. Both use the random numbers in the same order, so GEN = "pearson"
#   reproduces the earlier twins exactly.
normal_scores <- function(d) apply(d, 2, function(v) qnorm(rank(v, ties.method = "average") / (length(v) + 1)))
gen_twin <- function(d, gen = Sys.getenv("GEN", "normal_scores")) {
  n <- nrow(d); p <- ncol(d)
  C <- if (gen == "pearson") cor(d) else cor(normal_scores(d))
  L <- tryCatch(chol(C), error = function(e) chol(C + diag(1e-6, p)))
  Z <- matrix(rnorm(n * p), n, p) %*% L
  m <- matrix(0, n, p); for (j in 1:p) { s <- sort(d[, j]); m[, j] <- s[rank(Z[, j], ties.method = "first")] }; m }
