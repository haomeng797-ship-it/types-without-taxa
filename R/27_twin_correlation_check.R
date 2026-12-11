# 27_twin_correlation_check.R -- how closely a twin reproduces the correlation of the data when the
# variables are skewed. Data: two variables from a Gaussian copula with latent correlation .6, n = 4000,
# 100 datasets per condition. Each dataset gets one twin from matchednull::copula_null() (Pearson correlation
# of the data as the latent correlation) and one from the same random numbers with the correlation of the
# normal scores of the ranks (gen_twin.R, as in Iman and Conover 1982). Reported in Supplementary Note 1.
# (Revised 2026-12-03: 100 instead of 20 datasets, and the second generator added.)
suppressMessages(library(matchednull))
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "gen_twin.R"))
set.seed(1)
f <- function(q, r = .6, n = 4000, B = 100) { o <- replicate(B, { S <- matrix(r, 2, 2); diag(S) <- 1
    z <- matrix(rnorm(2 * n), n) %*% chol(S); x <- q(pnorm(z))
    st <- .Random.seed; t1 <- copula_null(x); .Random.seed <<- st; t2 <- gen_twin(x, "normal_scores")
    c(data = cor(x)[1, 2], twin_pearson = cor(t1)[1, 2], twin_normal_scores = cor(t2)[1, 2]) })
  c(rowMeans(o), sd_data = sd(o["data", ]), sd_twin_pearson = sd(o["twin_pearson", ])) }
res <- rbind(lognormal = f(function(u) qlnorm(u)), chisq3 = f(function(u) qchisq(u, 3)),
             chisq1 = f(function(u) qchisq(u, 1)), normal = f(function(u) qnorm(u)))
print(round(res, 4))
