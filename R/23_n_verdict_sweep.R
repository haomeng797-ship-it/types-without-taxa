# n_verdict_sweep.R  —  robustness of the H3 verdict (real median-k vs matched-null interval)
# to sample size. The registered analysis fixes n = 8000; Table S6 shows the count itself rises
# with n, but does not show whether the WITHIN/EXCEEDS verdict is stable. Here the registered GMM
# engine (median selected components over the 14 covariance models) is run on each confirmatory
# domain dataset across a range of n, each compared to its own copula null at the same n.
# GMM engine and null construction are identical to the main analysis. Seed 20260620.

Sys.setenv(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
suppressMessages({library(mclust); library(parallel)})
P2 <- Sys.getenv("P2"); if (P2=="") P2 <- "."
R  <- as.integer(Sys.getenv("R_NULL","40"))
NC <- as.integer(Sys.getenv("NC", max(1L, detectCores()-1L)))
SEED <- 20260620L
n_grid <- as.integer(strsplit(Sys.getenv("N_GRID","1000,2000,4000,8000,12000"), ",")[[1]])
models <- c("EII","VII","EEI","VEI","EVI","VVI","EEE","EVE","VEE","VVE","EEV","VEV","EVV","VVV")
datasets <- c(NEO120="conf_NEO120_domain.csv", IPIP50="conf_IPIP50_domain.csv", HEXACO="conf_HEXACO_domain.csv")

fit_med <- function(x){ kv<-sapply(models,function(m){
    r<-tryCatch(Mclust(x,G=1:10,modelNames=m,verbose=FALSE),error=function(e)NULL)
    if(is.null(r)||is.null(r$BIC)) return(NA_integer_)
    B<-as.numeric(r$BIC[,1]); if(all(is.na(B))) NA_integer_ else which.max(B) })
  median(kv,na.rm=TRUE) }
gen_copula_null <- function(dd){ nn<-nrow(dd); pp<-ncol(dd)
  Cn<-cor(dd); L<-tryCatch(chol(Cn),error=function(e)chol(Cn+diag(1e-6,pp)))
  Z<-matrix(rnorm(nn*pp),nn,pp)%*%L
  m<-matrix(0,nn,pp); for(j in 1:pp){ s<-sort(dd[,j]); m[,j]<-s[rank(Z[,j],ties.method="first")] }; m }

test_np <- function(X){
  set.seed(SEED); real <- fit_med(X)
  nm <- unlist(mclapply(1:R, function(i){ set.seed(SEED+i); fit_med(gen_copula_null(X)) }, mc.cores=NC))
  q <- quantile(nm, c(.025,.5,.975), na.rm=TRUE)
  data.frame(real=real, lo=unname(q[1]), med=unname(q[2]), hi=unname(q[3]),
             p_exceed=(1+sum(nm>=real,na.rm=TRUE))/(sum(!is.na(nm))+1), within=real<=q[3]) }

OUT <- file.path(P2,"out","n_verdict_sweep.rds")
acc <- if (file.exists(OUT)) readRDS(OUT) else data.frame()
cat(sprintf("n-verdict sweep: n in {%s}, R=%d, NC=%d, start %s\n",
            paste(n_grid,collapse=","), R, NC, format(Sys.time(),"%H:%M")))
for (dn in names(datasets)){
  d <- as.matrix(read.table(file.path(P2,"data",datasets[dn]), sep=",", header=FALSE))
  for (nn in n_grid){
    if (nrow(acc) && any(acc$dataset==dn & acc$n==nn)) next
    take <- min(nn, nrow(d)); set.seed(SEED); X <- d[sample(nrow(d), take), ]
    cat(sprintf("[%s] %-7s n=%5d ... ", format(Sys.time(),"%H:%M"), dn, take))
    res <- cbind(dataset=dn, n=nn, test_np(X)); acc <- rbind(acc, res); saveRDS(acc, OUT)
    cat(sprintf("real=%g  null[%.1f, %.1f]  p=%.2f  %s\n", res$real, res$lo, res$hi, res$p_exceed,
                ifelse(res$within,"within","EXCEEDS")))
  }
}
cat("\n=== n-VERDICT SWEEP COMPLETE ===  (out/n_verdict_sweep.rds)\n")
for (dn in names(datasets)){ x<-acc[acc$dataset==dn,]; x<-x[order(x$n),]
  cat(sprintf("%-7s | ", dn))
  for (k in seq_len(nrow(x))) cat(sprintf("n%5d:%g[%.1f,%.1f]%s ", x$n[k], x$real[k], x$lo[k], x$hi[k],
      ifelse(x$within[k],"in","EX"))); cat("\n") }
