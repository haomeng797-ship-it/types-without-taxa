# Collects the stored outputs of the scripts in R/ into results/, so that the numbers reported in the
# manuscript can be read without rerunning the simulations.
# usage: P2=<directory that holds out/> Rscript R/37_collect_results.R
# Files written directly to out/ are copied unchanged. A script that writes one file per dataset, per twin,
# or per start fills a subfolder of out/ (or a numbered series of files); each of these is stored as a
# single .rds file holding a named list, with the original file names as the names.
P2 <- Sys.getenv("P2"); stopifnot(nzchar(P2))
src <- file.path(P2, "out"); dst <- "results"; dir.create(dst, showWarnings = FALSE)
top <- list.files(src, pattern = "\\.rds$")
top <- top[!grepl("backup|before_m", top)]                   # interrupted or superseded copies
series <- grepl("_m[0-9]{3}_limit\\.rds$", top)              # one file per dataset (script 28b)
for (f in top[!series]) file.copy(file.path(src, f), file.path(dst, f), overwrite = TRUE)
for (key in unique(sub("_m[0-9]{3}_limit\\.rds$", "", top[series]))) {
  ff <- sort(top[series & startsWith(top, paste0(key, "_m"))])
  saveRDS(setNames(lapply(file.path(src, ff), readRDS), ff), file.path(dst, paste0(key, "_by_dataset.rds")))
}
for (d in list.dirs(src, full.names = FALSE, recursive = FALSE)) {
  ff <- sort(list.files(file.path(src, d), pattern = "\\.rds$"))
  if (length(ff)) saveRDS(setNames(lapply(file.path(src, d, ff), readRDS), ff), file.path(dst, paste0(d, ".rds")))
}
cat(length(list.files(dst, pattern = "\\.rds$")), "files in", dst, "\n")
