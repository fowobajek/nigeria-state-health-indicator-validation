#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L || !args %in% c("point","validate","refit"))
  stop("Use Rscript --vanilla run.R point, validate or refit. See README.md.")
for(module in c("setup","domains","likelihood","point","conditional","diagnostics","recovery"))
  source(file.path("R",paste0(module,".R")))
main <- function(mode) {
  lk <- filelock::lock(file.path(cache,"run.lock"),timeout=0)
  if(is.null(lk))stop("Another process is using this working copy")
  on.exit(filelock::unlock(lk))
  inputs <- input_files()
  signature <- function(paths) unname(tools::md5sum(paths))
  rawfiles <- c(sort(inputs$files$path),inputs$shape)
  programs <- c("run.R",sort(list.files("R","[.]R$",full.names=TRUE)),
                "stan/multivariate_bym2_collapsed.stan")
  version <- list(input=signature(rawfiles),code=signature(programs),R=R.version.string,
    rng=RNGkind(),platform=R.version$platform)
  stamp <- file.path(cache,"version.rds")
  if(mode=="point") {
    if(file.exists(stamp) || length(list.files(study))) stop("Use a fresh checkout for a new point fit.")
    point(inputs)
    writeLines(capture.output(sessionInfo()),file.path(study,"sessionInfo.txt"))
    version$cache <- signature(sort(list.files(cache,"[.]rds$",full.names=TRUE)))
    refit_atomic_write(stamp,function(p)saveRDS(version,p))
  } else {
    if(!file.exists(stamp)) stop("Run point in this checkout first")
    version$cache <- signature(sort(setdiff(list.files(cache,"[.]rds$",full.names=TRUE),stamp)))
    if(!identical(readRDS(stamp),version)) stop("The input, code or fit cache differs. Use a fresh checkout.")
    if(mode=="refit") {
      if(as.character(packageVersion("posterior"))!="1.8.0")stop("Use posterior 1.8.0 for the recovery gate")
      refit()
    } else {
      opt <- run_evaluation()
      validation(opt)
    }
  }
}
main(args[1])
