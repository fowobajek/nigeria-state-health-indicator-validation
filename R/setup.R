# The licensed inputs, cache and generated results stay outside version control.
suppressPackageStartupMessages(library(data.table))
ROOT <- normalizePath(".", mustWork=TRUE)
BASE <- ROOT
OUT <- file.path(ROOT,"results")
DATA <- normalizePath(Sys.getenv("NDHS_INPUT",file.path(ROOT,"private")),mustWork=TRUE)
study <- file.path(OUT,"states")
cache <- file.path(BASE,"cache")
for(path in c(study,cache)) dir.create(path,showWarnings=FALSE,recursive=TRUE)
PROFILE <- "full"
SEED <- 20261117L
B_EVAL <- 1000L
B_REFIT <- 200L
YEARS <- c(2008L,2013L,2018L,2024L)
CORES <- max(1L,min(4L,as.integer(Sys.getenv("NDHS_CORES","1"))))
setDTthreads(CORES)
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(SEED)
log_msg <- function(...) message(format(Sys.time(),'%H:%M:%S '),...)
write_csv <- function(x,path) {dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE);fwrite(as.data.table(x),path,na='NA')}
wm <- function(x,w) {i<-is.finite(x)&is.finite(w)&w>0;if(!any(i))return(NA_real_);sum(x[i]*w[i])/sum(w[i])}
neff <- function(w) sum(w)^2/sum(w^2)
num <- function(x) as.numeric(haven::zap_labels(x))
getn <- function(d,v) if(v %in% names(d)) num(d[[v]]) else rep(NA_real_,nrow(d))
getlab <- function(d,v) if(v %in% names(d)) as.character(haven::as_factor(d[[v]])) else rep(NA_character_,nrow(d))
state_name <- function(x) {x<-tools::toTitleCase(tolower(trimws(x)));x[grepl('abuja|^fct',x,ignore.case=TRUE)]<-'FCT';x}
key <- function(...) do.call(paste,c(list(...),sep=':'))
assert_unique <- function(d,cols,label) {if(anyDuplicated(d[,..cols]))stop('Non-unique ',label,' key: ',paste(cols,collapse=','));invisible(TRUE)}
join_safe <- function(x,y,by,label) {assert_unique(y,by,label);n<-nrow(x);z<-merge(x,y,by=by,all.x=TRUE,sort=FALSE,suffixes=c('','.joined'));stopifnot(nrow(z)==n);z}
read_cache <- function(name) readRDS(file.path(BASE,'cache',paste0(name,'.rds')))
save_cache <- function(d,name) saveRDS(d,file.path(BASE,'cache',paste0(name,'.rds')),compress=FALSE)

refit_atomic_write <- function(path,fun) {
  tmp <- tempfile(tmpdir=dirname(path))
  on.exit(if(file.exists(tmp)) unlink(tmp))
  fun(tmp)
  if (!file.rename(tmp,path)) stop("Unable to publish ",path)
}
