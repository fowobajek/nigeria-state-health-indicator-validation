# Extract only variables used for the four study denominators or their contexts.
input_files <- function() {
  paths <- list.files(DATA,pattern="[.]sav$",recursive=TRUE,full.names=TRUE,ignore.case=TRUE)
  p <- gsub("\\\\","/",paths)
  yr <- vapply(strsplit(p,"/",fixed=TRUE),function(parts) {
    y <- intersect(as.character(YEARS),parts)
    if(length(y)==1L) y else NA_character_
  },character(1))
  recode <- substr(toupper(basename(p)),3L,4L)
  keep <- !is.na(yr) & recode %in% c("IR","BR","KR","HR")
  files <- data.table(year=as.integer(yr[keep]),rc=recode[keep],path=paths[keep])
  assert_unique(files,c("year","rc"),"one release per recode")
  stopifnot(nrow(files)==16L)
  shape <- list.files(DATA,"^Nigeria 2024 DHS .*zip$",full.names=TRUE,recursive=TRUE)
  stopifnot(length(shape)==1L)
  list(files=files,shape=shape)
}
raw <- function(y,r) read_cache(paste0("raw_",y,"_",r))
design_fields <- function(d,y,p='v') {
 cluster<-getn(d,paste0(p,'021'));cluster[is.na(cluster)]<-getn(d,paste0(p,'001'))[is.na(cluster)]
 st<-getn(d,paste0(p,'022'));if(length(unique(na.omit(st)))<2){st<-getn(d,paste0(p,'024'))*10+getn(d,paste0(p,'025'));log_msg('Documented legacy stratum reconstruction for ',y,' ',p)}
 data.table(year=y,wt=getn(d,paste0(p,'005'))/1e6,psu=key(y,cluster),strata=key(y,st),hh=key(y,getn(d,paste0(p,'001')),getn(d,paste0(p,'002'))),state=state_name(getlab(d,if(p=='hv')'shstate' else 'sstate')),zone=tools::toTitleCase(tolower(getlab(d,paste0(p,'024')))))
}
facility_code <- function(x,year) {yes<-if(year==2024)c(21:27,31,32,35:38,41,42,46)else c(21,22,23,26,31,32,36);no<-if(year==2024)c(11,12,33,34,96)else c(11,12,96);ifelse(x%in%yes,1L,ifelse(x%in%no,0L,NA_integer_))}

extract_domains <- function(inputs) {
  fields <- c("caseid","v001","v002","v003","v005","v008","v021","v022","v024","v025",
    "v106","v190","v467d","v502","v626a","sstate","bidx","b3","b5","b19","m15","h3","hw70",
    "hv001","hv002","hv005","hv021","hv022","hv024","hv025","shstate","hv205")
  for(i in seq_len(nrow(inputs$files))) {
    path <- inputs$files$path[i]
    nms <- names(haven::read_sav(path,n_max=0))
    keep <- nms[tolower(nms) %in% fields]
    d <- as.data.table(haven::read_sav(path,col_select=tidyselect::all_of(keep)))
    setnames(d,tolower(names(d)))
    save_cache(d,paste0("raw_",inputs$files$year[i],"_",inputs$files$rc[i]))
  }
  kids <- spouses <- births <- list()
  for (yr in YEARS) {
    kr <- raw(yr,"KR")
    x <- design_fields(kr,yr)
    x[,id:=key(yr,kr$caseid,getn(kr,"bidx"))]
    x[,alive:=getn(kr,"b5")==1]
    age <- getn(kr,"b19")
    ii <- is.na(age)
    age[ii] <- (getn(kr,"v008")-getn(kr,"b3"))[ii]
    set(x,j="age",value=age)
    v <- getn(kr,"h3")
    x[,zero:=ifelse(v %in% 0:3,as.integer(v==0),NA_integer_)]
    z <- getn(kr,"hw70")/100
    z[z< -6 | z>6] <- NA
    x[,stunting:=as.integer(z< -2)]
    x[,facility:=facility_code(getn(kr,"m15"),yr)]
    kids[[as.character(yr)]] <- x
    br <- raw(yr,"BR")
    b <- design_fields(br,yr)
    b[,mother:=key(yr,br$caseid)]
    b[,bidx:=getn(br,"bidx")]
    b[,id:=key(mother,bidx)]
    b[,birth_cmc:=getn(br,"b3")]
    b[,age_month:=getn(br,"v008")-birth_cmc]
    setorder(b,mother,birth_cmc,bidx)
    b[,recent:=birth_cmc==max(birth_cmc,na.rm=TRUE),by=mother]
    births[[as.character(yr)]] <- b
    ir <- raw(yr,"IR")
    w <- design_fields(ir,yr)
    u <- getn(ir,"v626a")
    w[,unmet:=ifelse(getn(ir,"v502")==1 & u%in%c(0:4,7:9),as.integer(u%in%1:2),NA_integer_)]
    spouses[[as.character(yr)]] <- w
  }
  save_cache(rbindlist(kids),"children")
  save_cache(rbindlist(births),"births")
  save_cache(rbindlist(spouses),"women")
}
cohort <- function(task,years=YEARS) {
 d<-copy(read_cache('children'));d<-d[year%in%years&alive==TRUE&is.finite(wt)&wt>0]
 if(task=='zero')d<-d[age>=12&age<=23&!is.na(zero)][,y:=zero]
 else d<-d[age>=0&age<60&!is.na(stunting)][,y:=stunting]
 d
}

care_cohort <- function(complete28=FALSE,require_outcome=FALSE) {
  stopifnot(!complete28,!require_outcome)
  b <- read_cache("births")[recent==TRUE & age_month>=0 & age_month<24 & wt>0]
  join_safe(b,read_cache("children")[,.(id,facility)],"id","delivery module")[!is.na(facility)]
}
design_frame <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) return(cached)
    frame <- rbindlist(lapply(c(2008,2013,2018,2024), function(yr) {
      ir <- raw(yr, 'IR')
      cluster <- getn(ir,'v021')
      cluster[is.na(cluster)] <- getn(ir,'v001')[is.na(cluster)]
      state <- getn(ir,'sstate')
      residence <- getn(ir,'v025')
      if (anyNA(cluster) || anyNA(state) || !all(residence %in% 1:2)) stop('Incomplete survey design in ',yr)
      unique(data.table(year=yr, psu=key(yr,cluster), strata=key(yr,state,residence)))
    }))
    assert_unique(frame,'psu','survey full respondent design')
    if (uniqueN(frame[year==2008,strata]) != 74L) stop('Expected 74 sampling strata in 2008')
    cached <<- frame
    frame
  }
})
design_multipliers <- function(d,seed,frame=design_frame()) {
  u <- copy(frame[year %in% unique(d$year)])
  idx <- match(d$psu,u$psu)
  if (anyNA(idx) || !all(d$strata==u$strata[idx])) stop('Cohort and resampling frame disagree')
  set.seed(seed)
  u[, multiplier := {
    n <- .N
    if(n==1L) 1 else n/(n-1)*tabulate(sample.int(n,n-1L,replace=TRUE),nbins=n)
  }, by=strata]
  u$multiplier[idx]
}
