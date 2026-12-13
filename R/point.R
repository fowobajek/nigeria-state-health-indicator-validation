# Convergence-aware spatial refits. Never relax the scientific diagnostic gate.
spatial_review_settings <- function(bootstrap=FALSE) {
 if(PROFILE=='integration')return(list(chains=4L,warmup=100L,retained=100L,attempts=1L,adapt_delta=.995,max_treedepth=14L))
 list(chains=4L,warmup=if(bootstrap)2000L else 4000L,retained=if(bootstrap)2000L else 4000L,
  attempts=if(bootstrap)3L else 2L,adapt_delta=.995,max_treedepth=14L)
}
spatial_review_model <- function() {
 file<-file.path(BASE,'stan','multivariate_bym2_collapsed.stan');stamp<-unname(tools::md5sum(file))
 if(exists('REVIEW_SPATIAL_MODEL',envir=.GlobalEnv,inherits=FALSE)){
  old<-get('REVIEW_SPATIAL_MODEL',envir=.GlobalEnv);if(identical(old$hash,stamp))return(old$model)
 }
 model<-rstan::stan_model(file=file);assign('REVIEW_SPATIAL_MODEL',list(hash=stamp,model=model),envir=.GlobalEnv);model
}
spatial_review_fit_pair <- function(sd,study_id='states',bootstrap=FALSE,seed=SEED,export=TRUE,model=NULL,record_attempt=NULL) {
 if(is.null(model))model<-spatial_review_model()
 settings<-spatial_review_settings(bootstrap);fits<-list();passes<-logical();attempt_log<-list()
 for(name in c('spatial','nonspatial')){
  dat<-collapsed_stan_data(sd$data);dat$spatial<-as.integer(name=='spatial')
  for(attempt in seq_len(settings$attempts)){
   warmup<-settings$warmup*2L^(attempt-1L);retained<-settings$retained*2L^(attempt-1L)
   log_msg('states ',name,if(bootstrap)' bootstrap'else' primary',' fit attempt ',attempt,'; ',warmup,' warmup + ',retained,' retained per chain')
   m<-rstan::sampling(model,data=dat,pars=c('C','sufficient_residual'),include=FALSE,
    chains=settings$chains,cores=min(CORES,settings$chains),iter=warmup+retained,warmup=warmup,
    seed=seed+attempt-1L,control=list(adapt_delta=settings$adapt_delta,max_treedepth=settings$max_treedepth),refresh=if(bootstrap)0 else 200)
   dg<-as.data.table(posterior::summarise_draws(posterior::as_draws_array(m)))
   sampler<-rstan::get_sampler_params(m,inc_warmup=FALSE)
   div<-sum(vapply(sampler,function(x)sum(x[,'divergent__']),numeric(1)))
   depth<-sum(vapply(sampler,function(x)sum(x[,'treedepth__']>=settings$max_treedepth),numeric(1)))
   pass<-spatial_convergence_pass(dg,div)
   # Saturated tree depth is recorded and also requires investigation.
   pass<-pass&&depth==0
   attempt_log[[paste(name,attempt)]]<-data.table(model=name,attempt=attempt,warmup=warmup,retained=retained,
    convergence_pass=pass,divergences=div,treedepth_hits=depth,max_rhat=max(dg$rhat),min_bulk_ESS=min(dg$ess_bulk),min_tail_ESS=min(dg$ess_tail))
   if(!is.null(record_attempt))record_attempt(attempt_log[[paste(name,attempt)]])
   if(export){
    refit_atomic_write(file.path(BASE,'cache',paste0(study_id,'_',PROFILE,'_',name,'.rds')),function(p)saveRDS(m,p))
    write_csv(as.data.table(summary(m)$summary,keep.rownames='parameter'),file.path(OUT,study_id,paste0(name,'MCMC_diagnostics.csv')))
    write_csv(dg,file.path(OUT,study_id,paste0(name,'_rank_diagnostics.csv')))
    write_csv(data.table(convergence_pass=pass,divergences=div,treedepth_hits=depth,
     rule='All diagnostics finite; Rhat < 1.01; bulk/tail ESS > 400; zero divergences and saturated tree depths'),file.path(OUT,study_id,paste0(name,'_convergence.csv')))
    write_csv(rbindlist(attempt_log,use.names=TRUE),file.path(OUT,study_id,'sampling_attempts.csv'))
   }
   if(pass)break
  }
  fits[[name]]<-m;passes[name]<-pass

 }
 pred<-if(all(passes))lapply(fits,function(m)rstan::extract(m,pars='probability')$probability)else NULL
 list(pred=pred,convergence_pass=all(passes))
}

read_boundary <- function(path) {
  layers <- grep("[.]shp$",unzip(path,list=TRUE)$Name,value=TRUE,ignore.case=TRUE)
  geo <- do.call(rbind,lapply(layers,function(x)
    sf::st_read(paste0("/vsizip/",normalizePath(path),"/",x),quiet=TRUE)))
  geo <- sf::st_make_valid(geo)
  geo$state <- state_name(geo$REGNAME)
  geo
}
point <- function(inputs) {
  extract_domains(inputs)
  frame <- design_frame()
  d <- area_data()
  idx <- match(d$psu,frame$psu)
  stopifnot(!anyNA(idx), all(d$year==frame$year[idx]))
  d[,strata:=frame$strata[idx]]
  sets <- frame[,.(PSUs=.N,strata=uniqueN(strata)),by=year]
  stopifnot(all(sets$PSUs==c(886,896,1389,1380)),all(sets$strata==c(74,73,74,74)))
  write_csv(sets,file.path(study,"survey_design.csv"))
  context <- area_context()
  write_csv(context,file.path(study,"area_context.csv"))
  est <- area_estimates(d,frame=frame)
  stopifnot(nrow(est$direct)==555L)
  write_csv(est$direct,file.path(study,"Table_direct_estimates.csv"))
  write_csv(historical_blocks(est),file.path(study,"historical_covariances.csv"))
  geo <- read_boundary(inputs$shape)
  sd <- stan_area_data(est,context,geo)
  stopifnot(sum(sd$adjacency)==174)
  save_cache(list(frame=frame,d=d,boundaries=geo,
    keys=sort(key(est$direct$year,est$direct$state,est$direct$outcome))),"training")
  fitted <- spatial_review_fit_pair(sd)
  if(!fitted$convergence_pass)stop("A point fit failed its diagnostic gate")
  results <- rbindlist(lapply(names(fitted$pred),function(nm) {
    a <- fitted$pred[[nm]]
    rbindlist(lapply(1:4,function(k)data.table(state=sd$test$state,
      outcome=c('zero','stunting','nonfacility','unmet')[k],model=nm,
      estimate=apply(a[,,k],2,mean),lower=apply(a[,,k],2,quantile,.025),
      upper=apply(a[,,k],2,quantile,.975))))
  }))
  write_csv(results,file.path(study,"Table_model_estimates.csv"))
  ref <- est$direct[year==2024 & outcome=="zero"]
  errors <- results[outcome=="zero",.(equal_state_MSE=mean((estimate-ref$prevalence[match(state,ref$state)])^2)),by=model]
  write_csv(errors,file.path(study,"Table_primary_error.csv"))
}

# Format historical measurement-error inputs from an existing area_estimates object.
# This function draws no samples and fits no model. Upper triangles are sufficient.
historical_blocks <- function(est) {
  d <- as.data.frame(est$direct)
  b <- est$replicates
  stopifnot(nrow(d)==nrow(b), ncol(b)==1000L)
  hist <- unique(d[d$year < 2024L,c("year","state")])
  hist <- hist[order(hist$year,hist$state),]
  stopifnot(nrow(hist)==111L)
  number <- function(x) sprintf("%.17g",x)
  out <- lapply(seq_len(nrow(hist)), function(i) {
    ix <- which(d$year==hist$year[i] & d$state==hist$state[i])
    label <- as.character(d$outcome[ix])
    k <- length(ix)
    expected <- c("zero","stunting","nonfacility","unmet")[seq_len(k)]
    stopifnot(identical(label,expected),k==if(hist$year[i]==2008L) 3L else 4L)
    raw <- cov(t(b[ix,,drop=FALSE]),use="pairwise.complete.obs")
    ev <- eigen(raw,symmetric=TRUE)
    fit <- ev$vectors %*% diag(pmax(ev$values,1e-6)) %*% t(ev$vectors)
    stopifnot(all(is.finite(raw)),max(abs(sqrt(diag(raw))-d$logit_se[ix]))<1e-12,
              min(eigen(fit,symmetric=TRUE,only.values=TRUE)$values)>0)
    j <- which(upper.tri(raw,diag=TRUE),arr.ind=TRUE)
    data.frame(year=hist$year[i],state=hist$state[i],row_indicator=label[j[,1]],
               column_indicator=label[j[,2]],raw_covariance=number(raw[j]),
               fitted_covariance=number(fit[j]),
               eigenvalues_floored=sum(ev$values<1e-6),
               stringsAsFactors=FALSE)
  })
  result <- do.call(rbind,out)
  stopifnot(nrow(result)==962L)
  result
}
