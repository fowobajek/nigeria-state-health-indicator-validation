# Component-wise implementation of the six historical sampling budgets.
# Discover which components fail on the current system instead of replaying past IDs.
budgets <- data.frame(stage=1:6,warmup=c(2000L,4000L,8000L,8000L,8000L,16000L),
  retained=c(2000L,4000L,8000L,16000L,32000L,64000L))
prepare_draw <- function(inputs,id) {
  mult <- copy(inputs$frame)
  mult[, mult:=design_multipliers(mult, SEED+700000L+id, inputs$frame)]
  ix <- match(inputs$d$psu,mult$psu)
  stopifnot(!anyNA(ix))
  a <- copy(inputs$d)
  a[,wt:=wt*mult$mult[ix]]
  ee <- area_estimates(a[wt>0], B=B_EVAL,frame=inputs$frame)
  stopifnot(identical(sort(key(ee$direct$year,ee$direct$state,ee$direct$outcome)),inputs$keys))
  ss <- stan_area_data(ee,area_context(mult),inputs$boundaries,write_adjacency=FALSE)
  ref <- ee$direct[year==2024 & outcome=="zero"]
  observed <- ref$prevalence[match(ss$test$state,ref$state)]
  stopifnot(length(observed)==37L,all(is.finite(observed)))
  list(data=collapsed_stan_data(ss$data),observed=observed)
}

sample_attempt <- function(model,draw,name,id,stage) {
  settings <- spatial_review_settings(TRUE)
  dat <- draw$data
  dat$spatial <- as.integer(name=="spatial")
  warmup <- budgets$warmup[stage]
  retained <- budgets$retained[stage]
  seed <- SEED+800000L+id+stage-1L
  fit <- rstan::sampling(model,data=dat,pars=c("C","sufficient_residual"),include=FALSE,
    chains=settings$chains,cores=1L,iter=warmup+retained,warmup=warmup,seed=seed,
    control=list(adapt_delta=settings$adapt_delta,max_treedepth=settings$max_treedepth),refresh=0)
  assess_attempt(fit, draw$observed, name, id, stage, seed)
}

assess_attempt <- function(fit, observed, name, id, stage, seed) {
  settings <- spatial_review_settings(TRUE)
  warmup <- budgets$warmup[stage]
  retained <- budgets$retained[stage]
  pars <- rstan::get_sampler_params(fit,inc_warmup=FALSE)
  stopifnot(length(pars)==4L,all(vapply(pars,nrow,integer(1))==retained))
  div <- sum(vapply(pars,function(x)sum(x[,"divergent__"]),numeric(1)))
  depth <- sum(vapply(pars,function(x)sum(x[,"treedepth__"]>=settings$max_treedepth),numeric(1)))
  # Summarise every saved scalar, including generated quantities and lp__.
  # Small blocks avoid a second full draws array for long chains.
  vars <- fit@sim$fnames_oi
  blocks <- split(vars,ceiling(seq_along(vars)/8))
  dg <- rbindlist(lapply(blocks,function(v) {
    a <- rstan::extract(fit,pars=v,permuted=FALSE,inc_warmup=FALSE)
    as.data.table(posterior::summarise_draws(posterior::as_draws_array(a),
      rhat=posterior::rhat,ess_bulk=posterior::ess_bulk,ess_tail=posterior::ess_tail,.cores=1L))
  }))
  stopifnot(setequal(dg$variable,vars),nrow(dg)==length(vars),length(vars)>0L)
  pass <- spatial_convergence_pass(dg,div) && depth==0
  score <- NA_real_
  if (pass) {
    # These are the same posterior means of zero-dose probability used by the original pair.
    labels <- sprintf("probability[%d,1]",seq_along(observed))
    p <- rstan::extract(fit,pars=labels,permuted=FALSE,inc_warmup=FALSE)
    stopifnot(identical(unname(dimnames(p)[[3]]),labels))
    score <- mean((apply(p,3,mean)-observed)^2)
    stopifnot(is.finite(score))
  }
  failed <- dg[!is.finite(rhat)|!is.finite(ess_bulk)|!is.finite(ess_tail)|rhat>=1.01|ess_bulk<=400|ess_tail<=400]
  list(summary=data.table(replicate=id,model=name,stage=stage,seed=seed,warmup=warmup,
      retained=retained,converged=pass,mse=score,divergences=div,treedepth_hits=depth,
      max_rhat=max(dg$rhat),min_bulk_ESS=min(dg$ess_bulk),min_tail_ESS=min(dg$ess_tail)),
       failed_parameters=failed)
}

refit <- function() {
  path <- file.path(study,"refits")
  dir.create(path,showWarnings=FALSE)
  inputs <- read_cache("training")
  fitted_model <- spatial_review_model()
  history <- vector("list",B_REFIT)
  for(id in seq_len(B_REFIT)){
    draw <- NULL
    scores <- c(spatial=NA_real_,nonspatial=NA_real_)
    for(name in names(scores)) {
      for(stage in seq_len(nrow(budgets))) {
        f <- file.path(path,sprintf("draw_%03d_%s_%d.rds",id,name,stage))
        if(file.exists(f)) {
          saved <- readRDS(f)
        } else {
          if(is.null(draw)) draw <- prepare_draw(inputs,id)
          log_msg("Refit ",id," of ",B_REFIT," ",name,", budget ",stage)
          saved <- sample_attempt(fitted_model,draw,name,id,stage)
          refit_atomic_write(f,function(p)saveRDS(saved,p))
        }
        row <- saved$summary
        stopifnot(nrow(row)==1L,row$replicate==id,row$model==name,row$stage==stage,
                  row$seed==SEED+800000L+id+stage-1L,row$retained==budgets$retained[stage],
                  row$warmup==budgets$warmup[stage])
        if(isTRUE(row$converged)){
          stopifnot(is.finite(row$mse))
          scores[name] <- row$mse
          break
        }
      }
    }
    history[[id]] <- data.table(replicate=id,spatial_MSE=scores[1],nonspatial_MSE=scores[2],
      spatial_minus_nonspatial=scores[1]-scores[2])
    write_csv(rbindlist(history[seq_len(id)]),file.path(path,"paired_results.csv"))
  }
  results <- rbindlist(history)
  accepted <- results[complete.cases(results)]
  n <- nrow(accepted)
  err <- fread(file.path(study,"Table_primary_error.csv"))
  m <- err$equal_state_MSE[match(c("spatial","nonspatial"),err$model)]
  summary <- data.table(target=names(results)[-1L],estimate=c(m,m[1]-m[2]),
    lower=NA_real_,upper=NA_real_,successful=n,requested=B_REFIT,interval_status="insufficient_refits")
  if(n>=ceiling(.95*B_REFIT)) {
    for(j in seq_len(3L)) {
      limits <- unname(quantile(accepted[[j+1L]],c(.025,.975),type=7))
      summary[j,':='(lower=limits[1],upper=limits[2],interval_status="pointwise")]
    }
  }
  write_csv(summary,file.path(path,"Table_primary_error_uncertainty.csv"))
  print(summary)
}
