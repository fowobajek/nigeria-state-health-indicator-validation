suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
indicators <- c("zero","stunting","nonfacility","unmet")
titles <- c(zero="Zero dose",stunting="Stunting",nonfacility="Nonfacility delivery",
            unmet="Unmet need")
bayes <- c("spatial","nonspatial")
learners <- c("trend","ridge","graph")
methods4 <- c(bayes,"carry2018",learners)
labels4 <- c(spatial="Spatial",nonspatial="Nonspatial",carry2018="2018 carried forward",
             trend="Regularised trend",ridge="Contextual ridge",graph="Graph Laplacian")
covars <- c("education","poverty","urban","distance","sanitation")
B <- 2000L
P <- 9999L
seeds <- 20261212L + seq_len(B)
say <- function(...) message(format(Sys.time(), "%H:%M:%S "), ...)
check <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call.=FALSE)
close_to <- function(x,y,what,tol=1e-11) {
  check(length(x)>0 && length(x)==length(y) && all(is.finite(x)) &&
        all(is.finite(y)) && max(abs(x-y))<tol, paste("Mismatch in",what))
}
cell <- function(x) paste(x$year,x$outcome,x$state,sep="/")
unique_key <- function(d,by) check(!anyDuplicated(d[,..by]) && all(complete.cases(d[,..by])),
                                    paste("Missing or repeated key",paste(by,collapse=", ")))
by_state <- function(x,states) {
  i <- match(states,x$state)
  check(length(i)==nrow(x) && !anyNA(i) && !anyDuplicated(i),"Incomplete area alignment")
  x[i]
}
ci <- function(x) unname(quantile(x,c(.025,.975),type=7))
read_inputs <- function(folder) {
  csv <- function(n) fread(file.path(folder,paste0(n,".csv")))
  d <- csv("Table_direct_estimates")
  v <- csv("Table_model_estimates")
  ctx <- csv("area_context")
  adj <- csv("queen_adjacency")
  states <- adj$state
  W <- as.matrix(adj[,-1])
  unique_key(d,c("state","year","outcome"))
  unique_key(v,c("state","outcome","model"))
  unique_key(ctx,c("state","year"))
  check(length(states)==37L && !anyDuplicated(states) && "FCT" %in% states &&
        identical(colnames(W),states) && all(W==t(W)) && all(W %in% 0:1) &&
        all(diag(W)==0) && sum(W)==174 && qr(diag(rowSums(W))-W)$rank==36,
        "Expected the original connected binary queen graph")
  expected <- CJ(year=c(2008L,2013L,2018L,2024L),outcome=indicators,state=states)
  expected <- expected[!(year==2008 & outcome=="unmet")]
  check(setequal(cell(d),cell(expected)) && nrow(v)==296 &&
        setequal(v$model,bayes) && nrow(ctx)==148 &&
        all(is.finite(as.matrix(ctx[,..covars]))) &&
        all(d$logit_se>0 & is.finite(d$logit_se)) &&
        all(v$estimate>=0 & v$estimate<=1),"Incomplete estimates or contexts")
  for(nm in bayes) {
    check(isTRUE(csv(paste0(nm,"_convergence"))$convergence_pass),
          paste("Point fit not accepted:",nm))
  }
  d <- merge(d,ctx,by=c("state","year"),all.x=TRUE,sort=FALSE)
  check(all(complete.cases(d)),"Incomplete state-year join")
  list(d=d, v=v, states=states, W=W)
}

# Rolling-origin validation. Train one regression per outcome with a common
# penalty selected across available outcome-fold cells. No validation labels in X.
# Logit response uses the existing effective-n correction. All training cells
# have equal loss weight. Slopes and state intercepts are regularised.
predict_penalised <- function(train,test,states,W,kind,lambda,gamma) {
  check(max(train$year)<min(test$year) && !any(test$year<2013),
        "Non-temporal training split")
  design <- function(z) {
    X <- cbind(intercept=1,decade=(z$year-2013)/10)
    if(kind!="trend") {
      C <- as.matrix(z[,..covars])
      X <- cbind(X,sweep(sweep(C,2,mu,"-"),2,sc,"/"))
    }
    cbind(X,diag(length(states))[match(z$state,states),,drop=FALSE])
  }
  mu <- colMeans(train[,..covars])
  sc <- vapply(train[,..covars],sd,numeric(1))
  sc[!is.finite(sc)|sc<1e-10] <- 1
  X <- design(train)
  penalty <- diag(lambda,ncol(X))
  penalty[1,1] <- 0
  if(kind=="graph") {
    j <- tail(seq_len(ncol(X)),length(states))
    penalty[j,j] <- penalty[j,j] + gamma*(diag(rowSums(W))-W)
  }
  coef <- solve(crossprod(X)+penalty,crossprod(X,train$logit))
  as.numeric(plogis(design(test)%*%coef))
}
comparators <- function(d,states,W) {
  history <- d[year<2024]
  future <- d[year==2024,c("state","year","outcome",covars),with=FALSE]
  tuning <- predictions <- list()
  for(kind in learners) {
    grid <- CJ(lambda=c(.1,1,10,100),gamma=if(kind=="graph") c(.1,1,10,100) else 0)
    losses <- list()
    for(yr in c(2013L,2018L)) for(k in indicators) {
      tr <- history[year<yr & outcome==k]
      if(!nrow(tr)) next # No 2008 unmet-need target.
      te <- by_state(history[year==yr & outcome==k],states)
      vals <- vapply(seq_len(nrow(grid)),function(j) {
        est <- predict_penalised(tr,te[,c("year","state",covars),with=FALSE],
                                  states,W,kind,grid$lambda[j],grid$gamma[j])
        mean((te$prevalence-est)^2)
      },numeric(1))
      losses[[length(losses)+1L]] <- data.table(model=kind,validation_year=yr,
        outcome=k,lambda=grid$lambda,gamma=grid$gamma,MSE=vals)
    }
    z <- rbindlist(losses)
    z[,cv_MSE:=mean(MSE),by=.(lambda,gamma)]
    check(all(is.finite(z$cv_MSE)) && nrow(z)==7*nrow(grid),"Incomplete temporal tuning")
    best <- z[order(cv_MSE,-lambda,-gamma)][1]
    z[,selected:=lambda==best$lambda & gamma==best$gamma]
    tuning[[kind]] <- z
    for(k in indicators) {
      target <- by_state(future[outcome==k],states)
      pr <- predict_penalised(history[outcome==k],target,states,W,kind,best$lambda,best$gamma)
      predictions[[paste(kind,k)]] <- data.table(state=states,outcome=k,model=kind,estimate=pr)
    }
  }
  list(pred=rbindlist(predictions),tuning=rbindlist(tuning))
}

# Check original eligibility and preserve zero-domain PSUs. 2024 multipliers
# use exactly the IR row order, strata, RNG and seeds of survey-only.
survey_reference <- function(h,d,states) {
  a <- h$area_data()
  check(all(a$y %in% 0:1) && all(is.finite(a$wt)&a$wt>0),"Invalid survey records")
  cells <- a[,.(n=.N,events=sum(y),psus=uniqueN(psu),prevalence=sum(wt*y)/sum(wt),
                 mass=sum(wt)),by=.(state,outcome,year)]
  idx <- match(cell(d),cell(cells))
  check(nrow(cells)==nrow(d) && !anyNA(idx),"Survey cell mismatch")
  for(nm in c("n","events","psus","prevalence")) close_to(d[[nm]],cells[[nm]][idx],nm)
  flow <- cells[,.(records=sum(n),events=sum(events),areas=.N),by=.(year,outcome)]
  f <- h$design_frame()[year==2024L]
  check(nrow(f)==1380L && uniqueN(f$strata)==74L && min(f[,.N,by=strata]$N)>=2L &&
        !anyDuplicated(f$psu),"Unexpected 2024 survey frame")
  u <- a[year==2024]
  ref <- rbindlist(lapply(indicators,function(k) by_state(d[year==2024 & outcome==k],states)))
  rows <- match(cell(u),cell(ref))
  cols <- match(u$psu,f$psu)
  check(!anyNA(rows) && !anyNA(cols) && u[,all(uniqueN(state)==1),by=psu][,all(V1)],
        "Invalid 2024 domain or cluster")
  totals <- function(val) Matrix::sparseMatrix(i=rows,j=cols,x=val,dims=c(nrow(ref),nrow(f)))
  den <- totals(u$wt)
  num <- totals(u$wt*u$y)
  ref[,weight_mass:=as.numeric(Matrix::rowSums(den))]
  ref[,domain_share:=weight_mass/sum(weight_mass),by=outcome]
  close_to(as.numeric(Matrix::rowSums(num))/ref$weight_mass,ref$prevalence,"PSU totals")
  Y <- matrix(NA_real_,nrow(ref),B,dimnames=list(cell(ref),as.character(seeds)))
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  for(i in seq.int(1L,B,by=100L)) {
    j <- i:min(i+99L,B)
    M <- vapply(seeds[j],function(s) h$design_multipliers(f,s,f),numeric(nrow(f)))
    denom <- as.matrix(den%*%M)
    check(all(is.finite(denom)&denom>0),"Empty state domain. No draws dropped.")
    Y[,j] <- as.matrix(num%*%M)/denom
    if(max(j)%%500==0) say("Joint 2024 survey draws ",max(j),"/",B)
  }
  check(all(is.finite(Y)&Y>=0&Y<=1),"Invalid replicate prevalence")
  ref[,survey_low:=apply(Y,1,quantile,.025)]
  ref[,survey_high:=apply(Y,1,quantile,.975)]
  list(ref=ref,draws=Y,flow=flow,design=f[,.(PSUs=.N),by=strata])
}
# Audit vaccination ascertainment and distinguish unknown and absent responses.
ascertainment <- function(h,expected) {
  x <- rbindlist(lapply(c(2008L,2013L,2018L,2024L),function(yr) {
    k <- h$raw(yr,"KR")
    getv <- function(v) h$getn(k,v)
    age <- getv("b19")
    age[is.na(age)] <- (getv("v008")-getv("b3"))[is.na(age)]
    z <- data.table(year=yr,state=h$state_name(h$getlab(k,"sstate")),
                    h3=getv("h3"),wt=getv("v005")/1e6,
                    alive=getv("b5")==1,age_months=age)
    z[alive==TRUE & age_months %in% 12:23 & is.finite(wt) & wt>0]
  }))
  summarise_h3 <- function(z,keys) z[, .(eligible=.N,known=sum(h3 %in% 0:3),
    zero=sum(h3 %in% 0),card=sum(h3 %in% c(1,3)),recall=sum(h3 %in% 2),
    unknown=sum(h3 %in% 8),missing_or_other=sum(!h3 %in% c(0:3,8)),
    lower_all_unknown_vaccinated=sum(wt*(h3 %in% 0))/sum(wt),
    upper_all_unknown_unvaccinated=sum(wt*(!h3 %in% 1:3))/sum(wt)),by=keys]
  s <- summarise_h3(x,c("year","state"))
  v <- merge(s,expected[outcome=="zero"],by=c("year","state"))
  check(nrow(v)==148 && all(v$known==v$n & v$zero==v$events),"H3 eligibility mismatch")
  list(area=s,total=summarise_h3(x,"year"))
}
# Column 1 is the unperturbed estimate. Columns 2 through B+1 are paired draws.
# Calibration is linear on the probability scale, observed = a + b*predicted.
metrics <- function(pred,Y,w) {
  w <- w/sum(w)
  avg <- function(z) as.numeric(crossprod(w,z))
  err <- pred-Y
  mse <- avg(err^2)
  dx <- pred-sum(w*pred)
  check(sum(w*dx^2)>1e-14,"Calibration undefined for constant prediction")
  slope <- avg(dx*Y)/sum(w*dx^2)
  cbind(MSE=mse, RMSE=sqrt(mse), MAE=avg(abs(err)),mean_error=avg(err),
        intercept=avg(Y)-slope*sum(w*pred),slope=slope)
}
summarise_scores <- function(x) {
  limits <- apply(x[-1,,drop=FALSE],2,ci)
  data.table(metric=colnames(x),estimate=as.numeric(x[1,]),
             lower_95=as.numeric(limits[1,]),upper_95=as.numeric(limits[2,]),
             bootstrap_se=as.numeric(apply(x[-1,,drop=FALSE],2,sd)),
             unit=ifelse(colnames(x)=="MSE","proportion squared",
                    ifelse(colnames(x)=="slope","ratio","proportion")))
}
verify_option <- function(sc,option) {
  saved <- fread(file.path(option,"paired_evaluation_draws.csv"))
  est <- fread(file.path(option,"Table_conditional_error_2024.csv"))
  check(nrow(saved)==B && identical(saved$replicate,seq_len(B)) &&
        all(saved$seed==seeds) && nrow(est)==9,"survey-only IDs or seeds differ")
  for(nm in c(bayes,"spatial_minus_nonspatial")) {
    x <- if(nm %in% bayes) sc[[nm]] else sc$spatial-sc$nonspatial
    for(measure in c("MSE","RMSE","MAE")) {
      keyname <- paste(nm,measure,sep="_")
      close_to(x[-1,measure],saved[[keyname]],keyname)
      old <- est[target==keyname]
      close_to(c(x[1,measure],ci(x[-1,measure]),sd(x[-1,measure])),
               c(old$estimate,old$lower_95,old$upper_95,old$bootstrap_se),keyname)
    }
  }
  say("Reproduced ",B," survey-only draws and all nine summaries")
}
moran <- function(e,W,perms) {
  z <- e-mean(e)
  factor_i <- length(z)/(sum(W)*sum(z^2))
  obs <- factor_i*sum(z*(W%*%z))
  null <- -1/(length(z)-1)
  sim <- matrix(z[perms],nrow=length(z))
  values <- factor_i*colSums(sim*(W%*%sim))
  data.table(I=obs,expected=null,permutations=length(values),
             p_two_sided=(1+sum(abs(values-null)>=abs(obs-null)))/(1+length(values)))
}
evaluate <- function(ref,draws,pred,states,W,option) {
  scores <- contrasts <- influence <- residuals <- space <- raw_scores <- list()
  set.seed(720842L)
  perm <- replicate(P,sample.int(length(states)))
  for(k in indicators) {
    z <- by_state(ref[outcome==k],states)
    Y <- cbind(z$prevalence,draws[match(cell(z),rownames(draws)),,drop=FALSE])
    X <- setNames(lapply(methods4,function(nm)
      by_state(pred[outcome==k & model==nm],states)$estimate),methods4)
    for(nm in methods4) {
      e <- X[[nm]]-z$prevalence
      id <- paste(k,nm)
      residuals[[id]] <- data.table(outcome=k,model=nm,state=states,
          n=z$n,effective_n=z$effective_n,observed=z$prevalence,low=z$survey_low,
          high=z$survey_high,predicted=X[[nm]],error_pp=100*e,
          squared_error_share=e^2/sum(e^2))
      space[[id]] <- cbind(data.table(outcome=k,model=nm),moran(e,W,perm))
    }
    weights <- list(equal=rep(1,nrow(z)),survey_domain=z$domain_share)
    if("population" %in% names(z)) weights$external_population <- z$population
    for(wt in names(weights)) {
      sc <- lapply(X,metrics,Y=Y,w=weights[[wt]])
      if(k=="zero" && wt=="equal") verify_option(sc,option)
      for(nm in methods4) {
        id <- paste(k,wt,nm)
        scores[[id]] <- cbind(data.table(outcome=k,weighting=wt,model=nm),
                              summarise_scores(sc[[nm]]))
        raw_scores[[id]] <- sc[[nm]][-1,,drop=FALSE]
      }
      for(pair in combn(methods4,2,simplify=FALSE)) {
        left <- pair[1]; right <- pair[2]
        delta <- (sc[[left]]-sc[[right]])[,c("MSE","RMSE","MAE"),drop=FALSE]
        id <- paste(k,wt,left,right)
        contrasts[[id]] <- cbind(data.table(outcome=k,weighting=wt,first=left,second=right),
                                 summarise_scores(delta))
        if(wt=="equal") {
          # Exclude an evaluation area. Do not retrain any model.
          one <- function(x) {
            a <- abs(x-z$prevalence)
            m <- (sum(a^2)-a^2)/(length(a)-1)
            cbind(MSE=m,RMSE=sqrt(m),MAE=(sum(a)-a)/(length(a)-1))
          }
          leave <- one(X[[left]])-one(X[[right]])
          influence[[id]] <- rbindlist(lapply(colnames(leave),function(metric_id) {
            full <- delta[1,metric_id]
            data.table(outcome=k,first=left,second=right,omitted=states,
                       metric=metric_id,original=full,without_area=leave[,metric_id],
                       change=leave[,metric_id]-full,reversal=leave[,metric_id]*full<0)
          }))
        }
      }
    }
  }
  m <- rbindlist(space)
  m[,p_BH_all:=p.adjust(p_two_sided,method="BH")]
  list(performance=rbindlist(scores),contrasts=rbindlist(contrasts),
       influence=rbindlist(influence),residuals=rbindlist(residuals),moran=m,raw=raw_scores)
}

# Conditional posterior predictions already exist. Read post-warmup samples only.
# No compiler, sampler or posterior simulation. Check all 296 means and limits.
read_samples <- function(path) {
  fit <- readRDS(path)
  v <- rstan::extract(fit,permuted=FALSE,inc_warmup=FALSE)
  check(length(dim(v))==3 && dim(v)[2]==4L && dim(v)[1]==4000L,
        "Expected four chains of 4,000 retained samples")
  j <- unlist(lapply(1:4,function(k) paste0("probability[",1:37,",",k,"]")))
  check(all(j %in% dimnames(v)[[3]]),"Missing ordered probability draws")
  v[,,j,drop=FALSE]
}
# Predict the empirical logit of the withheld survey estimate, conditional on
# the saved sampling SE. The score is a marginal density on that logit scale.
obs_model <- function(p,observed,se) {
  eta <- qlogis(p)
  check(all(is.finite(eta)) && is.finite(se) && se>0,"Invalid logit or sampling error")
  cdf <- function(x) mean(pnorm(x,eta,se))
  q <- function(prob) uniroot(function(x) cdf(x)-prob,
                              c(min(eta)-10*se,max(eta)+10*se),tol=1e-7)$root
  ell <- dnorm(observed,eta,se,log=TRUE)
  peak <- max(ell)
  c(log_score=peak+log(mean(exp(ell-peak))),pit=cdf(observed),
    low_logit=q(.025),high_logit=q(.975))
}
posterior_checks <- function(cache,ref,v,states) {
  saved <- lapply(setNames(bayes,bayes),function(nm) {
    say("Reading saved ",nm," chains")
    read_samples(file.path(cache,paste0("states_full_",nm,".rds")))
  })
  obs <- mc <- drops <- mean_se <- list()
  for(j in seq_along(indicators)) {
    k <- indicators[j]
    z <- by_state(ref[outcome==k],states)
    linear <- chain_error <- list()
    for(nm in bayes) {
      idx <- (j-1L)*length(states)+seq_along(states)
      arr <- saved[[nm]][,,idx,drop=FALSE]
      A <- matrix(arr,ncol=length(states))
      mu <- colMeans(A)
      orig <- by_state(v[outcome==k & model==nm],states)
      close_to(mu,orig$estimate,"posterior means")
      limits <- apply(A,2,ci)
      close_to(limits[1,],orig$lower,"lower credible limits")
      close_to(limits[2,],orig$upper,"upper credible limits")
      e <- mu-z$prevalence
      # Gradient of loss at the posterior mean times each centred draw.
      # Retain original iteration and chain axes for autocorrelation-aware MCSE.
      lin <- sweep(A,2,mu,"-")
      linear[[nm]] <- list(MSE=2*e/length(e),RMSE=e/(length(e)*sqrt(mean(e^2))),
                          MAE=sign(e)/length(e))
      linear[[nm]] <- lapply(linear[[nm]],function(g)
        matrix(lin%*%g,nrow=dim(arr)[1],ncol=dim(arr)[2]))
      chain_error[[nm]] <- t(vapply(1:4,function(i) {
        omit <- apply(arr[,-i,,drop=FALSE],3,mean)-z$prevalence
        c(MSE=mean(omit^2),RMSE=sqrt(mean(omit^2)),MAE=mean(abs(omit)))
      },numeric(3)))
      id <- paste(k,nm)
      mean_se[[id]] <- data.table(outcome=k,model=nm,state=states,
        estimate=mu,mcse=vapply(seq_along(states),function(i)
          as.numeric(posterior::mcse_mean(arr[,,i])),numeric(1)))
      o <- t(vapply(seq_along(states),function(i)
        obs_model(A[,i],z$logit[i],z$logit_se[i]),numeric(4)))
      obs[[id]] <- cbind(data.table(outcome=k,model=nm,state=states,
         survey_logit=z$logit,survey_logit_se=z$logit_se,
         survey_inside_latent_band=z$prevalence>=orig$lower & z$prevalence<=orig$upper),
         as.data.table(o))
    }
    for(measure in c("MSE","RMSE","MAE")) {
      first <- linear$spatial[[measure]]
      second <- linear$nonspatial[[measure]]
      se1 <- as.numeric(posterior::mcse_mean(first))
      se2 <- as.numeric(posterior::mcse_mean(second))
      loss <- function(nm) {
        err <- by_state(v[outcome==k & model==nm],states)$estimate-z$prevalence
        switch(measure,MSE=mean(err^2),RMSE=sqrt(mean(err^2)),MAE=mean(abs(err)))
      }
      delta <- loss("spatial")-loss("nonspatial")
      id <- paste(k,measure)
      mc[[id]] <- data.table(outcome=k,metric=measure,spatial_minus_nonspatial=delta,
        spatial_mcse=se1,nonspatial_mcse=se2,independent_mcse=sqrt(se1^2+se2^2),
        aligned_mcse=as.numeric(posterior::mcse_mean(first-second)))
      changes <- chain_error$spatial[,measure]-chain_error$nonspatial[,measure]
      drops[[id]] <- data.table(outcome=k,metric=measure,omitted_chain=1:4,
        spatial=chain_error$spatial[,measure],nonspatial=chain_error$nonspatial[,measure],
        difference=changes,full_difference=delta,reversal=changes*delta<0)
    }
  }
  rr <- rbindlist(obs)
  rr[,inside_predictive:=survey_logit>=low_logit & survey_logit<=high_logit]
  mm <- rbindlist(mc)
  check(all(is.finite(mm$aligned_mcse)) && all(is.finite(mm$independent_mcse)),
        "Non-finite Monte Carlo error estimate")
  list(predictive=rr,coverage=rr[,.(areas=.N,inside_latent=sum(survey_inside_latent_band),
       inside_predictive=sum(inside_predictive),fraction=mean(inside_predictive),
       mean_log_score=mean(log_score),mean_PIT=mean(pit)),by=.(outcome,model)],
       mcse=mm,by_chain=rbindlist(drops),prediction_mcse=rbindlist(mean_se))
}

# Additional descriptive checks use probabilities and percentage points, never
# data-dependent corrections to frozen 2024 predictions.
drift_checks <- function(d,results) {
  x <- d[outcome=="zero"]
  vars <- c("prevalence",covars)
  a <- melt(x,id.vars=c("state","year"),measure.vars=vars,variable.name="indicator")
  wide <- dcast(a,state+indicator~year,value.var="value")
  wide[,change_2018_2024_pp:=100*(`2024`-`2018`)]
  wide[,outside_training_range:=`2024`<pmin(`2008`,`2013`,`2018`) |
         `2024`>pmax(`2008`,`2013`,`2018`)]
  w <- dcast(results[outcome=="zero"],state~model,value.var="error_pp")
  list(context_change=wide,changes=merge(wide[indicator=="prevalence"],w,by="state"),
       context_summary=wide[,.(mean_change_pp=mean(change_2018_2024_pp),
           areas_outside_own_history=sum(outside_training_range)),by=indicator])
}

validation <- function(opt) {
  h <- globalenv()
  parent <- file.path(study,"validation")
  dir.create(parent,showWarnings=FALSE,recursive=TRUE)
  ext <- ""
  tag <- paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",Sys.getpid())
  dest <- file.path(parent,tag)
  stage <- tempfile(".working_",tmpdir=parent)
  check(!file.exists(dest) && dir.create(stage),"Cannot create separate output folder")
  on.exit(if(dir.exists(stage)) say("Incomplete outputs retained at ",stage),add=TRUE)
  emit <- function(x,n) {
    path <- file.path(stage,paste0(n,".csv"))
    check(!file.exists(path) && nrow(x)>0,paste("Invalid export",n))
    fwrite(x,path,na="NA")
  }
  obj <- read_inputs(study)
  say("Tuning post hoc comparators on 2013 and 2018 only")
  fits <- comparators(obj$d,obj$states,obj$W)
  emit(fits$tuning,"Table_temporal_tuning")
  pred <- rbindlist(list(obj$v[,.(state,outcome,model,estimate)],
    obj$d[year==2018,.(state,outcome,model="carry2018",estimate=prevalence)],fits$pred),
    use.names=TRUE)
  unique_key(pred,c("outcome","state","model"))
  check(nrow(pred)==888 && all(is.finite(pred$estimate)&pred$estimate>=0&pred$estimate<=1),
        "Incomplete point predictions")
  say("Checking four cohort definitions against 555 archived cells")
  sv <- survey_reference(h,obj$d,obj$states)
  invisible(gc())
  a <- ascertainment(h,obj$d)
  emit(a$area,"Table_H3_ascertainment_by_area")
  emit(a$total,"Table_H3_ascertainment")
  if(nzchar(ext)) {
    pop <- fread(ext)
    unique_key(pop,c("state","outcome","year"))
    check(nrow(pop)==148 && is.numeric(pop$population) && all(is.finite(pop$population)&
      pop$population>0) && setequal(cell(pop),cell(sv$ref)),"Expected 148 matching positive 2024 population counts")
    sv$ref[,population:=pop$population[match(cell(sv$ref),cell(pop))]]
  }
  emit(sv$flow,"Table_denominators")
  emit(sv$design,"Table_2024_strata")
  emit(sv$ref,"Table_reference_and_weights")
  say("Assessing errors, paired differences, calibration, influence and residual clustering")
  out <- evaluate(sv$ref,sv$draws,pred,obj$states,obj$W,opt)
  for(nm in setdiff(names(out),"raw")) emit(out[[nm]],paste0("Table_",nm))
  emit(out$contrasts[weighting=="equal" & outcome=="zero" & first %in% bayes &
      second %in% c("nonspatial","carry2018")],"Table_zero_dose_key_comparisons")
  saveRDS(list(seeds=seeds,reference=sv$draws,performance=out$raw),
          file.path(stage,"aggregate_evaluation_draws.rds"),compress=FALSE)
  drift <- drift_checks(obj$d,out$residuals)
  for(nm in names(drift)) emit(drift[[nm]],paste0("Table_",nm))
  checks <- posterior_checks(cache,sv$ref,obj$v,obj$states)
  for(nm in names(checks)) emit(checks[[nm]],paste0("Table_",nm))

  writeLines(capture.output(sessionInfo()),file.path(stage,"sessionInfo.txt"))
  check(!file.exists(dest) && file.rename(stage,dest),"Could not publish output directory")
  say("Completed evaluation: ",dest)
}
