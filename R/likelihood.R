area_data <- function() {
 z<-cohort('zero',c(2008,2013,2018,2024))[,.(year,state,psu,strata,wt,y,outcome='zero')];s<-cohort('stunting',c(2008,2013,2018,2024))[,.(year,state,psu,strata,wt,y,outcome='stunting')];c<-care_cohort(complete28=FALSE,require_outcome=FALSE);c<-c[!duplicated(mother)];c<-c[,.(year,state,psu,strata,wt,y=1-facility,outcome='nonfacility')];u<-read_cache('women')[year%in%c(2013,2018,2024)&!is.na(unmet),.(year,state,psu,strata,wt,y=unmet,outcome='unmet')];rbindlist(list(z,s,c,u))
}
area_context <- function(multipliers=NULL) {
 a<-lapply(c(2008,2013,2018,2024),function(y){d<-raw(y,'IR');o<-design_fields(d,y);if(!is.null(multipliers)){ix<-match(o$psu,multipliers$psu);if(anyNA(ix))stop('Missing context PSU multiplier');o[,wt:=wt*multipliers$mult[ix]]};o[,`:=`(education=ifelse(getn(d,'v106')%in%0:3,as.numeric(getn(d,'v106')>=2),NA_real_),poverty=ifelse(getn(d,'v190')%in%1:5,as.numeric(getn(d,'v190')<=2),NA_real_),urban=ifelse(getn(d,'v025')%in%1:2,as.numeric(getn(d,'v025')==1),NA_real_),distance=ifelse(getn(d,'v467d')%in%1:2,as.numeric(getn(d,'v467d')==1),NA_real_))];z<-o[,lapply(.SD,wm,w=wt),by=.(year,state),.SDcols=c('education','poverty','urban','distance')];h<-raw(y,'HR');hh<-design_fields(h,y,'hv');if(!is.null(multipliers)){ix<-match(hh$psu,multipliers$psu);if(anyNA(ix))stop('Missing household context PSU multiplier');hh[,wt:=wt*multipliers$mult[ix]]};hh[,sanitation:=ifelse(getn(h,'hv205')%in%c(11:15,21:23,31,41:43,96),as.numeric(getn(h,'hv205')%in%c(11,12,13,21,22,41)),NA_real_)];q<-hh[,.(sanitation=wm(sanitation,wt)),by=.(year,state)];join_safe(z,q,c('year','state'),'household context')});rbindlist(a)
}
area_estimates <- function(d,B=B_EVAL,frame=design_frame()) {
 order_out<-c('zero','stunting','nonfacility','unmet');d[,outcome:=factor(outcome,levels=order_out)];a<-d[,.(n=.N,events=sum(y),psus=uniqueN(psu),effective_n=neff(wt),prevalence=wm(y,wt)),by=.(year,state,outcome)];setorder(a,year,state,outcome);a[,logit:=qlogis((prevalence*effective_n+.5)/(effective_n+1))];idx<-key(a$year,a$state,a$outcome);reps<-matrix(NA_real_,nrow(a),B)
 # All records from a PSU receive the same replicate multiplier. Accumulate
 # weight, event weight and squared weight once per cell and PSU.
 cell<-match(key(d$year,d$state,d$outcome),idx);psu<-match(d$psu,frame$psu)
 if(anyNA(cell)||anyNA(psu)||anyNA(d$strata)||!all(d$strata==frame$strata[psu])||
    !all(d$y %in% 0:1)||!all(is.finite(d$wt)&d$wt>0))stop('Invalid study survey inputs')
 totals<-function(values)Matrix::sparseMatrix(i=cell,j=psu,x=values,dims=c(nrow(a),nrow(frame)))
 weights<-totals(d$wt);events<-totals(d$wt*d$y);squares<-totals(d$wt^2)
 for(first in seq.int(1L,B,by=64L)){
  batch<-seq.int(first,min(first+63L,B))
  mult<-vapply(batch,function(b)design_multipliers(frame,SEED+b,frame),numeric(nrow(frame)))
  w<-as.matrix(weights%*%mult)
  p<-as.matrix(events%*%mult)/w
  n<-w^2/as.matrix(squares%*%(mult^2))
  reps[,batch]<-qlogis((p*n+.5)/(n+1))
 }
 a[,logit_se:=apply(reps,1,sd,na.rm=TRUE)];list(direct=a,replicates=reps)
}
stan_area_data <- function(est,contexts,boundaries,write_adjacency=TRUE) {
 a<-est$direct;states<-sort(unique(a$state));stopifnot(length(states)==37);s<-boundaries[boundaries$REGVAR=='shstate',];s<-s[match(states,s$state),];nb<-spdep::poly2nb(sf::st_transform(s,3857),queen=TRUE);A<-spdep::nb2mat(nb,style='B',zero.policy=TRUE);Q<-diag(rowSums(A))-A;e<-eigen(Q,symmetric=TRUE);pos<-e$values>1e-7;stopifnot(sum(!pos)==1);V<-e$vectors[,pos,drop=FALSE]%*%diag(1/e$values[pos])%*%t(e$vectors[,pos,drop=FALSE]);scale<-exp(mean(log(diag(V))));V<-V/scale;ev<-eigen(V,symmetric=TRUE);root<-ev$vectors%*%diag(sqrt(pmax(ev$values,0)));dimnames(A)<-list(states,states);if(write_adjacency)write_csv(cbind(data.table(state=states),as.data.table(A)),file.path(OUT,'states','queen_adjacency.csv'))
 cells<-unique(a[,.(year,state)]);setorder(cells,year,state);contexts<-contexts[match(key(cells$year,cells$state),key(contexts$year,contexts$state))];vars<-c('education','poverty','urban','sanitation','distance');if(any(!is.finite(as.matrix(contexts[,..vars]))))stop('Area covariate harmonisation incomplete; do not silently impute state means');x<-as.matrix(contexts[,..vars]);train<-cells$year<2024;mu<-colMeans(x[train,]);sd<-apply(x[train,],2,sd);x<-sweep(sweep(x,2,mu),2,sd,'/');x<-cbind(x,time=(cells$year-2013)/10);Y<-matrix(0,nrow(cells),4);VV<-array(0,c(nrow(cells),4,4));obs<-integer(nrow(cells))
 for(i in seq_len(nrow(cells))){ix<-which(a$year==cells$year[i]&a$state==cells$state[i]);k<-length(ix);obs[i]<-k;Y[i,seq_len(k)]<-a$logit[ix];v<-cov(t(est$replicates[ix,,drop=FALSE]),use='pairwise.complete.obs');if(any(!is.finite(v)))stop('Non-estimable design covariance');ev<-eigen(v,symmetric=TRUE);v<-ev$vectors%*%diag(pmax(ev$values,1e-6))%*%t(ev$vectors);VV[i,,]<-diag(4);VV[i,seq_len(k),seq_len(k)]<-v}
 list(data=list(N=sum(train),S=37L,K=4L,P=ncol(x),NT=sum(!train),X=x[train,,drop=FALSE],XT=x[!train,,drop=FALSE],state=match(cells$state[train],states),target_state=match(cells$state[!train],states),observed=obs[train],y=Y[train,,drop=FALSE],V=VV[train,,,drop=FALSE],spatial_root=root,spatial=1L),test=cells[!train],states=states,adjacency=A)
}
spatial_convergence_pass <- function(dg,divergences) {
 required<-c('rhat','ess_bulk','ess_tail')
 if(!nrow(dg)||!all(required%in%names(dg)))return(FALSE)
 values<-as.matrix(dg[,..required])
 all(is.finite(values))&&length(divergences)==1L&&is.finite(divergences)&&divergences==0&&
  all(dg$rhat<1.01)&&all(dg$ess_bulk>400)&&all(dg$ess_tail>400)
}


# Re-express the same Gaussian model after analytically integrating state-specific
# independent effects. This reduces posterior
# dependencies without changing the observable covariance or inspecting 2024 Y.
marginal_stan_data <- function(a) {
 S<-a$S;K<-a$K;P<-a$P;counts<-vapply(seq_len(S),function(s)sum(a$observed[a$state==s]),integer(1));M<-max(counts);X<-array(0,c(S,M,P));Y<-matrix(0,S,M);O<-matrix(1L,S,M);V<-array(0,c(S,M,M))
 for(s in seq_len(S)){V[s,,]<-diag(M);pos<-0L;for(i in which(a$state==s)){k<-a$observed[i];j<-pos+seq_len(k);X[s,j,]<-matrix(a$X[i,],k,P,byrow=TRUE);Y[s,j]<-a$y[i,seq_len(k)];O[s,j]<-seq_len(k);V[s,j,j]<-a$V[i,seq_len(k),seq_len(k)];pos<-pos+k}}
 E<-eigen(a$spatial_root%*%t(a$spatial_root),symmetric=TRUE);ix<-which(E$values>1e-7);stopifnot(length(ix)==S-1);list(S=S,K=K,P=P,M=M,NT=a$NT,nobs=counts,X=X,y=Y,outcome=O,sampling_V=V,basis=E$vectors[,ix],spatial_eigenvalues=E$values[ix],XT=a$XT,target_state=a$target_state,spatial=a$spatial)
}

collapsed_stan_data <- function(a) {
 z<-marginal_stan_data(a);S<-z$S;K<-z$K;M<-z$M;GLS<-array(0,c(S,K,M));prec<-array(0,c(S,M,M));BI<-matrix(0,S*K,S*K)
 for(s in seq_len(S)){n<-z$nobs[s];stopifnot(n>=K);Z<-diag(K)[z$outcome[s,seq_len(n)],,drop=FALSE];V<-z$sampling_V[s,seq_len(n),seq_len(n)];iv<-solve(V);b<-solve(crossprod(Z,iv%*%Z));GLS[s,,seq_len(n)]<-b%*%t(Z)%*%iv;prec[s,seq_len(n),seq_len(n)]<-iv;j<-(s-1)*K+seq_len(K);BI[j,j]<-b}
 list(S=S,K=K,P=z$P,M=M,NT=z$NT,nobs=z$nobs,X=z$X,y=z$y,outcome=z$outcome,precision_V=prec,GLS=GLS,B_inverse=BI,spatial_cov=a$spatial_root%*%t(a$spatial_root),XT=z$XT,target_state=z$target_state,spatial=z$spatial)
}
