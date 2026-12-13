// Exact integration of all Gaussian state effects. No latent-factor sampling.
// Within-state GLS sufficient statistics preserve the full design covariance.
data {
 int<lower=2> S; int<lower=2> K; int<lower=1> P; int<lower=1> M; int<lower=1> NT;
 array[S] int<lower=1,upper=M> nobs;
 array[S] matrix[M,P] X; matrix[S,M] y;
 array[S,M] int<lower=1,upper=K> outcome;
 array[S] matrix[M,M] precision_V;
 array[S] matrix[K,M] GLS;
 matrix[S*K,S*K] B_inverse;
 matrix[S,S] spatial_cov;
 matrix[NT,P] XT; array[NT] int<lower=1,upper=S> target_state;
 int<lower=0,upper=1> spatial;
}
parameters {
 vector[K] alpha; matrix[P,K] beta;
 real<lower=0,upper=1> phi;
 // Polar coordinates separate each outcome's total state scale from its
 // shared-factor allocation. Rayleigh radius + uniform angle reproduces
 // exactly the former independent Normal loading / half-Normal residual SD.
 vector<lower=0>[K] total_sd;
 real<lower=0,upper=pi()/2> angle_anchor;
 vector<lower=-pi()/2,upper=pi()/2>[K-1] angle_free;
}
transformed parameters {
 real<lower=0> loading_anchor;
 vector[K-1] loading_free;
 vector<lower=0>[K] state_sd;
 vector[K] loading; matrix[S*K,S*K] C;
 vector[S*K] sufficient_residual;
 loading_anchor=total_sd[2]*sin(angle_anchor);
 loading[2]=loading_anchor;state_sd[2]=total_sd[2]*cos(angle_anchor);
 for(k in 1:K) if(k!=2) {
  int j=(k==1 ? 1 : k-1);
  loading_free[j]=total_sd[k]*sin(angle_free[j]);
  loading[k]=loading_free[j];state_sd[k]=total_sd[k]*cos(angle_free[j]);
 }
 for(s in 1:S) for(t in 1:S) {
  real r=(spatial==1 ? phi*spatial_cov[s,t]+(s==t ? 1-phi : 0) : (s==t ? 1.0 : 0.0));
  for(k in 1:K) for(l in 1:K) C[(s-1)*K+k,(t-1)*K+l]=r*loading[k]*loading[l]+(s==t && k==l ? square(state_sd[k]) : 0);
 }
 for(s in 1:S) {
  vector[M] resid=rep_vector(0,M);
  for(j in 1:nobs[s]) {int k=outcome[s,j];resid[j]=y[s,j]-alpha[k]-X[s][j]*beta[,k];}
  sufficient_residual[((s-1)*K+1):(s*K)]=GLS[s]*resid;
 }
}
model {
 alpha~normal(0,2.5);to_vector(beta)~normal(0,1);
 phi~beta(1,1);
 // Weibull(shape=2, scale=sqrt(2)) is Rayleigh(scale=1). Angle densities
 // are uniform on their declared intervals (normalising constants omitted).
 total_sd~weibull(2,sqrt(2.0));
 for(s in 1:S) {
  vector[M] resid=rep_vector(0,M);vector[M] within;
  vector[K] r=segment(sufficient_residual,(s-1)*K+1,K);
  for(j in 1:nobs[s]) {int k=outcome[s,j];resid[j]=y[s,j]-alpha[k]-X[s][j]*beta[,k]-r[k];}
  target+= -0.5*dot_product(resid,precision_V[s]*resid);
 }
 sufficient_residual~multi_normal_cholesky(rep_vector(0,S*K),cholesky_decompose(C+B_inverse));
}
generated quantities {
 matrix[NT,K] probability;
 vector[S*K] latent_effect;
 {
  matrix[S*K,S*K] V=C+B_inverse;
  vector[S*K] mu=C*mdivide_left_spd(V,sufficient_residual);
  matrix[S*K,S*K] CV=C-C*mdivide_left_spd(V,C);
  CV=(CV+CV')/2+diag_matrix(rep_vector(1e-10,S*K));
  latent_effect=multi_normal_rng(mu,CV);
 }
 for(t in 1:NT) {int s=target_state[t];vector[K] eta=alpha+(XT[t]*beta)'+segment(latent_effect,(s-1)*K+1,K);probability[t]=inv_logit(eta)';}
}
