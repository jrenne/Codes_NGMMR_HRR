
script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))
out<-normalizePath(file.path(dirname(normalizePath(script)),'..'))
ref<-readRDS(file.path(out,'inputs/hamilton_reference.rds'))
panel<-readRDS(file.path(out,'inputs/panel.rds'))
p<-ref$fit$parameters;states<-ref$filter$states
historical_mean<-readRDS(file.path(out,'inputs/JST_moments.rds'))$annual_mean_log_growth;sigma_month<-ref$fit$gaussian_monthly_sd
m<-unname(p[c('mu_h','mu_l')]);loss_mean<-unname(p[c('beta_h','beta_l')])*m
rates<-unname(p[c('rate_h','rate_l')]);phi<-unname(p[c('phi_h','phi_l')])
eta<-unname(p[c('eta_h','eta_l')]);kappa<-c(Inf,1)
nu<-rates*(1-phi)/eta;theta<-unname(p['theta'])
drift_month<-historical_mean/12+sum(loss_mean*rates)
clog1p<-function(z) {
 ans<-log(1+z);j<-which(abs(z)<1e-3)
 if(length(j)){v<-z[j];a<-v;for(k in 2:8)a<-a+(-1)^(k+1)*v^k/k;ans[j]<-a}
 ans
}
cexpm1<-function(z) {
 ans<-exp(z)-1;j<-which(abs(z)<1e-3)
 if(length(j)){v<-z[j];a<-v;for(k in 2:8)a<-a+v^k/factorial(k);ans[j]<-a}
 ans
}
coefficients<-function(u) {
 A<-1i*u*(H*drift_month)-.5*H*sigma_month^2*u^2
 B<-matrix(0+0i,length(u),2)
 for(s in 1:2) {
  inner<-loss_mean[s]/theta*clog1p(1i*theta*u)
  logmark<-if(is.infinite(kappa[s]))-inner else -kappa[s]*clog1p(inner/kappa[s])
  markminus1<-cexpm1(logmark)
  for(j in seq_len(H)) {
   a<-B[,s]+markminus1;d<-1-eta[s]*a
   A<-A-nu[s]*clog1p(-eta[s]*a);B[,s]<-phi[s]*a/d
  }
 }
 list(A=A,B=B)
}
gauss_grid<-function(step=1,order=8,maximum=200) {
 j<-seq_len(order-1);b<-j/sqrt(4*j*j-1);J<-matrix(0,order,order)
 J[cbind(j,j+1)]<-b;J[cbind(j+1,j)]<-b;e<-eigen(J,symmetric=TRUE)
 edge<-sort(unique(c(0,.0001,.001,.01,.05,.1,.5,seq(.5,maximum,by=step),maximum)))
 u<-w<-numeric()
 for(i in seq_len(length(edge)-1)) {
  half<-diff(edge[i+0:1])/2;mid<-mean(edge[i+0:1]);u<-c(u,mid+half*e$values);w<-c(w,half*2*e$vectors[1,]^2)
 }
 o<-order(u);list(u=u[o],w=w[o])
}
make_cdf<-function(grid) {
 co<-coefficients(grid$u)
 cf<-exp(outer(states[,2],co$B[,1])+outer(states[,3],co$B[,2])+rep(co$A,each=nrow(states)))
 list(cdf=function(x,t).5-sum(grid$w*Im(cf[t,]*exp(-1i*grid$u*x))/grid$u)/pi,grid=grid,cf=cf)
}

rows<-checks<-list()
for(H in c(60L,120L)) {
 years<-H/12
 base<-make_cdf(gauss_grid())
 fine<-make_cdf(gauss_grid(.5,10,300))
 expected<-rep(H*drift_month,nrow(states));variance<-rep(H*sigma_month^2,nrow(states))
 for(s in 1:2) {
  previous<-states[,s+1];sum_lambda<-var_sum<-rep(0,nrow(states))
  for(j in seq_len(H)) {
   innovation<-nu[s]*eta[s]^2+2*phi[s]*eta[s]*previous
   previous<-rates[s]*(1-phi[s])+phi[s]*previous
   sum_lambda<-sum_lambda+previous
   var_sum<-var_sum+innovation*((1-phi[s]^(H-j+1))/(1-phi[s]))^2
  }
  q<-theta*loss_mean[s]+loss_mean[s]^2*(1+1/kappa[s])
  expected<-expected-loss_mean[s]*sum_lambda
  variance<-variance+q*sum_lambda+loss_mean[s]^2*var_sum
 }
 small<-coefficients(c(-1e-4,0,1e-4))
 logcf<-outer(states[,2],small$B[,1])+outer(states[,3],small$B[,2])+rep(small$A,each=nrow(states))
 em<-max(abs(Im(logcf[,3]-logcf[,1])/2e-4-expected))
 ev<-max(abs(-Re(logcf[,3]-2*logcf[,2]+logcf[,1])/1e-8-variance))
 stopifnot(em<1e-7,ev<1e-7)
 co<-coefficients(-1i/years)
 mean_rate<-100*expm1(Re(co$A+drop(states[,2:3,drop=FALSE]%*%as.vector(co$B))))
 for(t in seq_len(nrow(states))) {
  f<-function(x)base$cdf(x,t)
  quant<-function(prob) {
   lo<-expected[t]-max(.5,8*sqrt(variance[t]));hi<-expected[t]+max(.5,8*sqrt(variance[t]))
   while(f(lo)>prob)lo<-lo-1
   while(f(hi)<prob)hi<-hi+1
   uniroot(function(x)f(x)-prob,c(lo,hi),tol=1e-7)$root
  }
  q<-vapply(c(.05,.1,.5),quant,numeric(1));pp<-f(0)
  e<-max(abs(vapply(c(0,q),function(x)base$cdf(x,t)-fine$cdf(x,t),numeric(1))))
  stopifnot(e<1e-5,pp>=0,pp<=1)
  rows[[length(rows)+1]]<-data.frame(month=panel$months[t],horizon_months=H,mean_annual_cagr_pct=mean_rate[t],
   gar95_annual_cagr_pct=100*expm1(q[1]/years),q10_annual_cagr_pct=100*expm1(q[2]/years),
   median_annual_cagr_pct=100*expm1(q[3]/years),probability_contraction=pp,
   expected_log_growth=expected[t],sd_log_growth=sqrt(variance[t]),maximum_grid_error=e)
 }
 checks[[length(checks)+1]]<-data.frame(horizon_months=H,mean_error=em,variance_error=ev)
}
result<-do.call(rbind,rows)
write.csv(result,file.path(out,'inputs/consumption_diagnostics.csv'),row.names=FALSE)
write.csv(do.call(rbind,checks),file.path(out,'validation/consumption_moments.csv'),row.names=FALSE)
cat('Consumption diagnostics evaluated without re-estimation; maximum CDF-grid difference',
 max(result$maximum_grid_error),'\n')
