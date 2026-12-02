local_file<-tryCatch(sys.frame(1)$ofile,error=function(e)NULL)
source(file.path(dirname(normalizePath(local_file)),'common.R'),local=TRUE)
Rcpp::sourceCpp(file.path(here,'monthly_arg_limit.cpp'),cacheDir=file.path(out,'rcpp_cache'),env=environment())
panel<-readRDS(file.path(out,'inputs/panel_heteroscedastic.rds'))
reference<-readRDS(file.path(out,'inputs/baseline_fit.rds'))
targets<-readRDS(file.path(out,'inputs/JST_moments.rds'))
target_sd<-targets$target_five_year_sd;target_mean_annual<-targets$annual_mean_log_growth
H<-60;target_var_annual<-targets$annual_sd_log_growth^2
serial_budget<-target_sd^2-5*target_var_annual
stopifnot(serial_budget>0)
free_names<-c('mean','half_gaussian','sigma','rate_h','half_h','cv_h','mark_mean_h',
 'rate_l','half_l','cv_l','mark_mean_l','variance_share_h','gamma','tau')
lower<-c(.5,1,.005,1e-5,.3,.05,.1,1e-5,.3,.05,.1,1e-5,1.1,.0001)
upper<-c(5,1400,1,.2,1400,30,500,.2,1400,30,500,.99999,9.99,.5)
encode<-function(v){z<-log(v);z[1]<-v[1];z}
lo<-encode(lower);hi<-encode(upper)

# In stationarity, Var(sum lambda)=v_lambda*[H+2*sum((H-j)*phi^j)].
# The expression below is the closed form; no horizon loop is needed.
variance_terms<-function(p,H=60) {
 A<-B<-numeric(2)
 for(j in 1:2) {
  s<-c('h','l')[j];rate<-p[paste0('rate_',s)];phi<-p[paste0('phi_',s)];eta<-p[paste0('eta_',s)]
  serial<-H+2*phi*((H-1)-H*phi+phi^H)/(1-phi)^2
  A[j]<-H*rate*if(j==1)1 else 2
  A[j]<-A[j]+rate*eta/(1-phi)*serial
  B[j]<-p['theta']*H*rate
 }
 list(A=A,B=B)
}
positive_root<-function(A,B,v)ifelse(v<=0,0,2*v/(B+sqrt(B*B+4*A*v)))
allocation_limits<-function(p,terms=variance_terms(p)) {
 caps<-vapply(c('h','l'),function(s) {
  arg_consumption_loading_cap(p[paste0('phi_',s)],p[paste0('eta_',s)],p[paste0('mu_',s)],
   if(s=='h')Inf else p[paste0('kappa_',s)],p['gamma'],p['delta'],p['theta'],120L)*p[paste0('mu_',s)]
 },numeric(1))
 serial<-terms$A-5*variance_terms(p,12)$A
 maxserial<-serial*caps^2
 limits<-c(lower=max(0,1-maxserial[2]/serial_budget),upper=min(1,maxserial[1]/serial_budget))
 if(limits[2]<=limits[1])return(limits)
 # Annual disaster variance is a concave function of the serial allocation.
 # Map the coordinate inside a component with nonnegative Gaussian variance.
 annual<-variance_terms(p,12)
 aa<-annual$A*serial_budget/serial;bb<-annual$B*sqrt(serial_budget/serial)
 excess<-function(w)aa[1]*w+aa[2]*(1-w)+bb[1]*sqrt(w)+bb[2]*sqrt(1-w)-target_var_annual
 fl<-excess(limits[1]);fu<-excess(limits[2])
 if(fl>=0&&fu>=0)return(c(lower=1,upper=0))
 if(fl<0&&fu>0)limits[2]<-uniroot(excess,limits,tol=1e-12)$root
 else if(fl>0&&fu<0)limits[1]<-uniroot(excess,limits,tol=1e-12)$root
 else {
  peak<-optimize(excess,limits,maximum=TRUE,tol=1e-6)
  if(peak$objective>0)limits[2]<-uniroot(excess,c(limits[1],peak$maximum),tol=1e-12)$root
 }
 limits<-limits+c(1,-1)*max(1e-12,diff(limits)*1e-10)
 limits
}
decode<-function(z) {
 v<-lo+z*(hi-lo);v[-1]<-exp(v[-1]);names(v)<-free_names
 p<-default_parameters();p['theta']<-.01;p['gamma']<-v['gamma'];p['transient']<-0
 p[c('mean','sigma')]<-v[c('mean','sigma')];p['rho']<-exp(log(.5)/v['half_gaussian'])
 for(s in c('h','l')) {
  rate<-v[paste0('rate_',s)];phi<-exp(log(.5)/v[paste0('half_',s)]);cv<-v[paste0('cv_',s)]
  p[paste0('rate_',s)]<-rate;p[paste0('phi_',s)]<-phi;p[paste0('eta_',s)]<-rate*(1-phi)*cv^2
  p[paste0('mu_',s)]<-v[paste0('mark_mean_',s)];p[paste0('kappa_',s)]<-1
 }
 terms<-variance_terms(p);limits<-allocation_limits(p,terms)
 if(limits[2]<=limits[1])stop('No feasible allocation at this risk aversion and structural parameters')
 w<-limits[1]+v['variance_share_h']*(limits[2]-limits[1])
 annual<-variance_terms(p,12);serial<-terms$A-5*annual$A
 u<-sqrt(serial_budget*c(w,1-w)/serial)
 sigma_c2<-(target_var_annual-sum(annual$A*u^2+annual$B*u))/12
 if(!is.finite(sigma_c2)||sigma_c2<=0)stop('Annual target leaves no positive Gaussian variance')
 p[c('beta_h','beta_l')]<-u/p[c('mu_h','mu_l')]
 g<-target_mean_annual/12+sum(u*p[c('rate_h','rate_l')])
 list(parameters=p,tau=unname(v['tau']),variance_share=unname(w),loss_mean=u,
  drift_month=unname(g),gaussian_monthly_sd=sqrt(unname(sigma_c2)),coordinates=v,allocation_limits=limits)
}
coordinates<-function(p,tau,w=NULL) {
 terms<-variance_terms(p);u<-p[c('beta_h','beta_l')]*p[c('mu_h','mu_l')]
 if(is.null(w)){serial<-terms$A-5*variance_terms(p,12)$A;w<-serial[1]*u[1]^2/sum(serial*u^2)}
 limits<-allocation_limits(p,terms);fraction<-(w-limits[1])/(limits[2]-limits[1])
 if(!is.finite(fraction)||fraction<=0||fraction>=1)stop('Allocation outside the feasible component')
 values<-c(p['mean'],log(.5)/log(p['rho']),p['sigma'],
  p['rate_h'],log(.5)/log(p['phi_h']),sqrt(p['eta_h']/(p['rate_h']*(1-p['phi_h']))),p['mu_h'],
  p['rate_l'],log(.5)/log(p['phi_l']),sqrt(p['eta_l']/(p['rate_l']*(1-p['phi_l']))),p['mu_l'],
  fraction,p['gamma'],tau)
 (encode(unname(values))-lo)/(hi-lo)
}
grid_cache<-new.env(parent=emptyenv())
grid_for<-function(p,fine=FALSE) {
 variance<-vapply(c(60,120),function(H) {
  a<-(1-p['rho']^(1:H))/(1-p['rho']);p['sigma']^2*sum(a*a)/H^2
 },numeric(1))
 required<-6/sqrt(min(variance));maximum<-120*2^ceiling(log2(max(1,required/120)))
 if(maximum>3840)stop('Gaussian component requires an excessive integration range')
 if(fine)maximum<-maximum*4/3
 key<-paste(maximum,fine)
 if(!exists(key,grid_cache,inherits=FALSE))assign(key,quadrature(if(fine).5 else 1,8,maximum),grid_cache)
 get(key,grid_cache,inherits=FALSE)
}
filter_values<-function(p,tau,keep=FALSE,fine=FALSE) {
 g<-grid_for(p,fine)
 arg_extended_filter(p,g$u,g$w,panel$cuts,panel$groups,tau*panel$source_scales,keep,panel$cpi_lag2,nominal_spots=TRUE)
}
moment_values<-function(d) {
 p<-d$parameters;t<-variance_terms(p);u<-d$loss_mean
 c(mean_annual=12*(d$drift_month-sum(u*p[c('rate_h','rate_l')])),
   sd_5y=sqrt(H*d$gaussian_monthly_sd^2+sum(t$A*u^2+t$B*u)),
   sd_annual=sqrt(12*d$gaussian_monthly_sd^2+sum(variance_terms(p,12)$A*u^2+variance_terms(p,12)$B*u)))
}
consumption_variance<-function(p,state,H=60,stationary=FALSE,gaussian_sd=.04767265/sqrt(60)) {
 v<-H*gaussian_sd^2
 for(s in c('h','l')) {
  rate<-p[paste0('rate_',s)];phi<-p[paste0('phi_',s)];eta<-p[paste0('eta_',s)]
  u<-p[paste0('beta_',s)]*p[paste0('mu_',s)]
  second<-p['theta']*u+u^2*if(s=='h')1 else 2
  if(stationary) {
   serial<-H+2*sum((H-seq_len(H-1))*phi^seq_len(H-1))
   v<-v+second*H*rate+u^2*rate*eta/(1-phi)*serial
  }else {
   previous<-state[if(s=='h')2 else 3];sum_lambda<-var_sum<-0;nu<-rate*(1-phi)/eta
   for(j in seq_len(H)) {
    innovation_var<-nu*eta^2+2*phi*eta*previous
    previous<-rate*(1-phi)+phi*previous;sum_lambda<-sum_lambda+previous
    var_sum<-var_sum+innovation_var*((1-phi^(H-j+1))/(1-phi))^2
   }
   v<-v+second*sum_lambda+u^2*var_sum
  }
 }
 unname(v)
}
