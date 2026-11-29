script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))
source(file.path(dirname(normalizePath(script)),'setup.R'))
Rcpp::sourceCpp(file.path(here,'monthly_arg_measures.cpp'),cacheDir=file.path(out,'rcpp_cache'))
fits<-list(current=readRDS(file.path(out,'inputs/baseline_fit.rds')),nominal=readRDS(file.path(out,'results/fit.rds')))
spotobs<-read.csv(file.path(out,'inputs/spot_observations.csv'))
annualobs<-read.csv(file.path(out,'inputs/annual_forward_observations.csv'))
annualobs<-aggregate(observed~month+measure+bin,annualobs,mean)
spotrows<-annualrows<-ratiolist<-surveyrows<-list();checks<-list()
for(label in names(fits)) {
 r<-fits[[label]];p<-r$parameters;states<-r$filter$states;g<-grid_for(p)
 cf<-evaluate_cdfs(coefficients(p,g,TRUE),p,g,panel$cuts,states)
 nc<-lapply(list(c(0,60),c(0,120),c(60,120)),function(wi)
  arg_cdf(arg_coefficients(p,g$u,wi[1],wi[2],TRUE,TRUE),g$u,g$w,panel$cuts,states))
 for(t in seq_along(panel$months)) {
  for(h in c('5y','10y'))for(measure in c('real','nominal')) {
   hi<-match(h,c('5y','10y'));edges<-panel$groups[[t]][[hi]]$edges+1L
   cdf<-if(measure=='nominal')nc[[hi]]else cf[[hi]]
   obs<-spotobs[spotobs$month==panel$months[t]&spotobs$horizon==h&spotobs$measure==measure,]
   obs<-obs[order(obs$bin),];stopifnot(nrow(obs)==8)
   spotrows[[length(spotrows)+1]]<-data.frame(model=label,month=panel$months[t],horizon=h,measure=measure,
    bin=1:8,observed=obs$observed,fitted=diff(c(0,cdf[t,edges],1)))
  }
  for(z in panel$groups[[t]])if(z$source>0) {
   pr<-diff(c(0,cf[[z$map+1]][t,z$edges+1L],1));w<-1/z$mean_probabilities;w<-w/mean(w)
   surveyrows[[length(surveyrows)+1]]<-data.frame(model=label,month=panel$months[t],source=z$label,
    bin=seq_along(pr),observed=z$probabilities,fitted=pr,weight=w)
  }
  for(h in c('5y','10y','5y5y'))for(measure in c('real','nominal'))for(cut in c(0,3,3.5,4,5)) {
   cols<-switch(h,'5y'=c(3,1),'10y'=c(5,2),'5y5y'=c(4,6));ci<-match(cut,panel$cutoffs_pct)
   qcdf<-if(measure=='real')cf[[cols[2]]] else nc[[match(h,c('5y','10y','5y5y'))]]
   pv<-cf[[cols[1]]][t,ci];qv<-qcdf[t,ci];if(cut>0){pv<-1-pv;qv<-1-qv}
   ratiolist[[length(ratiolist)+1]]<-data.frame(model=label,month=panel$months[t],horizon=h,
    pricing_measure=measure,cutoff_pct=cut,p=pv,q=qv,ratio=pv/qv)
  }
 }
 # Evaluate the excluded annual marginals under both their ORIGINAL nominal
 # payment-date measures and the historical HRR annual adjustment.
 ag<-quadrature(.25,8,120);cuts<-panel$cuts[match(-1:5,panel$cutoffs_pct)]
 for(measure in c('nominal','HRR_adjusted')) {
  a<-lapply(6:10,function(j) {
   co<-arg_window_coefficients(p,as.complex(ag$u),12*(j-1),12*j,12*j,
    if(measure=='nominal')12*j else 12*(j-1))
   arg_cdf(co,ag$u,ag$w,cuts,states)
  });a<-Reduce('+',a)/5
  for(t in seq_along(panel$months)) {
   ob<-annualobs[annualobs$month==panel$months[t]&annualobs$measure==measure,];ob<-ob[order(ob$bin),]
   annualrows[[length(annualrows)+1]]<-data.frame(model=label,month=panel$months[t],measure=measure,bin=1:8,
    observed=ob$observed,fitted=diff(c(0,a[t,],1)))
  }
 }
 # Independent nominal/real change-of-numeraire check: for a spot average Y,
 # phi_n(u)=phi_r(u+i*H/1200)/phi_r(i*H/1200).
 error<-0
 for(H in c(60L,120L)) {
  freq<-c(0,.01,.1,.5,1,3,6)
  nominal<-arg_coefficients(p,freq,0,H,TRUE,TRUE)
  shifted<-arg_window_coefficients(p,as.complex(freq+1i*H/1200),0,H,H,0)
  z<-shifted[1,,drop=FALSE]
  shifted<-sweep(shifted,2,as.vector(z),'-')
  error<-max(error,abs(nominal-shifted))
 }
 checks[[label]]<-data.frame(model=label,nominal_tilt_coefficient_error=error,
  gamma=p['gamma'],gaussian_5y_sd=sqrt(60)*r$gaussian_monthly_sd,negative_updates=r$filter$negative_updates)
 stopifnot(error<1e-10)
}
spots<-do.call(rbind,spotrows);ann<-do.call(rbind,annualrows);ratios<-do.call(rbind,ratiolist);surveys<-do.call(rbind,surveyrows)
score<-function(a)100*sqrt(mean((a$fitted-a$observed)^2))
scores<-do.call(rbind,lapply(split(spots,interaction(spots$model,spots$horizon,spots$measure,drop=TRUE)),function(a)
 data.frame(model=a$model[1],object=paste0('spot_',a$horizon[1]),measure=a$measure[1],rmse_pp=score(a))))
scores<-rbind(scores,do.call(rbind,lapply(split(ann,interaction(ann$model,ann$measure,drop=TRUE)),function(a)
 data.frame(model=a$model[1],object='annual_forward_heldout',measure=a$measure[1],rmse_pp=score(a)))))
ss<-do.call(rbind,lapply(split(surveys,interaction(surveys$model,surveys$source,drop=TRUE)),function(a)
 data.frame(model=a$model[1],source=a$source[1],rmse_pp=score(a),inverse_p_rmse_pp=100*sqrt(mean(a$weight*(a$fitted-a$observed)^2)))))
write.csv(spots,file.path(out,'results/spot_fit.csv'),row.names=FALSE)
write.csv(ann,file.path(out,'results/annual_forward_fit.csv'),row.names=FALSE)
write.csv(ratios,file.path(out,'results/ratios.csv'),row.names=FALSE)
write.csv(subset(ratios,month==tail(panel$months,1)),file.path(out,'results/latest_ratios.csv'),row.names=FALSE)
write.csv(surveys,file.path(out,'results/survey_fit.csv'),row.names=FALSE)
write.csv(ss,file.path(out,'results/survey_scores.csv'),row.names=FALSE)
write.csv(scores,file.path(out,'results/fit_scores.csv'),row.names=FALSE)
write.csv(do.call(rbind,checks),file.path(out,'validation/measure_checks.csv'),row.names=FALSE)
old<-read.csv(file.path(out,'../paper/inputs/reference_annual_forward_fit.csv'))
old<-subset(old,model=='independent');cur<-subset(ann,model=='current'&measure=='HRR_adjusted')
j<-match(paste(cur$month,cur$bin),paste(old$month,old$bin))
stopifnot(max(abs(cur$observed-old$observed[j]))<1e-10,max(abs(cur$fitted-old$fitted[j]))<1e-8)
print(scores);print(ss);print(do.call(rbind,checks));print(subset(ratios,month==tail(panel$months,1)&cutoff_pct>=4&horizon!='10y'))
