script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))
out<-normalizePath(file.path(dirname(script),'..'));workspace<-normalizePath(file.path(out,'../..'));inp<-file.path(out,'inputs')
newdir<-file.path(out,'../model')
u<-readRDS(file.path(newdir,'results/nominal_uncertainty.rds'));all<-u$table
r<-readRDS(file.path(newdir,'results/fit.rds'));panel<-readRDS(file.path(inp,'panel.rds'))
saveRDS(list(fit=r,filter=r$filter,specification=r$specification),file.path(inp,'hamilton_reference.rds'))
key<-function(a)paste(a$month,a$horizon,a$tail,a$cutoff_pct,a$pricing_measure)
for(measure in c('real','nominal')) {
 z<-subset(all,kind=='ratio'&method=='NW12'&pricing_measure==measure)
 pp<-subset(all,kind=='P'&method=='NW12');qq<-subset(all,kind=='Q'&method=='NW12')
 j<-match(key(z),key(pp));k<-match(key(z),key(qq));stopifnot(!anyNA(c(j,k)))
 z$p<-pp$value[j];z$q<-qq$value[k];z$ratio<-z$value;z$lower_95<-z$lower;z$upper_95<-z$upper
 z$p_lower<-pp$lower[j];z$p_upper<-pp$upper[j]
 write.csv(z,file.path(inp,if(measure=='real')'ratios.csv'else'ratios_nominal.csv'),row.names=FALSE)
}
f<-subset(all,kind=='bin'&method=='NW12');f$fitted<-f$value
write.csv(f,file.path(inp,'fit_nominal.csv'),row.names=FALSE)

# Additional real-bin uncertainty, computed under the NEW nominal estimate.
# Finite differences include refiltering under the nominal target likelihood.
env<-new.env();env$source<-function(file,...)base::source(file,local=env,...)
source(file.path(newdir,'code/setup.R'),local=env)
Rcpp::sourceCpp(file.path(newdir,'code/uncertainty.cpp'),cacheDir=file.path(out,'rcpp_cache'),env=env)
bd<-do.call(rbind,lapply(seq_along(panel$months),function(t)do.call(rbind,lapply(1:2,function(h) {
 edges<-panel$groups[[t]][[h]]$edges+1L
 data.frame(month=panel$months[t],source=paste0('market_',c('5y','10y')[h]),bin=1:8,time=t,
  upper=c((h-1L)*length(panel$cuts)+edges,0L),lower=c(0L,(h-1L)*length(panel$cuts)+edges))
}))))
features<-function(w,keep=FALSE) {
 d<-env$decode(u$z+drop(u$basis%*%w));fil<-env$filter_values(d$parameters,d$tau,TRUE);g<-env$grid_for(d$parameters)
 a<-env$arg_all_probability_derivatives(d$parameters,g$u,g$w,panel$cuts,fil$states)
 extract<-function(cols,last) {
  v<-rep(last,nrow(bd));i<-which(cols>0);v[i]<-a$cdf[cbind(bd$time[i],cols[i])];v
 }
 pr<-extract(bd$upper,1)-extract(bd$lower,0);ans<-list(values=qlogis(pr),probabilities=pr)
 if(keep) {
  grad<-sapply(1:3,function(k) {
   one<-function(cols){v<-numeric(nrow(bd));i<-which(cols>0);v[i]<-a$gradient[cbind(bd$time[i],cols[i],k)];v}
   (one(bd$upper)-one(bd$lower))/(pr*(1-pr))
  })
  ans$filter_variance<-vapply(seq_len(nrow(bd)),function(i)
   max(0,drop(grad[i,]%*%fil$covariances[[bd$time[i]]][1:3,1:3]%*%grad[i,])),numeric(1))
 }
 ans
}
b<-features(rep(0,14),TRUE);G<-matrix(0,length(b$values),14)
for(j in 1:14) {
 a<-c<-rep(0,14);a[j]<-.001;c[j]<- -.001
 G[,j]<-(features(a)$values-features(c)$values)/.002
}
vf<-b$filter_variance;vp<-pmax(0,rowSums((G%*%u$covariances$NW12)*G));se<-sqrt(vf+vp)
real<-f[match(paste(bd$month,bd$source,bd$bin),paste(f$month,f$source,f$bin)),]
real$value<-real$fitted<-b$probabilities;real$pricing_measure<-'real'
real$lower<-plogis(b$values-qnorm(.975)*se);real$upper<-plogis(b$values+qnorm(.975)*se)
real$filter_variance<-vf;real$parameter_variance<-vp
obs<-read.csv(file.path(newdir,'inputs/spot_observations.csv'));obs<-subset(obs,measure=='real')
real$observed<-obs$observed[match(paste(real$month,real$source,real$bin),paste(obs$month,paste0('market_',obs$horizon),obs$bin))]
hrr<-read.csv(file.path(inp,'hrr_spot_comparison.csv'))
real$hrr<-hrr$model[match(paste(real$month,real$source,real$bin),paste(hrr$date,paste0('market_',hrr$horizon),hrr$bin))]
stopifnot(!anyNA(real$hrr),!anyNA(real$observed))
write.csv(real,file.path(inp,'fit.csv'),row.names=FALSE)
rmse<-do.call(rbind,lapply(split(real,interaction(real$month,real$source,drop=TRUE)),function(a)
 data.frame(month=a$month[1],source=a$source[1],model_rmse_pp=100*sqrt(mean((a$fitted-a$observed)^2)),hrr_rmse_pp=100*sqrt(mean((a$hrr-a$observed)^2)))))
write.csv(rmse,file.path(inp,'fit_rmse.csv'),row.names=FALSE)
scores<-do.call(rbind,lapply(c('model_14','HRR'),function(m)do.call(rbind,lapply(split(real,real$source),function(a)
 data.frame(model=m,source=a$source[1],rmse_pp=100*sqrt(mean(((if(m=='model_14')a$fitted else a$hrr)-a$observed)^2)))))))
write.csv(scores,file.path(inp,'fit_scores.csv'),row.names=FALSE)
file.copy(file.path(newdir,'results/fit_scores.csv'),file.path(inp,'fit_comparison.csv'),overwrite=TRUE)
file.copy(file.path(newdir,'results/survey_scores.csv'),file.path(inp,'survey_scores.csv'),overwrite=TRUE)
fw<-read.csv(file.path(newdir,'results/annual_forward_fit.csv'));a<-subset(fw,model=='nominal'&measure=='HRR_adjusted')
oldfw<-read.csv(file.path(inp,'reference_annual_forward_fit.csv'));oldfw<-subset(oldfw,model=='HRR')
j<-match(paste(a$month,a$bin),paste(oldfw$month,oldfw$bin));stopifnot(max(abs(a$observed-oldfw$observed[j]))<1e-10)
write.csv(data.frame(month=a$month,bin=a$bin,observed=a$observed,model_14=a$fitted,hrr=oldfw$fitted[j]),file.path(inp,'forward_annual.csv'),row.names=FALSE)
write.csv(data.frame(model=c('model_14','hrr'),rmse_pp=c(100*sqrt(mean((a$fitted-a$observed)^2)),100*sqrt(mean((oldfw$fitted-oldfw$observed)^2)))),file.path(inp,'forward_scores.csv'),row.names=FALSE)
write.csv(subset(fw,measure=='nominal'),file.path(inp,'forward_annual_nominal.csv'),row.names=FALSE)
dg<-vapply(1:14,function(j){a<-c<-rep(0,14);a[j]<-1e-4;c[j]<- -1e-4
 (env$decode(u$z+drop(u$basis%*%a))$parameters['gamma']-env$decode(u$z+drop(u$basis%*%c))$parameters['gamma'])/2e-4},numeric(1))
gsd<-vapply(u$covariances,function(v)sqrt(drop(t(dg)%*%v%*%dg)),numeric(1))
write.csv(data.frame(method=names(gsd),sd=gsd),file.path(inp,'gamma_sds.csv'),row.names=FALSE)
widths<-do.call(rbind,lapply(c('5y','5y5y'),function(h)do.call(rbind,lapply(names(u$covariances),function(m) {
 a<-subset(all,kind=='ratio'&tail=='high'&pricing_measure=='real'&cutoff_pct==3.5&horizon==h&method==m)
 data.frame(horizon=h,method=m,median_width=median(a$upper-a$lower))
}))))
write.csv(widths,file.path(inp,'band_widths.csv'),row.names=FALSE)
file.copy(file.path(newdir,'code/monthly_arg_limit.cpp'),file.path(out,'code/model_snapshot.h'),overwrite=TRUE)
Rcpp::sourceCpp(file.path(out,'code/conditional.cpp'),cacheDir=file.path(out,'rcpp_cache'))
cs<-list();g<-env$grid_for(r$parameters)
for(h in c('5y','5y5y')) {
 wi<-if(h=='5y')c(0,60)else c(60,120);cuts<-100*log1p(c(3,3.5,4,5)/100)
 m<-conditional_loss_moments(r$parameters,g$u,g$w,cuts,tail(r$filter$states,1),wi[1],wi[2],wi[1],wi[2])
 l<-conditional_loss_laplace(r$parameters,g$u,g$w,cuts,tail(r$filter$states,1),wi[1],wi[2],wi[1],wi[2],-1)
 cs[[h]]<-data.frame(model='nominal',horizon=h,threshold=c(3,3.5,4,5),mean_consumption_change=
  as.vector(exp(60*r$drift_month+30*r$gaussian_monthly_sd^2)*l$weighted_probability/m$probability)-1)
}
oldc<-read.csv(file.path(inp,'reference_conditional_consumption.csv'))
write.csv(rbind(oldc[,c('model','horizon','threshold','mean_consumption_change')],do.call(rbind,cs)),file.path(inp,'conditional_consumption.csv'),row.names=FALSE)
print(scores);print(gsd);print(do.call(rbind,cs))
