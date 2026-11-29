script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))
source(file.path(dirname(normalizePath(script)),'setup.R'))
fit<-readRDS(file.path(out,'results/fit.rds'))
stopifnot(length(fit$best$z)==14,length(panel$months)==166,fit$parameters['gamma']<10)
decoded<-decode(fit$best$z)
stopifnot(max(abs(decoded$parameters-fit$parameters))<1e-12)
fresh<-filter_values(fit$parameters,fit$tau,TRUE)
ll_error<-abs(fresh$loglik-fit$filter$loglik)
state_error<-max(abs(fresh$states-fit$filter$states))
stopifnot(ll_error<1e-7,state_error<1e-9)
mom<-moment_values(decoded)
stopifnot(abs(mom[1]-targets$annual_mean_log_growth)<1e-12,
          abs(mom[2]-targets$target_five_year_sd)<1e-12,
          abs(mom[3]-targets$annual_sd_log_growth)<1e-12)
# Reconstruct long-history consumption moments from the packaged US levels.
jst<-read.csv(file.path(out,'inputs/JST_USA_consumption_1870_2017.csv'))
annual<-diff(log(jst$rconpc));five<-diff(log(jst$rconpc),lag=5)
stopifnot(nrow(jst)==148,length(five)==143,length(annual)==147,
          abs(mean(five)/5-targets$annual_mean_log_growth)<1e-12,
          abs(sd(five)-targets$target_five_year_sd)<1e-12,
          abs(sd(annual)-targets$annual_sd_log_growth)<1e-12)
# Recompute HAC matrices and interval propagation from the saved score/Jacobian arrays.
u<-readRDS(file.path(out,'results/nominal_uncertainty.rds'))
scores<-sweep(u$scores,2,colMeans(u$scores));T<-nrow(scores)
hac<-function(L) {
    B<-crossprod(scores)
    if(L>0)for(k in seq_len(L)) {
        C<-crossprod(scores[(k+1):T,,drop=FALSE],scores[1:(T-k),,drop=FALSE])
        B<-B+(1-k/(L+1))*(C+t(C))
    }
    (B+t(B))/2
}
hac_error<-max(vapply(c(0,6,12,18),function(L)max(abs(hac(L)-u$covariances[[if(L==0)'White'else paste0('NW',L)]])),numeric(1)))
stopifnot(hac_error<1e-10)
vf<-u$base$filter_variance
vp<-pmax(0,rowSums((u$jacobian%*%u$covariances$NW12)*u$jacobian))
se<-sqrt(vf+vp);lo<-u$base$values-qnorm(.975)*se;hi<-u$base$values+qnorm(.975)*se
islog<-u$base$rows$transform=='log'
lo<-ifelse(islog,exp(lo),plogis(lo));hi<-ifelse(islog,exp(hi),plogis(hi))
tab<-subset(u$table,method=='NW12')
band_error<-max(abs(tab$lower-lo),abs(tab$upper-hi))
stopifnot(band_error<1e-10,any(vf>0),any(vp>0))
# Independently evaluate every dated real and nominal tail ratio.
g<-grid_for(fit$parameters);ratio_error<-numeric()
for(h in c('5y','10y','5y5y')) {
    wi<-switch(h,'5y'=c(0,60),'10y'=c(0,120),'5y5y'=c(60,120))
    P<-arg_cdf(arg_coefficients(fit$parameters,g$u,wi[1],wi[2],FALSE),g$u,g$w,panel$cuts,fresh$states)
    for(measure in c('real','nominal')) {
        Q<-arg_cdf(arg_coefficients(fit$parameters,g$u,wi[1],wi[2],TRUE,measure=='nominal'),g$u,g$w,panel$cuts,fresh$states)
        z<-subset(tab,kind=='ratio'&horizon==h&pricing_measure==measure)
        ii<-cbind(match(z$month,panel$months),match(z$cutoff_pct,panel$cutoffs_pct))
        pv<-P[ii];qv<-Q[ii];high<-z$tail=='high';pv[high]<-1-pv[high];qv[high]<-1-qv[high]
        ratio_error<-c(ratio_error,max(abs(pv/qv-z$value)))
    }
}
stopifnot(max(ratio_error)<1e-9)
result<-data.frame(months=166,parameters=14,loglik=fresh$loglik,gamma=fit$parameters['gamma'],
                  refilter_loglik_error=ll_error,refilter_state_error=state_error,
                  JST_moment_error=max(abs(mom-fit$moments)),HAC_error=hac_error,
                  interval_error=band_error,tail_ratio_error=max(ratio_error))
write.csv(result,file.path(out,'validation/release_checks.csv'),row.names=FALSE)
print(result,digits=12)
