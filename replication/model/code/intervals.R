script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))
source(file.path(dirname(normalizePath(script)),'setup.R'))
dest<-out;args<-commandArgs(trailingOnly=TRUE);label<-if(length(args))args[1]else'nominal'
stopifnot(label%in%c('nominal','current'));nominal_mode<-label=='nominal'
fitted<-readRDS(file.path(out,if(nominal_mode)'results/fit.rds'else'inputs/baseline_fit.rds'))
curv<-readRDS(file.path(out,if(nominal_mode)'results/curvature.rds'else'inputs/baseline_curvature.rds'))
if(!nominal_mode)panel<-readRDS(file.path(out,'inputs/panel_real_reference.rds'))
filter_values<-function(p,tau,keep=FALSE,fine=FALSE) {
 g<-grid_for(p,fine)
 arg_extended_filter(p,g$u,g$w,panel$cuts,panel$groups,tau*panel$source_scales,keep,panel$cpi_lag2,nominal_spots=nominal_mode)
}
if(!is.finite(curv$diagnostic$newton_decrement)||curv$diagnostic$newton_decrement>.1)stop('Insufficient local convergence for confidence bands')
zc<-fitted$best$z;free<-seq_len(14)
J<-diag(zc*(1-zc)/(fitted$anchor*(1-fitted$anchor)))%*%fitted$M%*%fitted$W
Vz<-J%*%solve(curv$H)%*%t(J)
Rcpp::sourceCpp(file.path(dest,'code/uncertainty.cpp'),cacheDir=file.path(dest,'rcpp_cache'))
basis<-t(chol((Vz+t(Vz))/2));n<-ncol(basis);nt<-length(panel$months);nc<-length(panel$cuts)
decode_local<-function(a){z<-zc;z[free]<-zc[free]+drop(basis%*%a);decode(z)}
spec<-do.call(rbind,lapply(c('5y','10y','5y5y'),function(h)
 data.frame(horizon=h,tail=rep(c('high','low'),each=4),cutoff_pct=c(3,3.5,4,5,-1,0,.5,1))))
spec<-rbind(transform(spec,pricing_measure='real'),transform(spec,pricing_measure='nominal'))
state_variance<-function(grad,covariances,times) vapply(seq_len(nrow(grad)),function(i)
 max(0,drop(grad[i,]%*%covariances[[times[i]]][1:3,1:3]%*%grad[i,])),numeric(1))
# Build a fixed feature design once; each numerical derivative then uses only
# vectorized CDF extraction, rather than rebuilding thousands of data frames.
parts<-list()
for(t in seq_len(nt))for(z in panel$groups[[t]]) {
 B<-length(z$probabilities);map<-z$map;if(nominal_mode&&map<2)map<-map+6;cols<-map*nc+z$edges+1L;ww<-1/z$mean_probabilities;ww<-ww/mean(ww)
 parts[[length(parts)+1]]<-data.frame(kind='bin',month=panel$months[t],source=z$label,bin=seq_len(B),
  horizon='',tail='',pricing_measure=if(z$source==0)if(nominal_mode)'nominal'else'real'else'physical',cutoff_pct=NA_real_,observed=z$probabilities,weight=ww,
  time=t,upper_col=c(cols,0L),lower_col=c(0L,cols))
}
bd<-do.call(rbind,parts)
rd<-do.call(rbind,lapply(seq_len(nrow(spec)),function(j) {
 h<-spec$horizon[j];maps<-switch(h,'5y'=c(3,1),'10y'=c(5,2),'5y5y'=c(4,6));if(spec$pricing_measure[j]=='nominal')maps[2]<-switch(h,'5y'=7,'10y'=8,'5y5y'=9);cut<-match(spec$cutoff_pct[j],panel$cutoffs_pct)
 data.frame(kind='ratio',month=panel$months,source='',bin=NA_integer_,horizon=h,tail=spec$tail[j],pricing_measure=spec$pricing_measure[j],
  cutoff_pct=spec$cutoff_pct[j],observed=NA_real_,weight=NA_real_,time=seq_len(nt),
  cp=(maps[1]-1)*nc+cut,cq=(maps[2]-1)*nc+cut,sign=if(spec$tail[j]=='high')-1 else 1)
}))
metadata<-c('kind','month','source','bin','horizon','tail','pricing_measure','cutoff_pct','observed','weight')
feature_values<-function(d,derivatives=FALSE) {
 p<-d$parameters;f<-filter_values(p,d$tau,TRUE);g<-grid_for(p)
 a<-arg_all_probability_derivatives(p,g$u,g$w,panel$cuts,f$states)
 extract<-function(col,time,endpoint) {v<-rep(endpoint,length(col));i<-which(col>0);v[i]<-a$cdf[cbind(time[i],col[i])];v}
 bin<-extract(bd$upper_col,bd$time,1)-extract(bd$lower_col,bd$time,0)
 pv<-a$cdf[cbind(rd$time,rd$cp)];qv<-a$cdf[cbind(rd$time,rd$cq)]
 high<-rd$sign<0;pv[high]<-1-pv[high];qv[high]<-1-qv[high]
 stopifnot(all(is.finite(c(bin,pv,qv))),min(bin,pv,qv)>0,max(bin,pv,qv)<1)
 values<-c(qlogis(bin),log(pv/qv),qlogis(pv),qlogis(qv))
 ans<-list(values=values,contributions=f$contributions,loglik=f$loglik,parameters=p,filter=f)
 if(derivatives) {
  gradbin<-gradp<-gradq<-NULL
  for(k in 1:3) {
   extractg<-function(col,time) {v<-numeric(length(col));i<-which(col>0);v[i]<-a$gradient[cbind(time[i],col[i],k)];v}
   gradbin<-cbind(gradbin,(extractg(bd$upper_col,bd$time)-extractg(bd$lower_col,bd$time))/(bin*(1-bin)))
   gradp<-cbind(gradp,rd$sign*a$gradient[cbind(rd$time,rd$cp,k)])
   gradq<-cbind(gradq,rd$sign*a$gradient[cbind(rd$time,rd$cq,k)])
  }
  ans$state_gradient<-rbind(gradbin,gradp/pv-gradq/qv,gradp/(pv*(1-pv)),gradq/(qv*(1-qv)))
  meta<-bd[,metadata];ratio<-rd[,metadata];pp<-qq<-ratio;pp$kind<-'P';qq$kind<-'Q'
  ans$rows<-rbind(meta,ratio,pp,qq);ans$rows$value<-c(bin,pv/qv,pv,qv)
  ans$rows$transform<-c(rep('logit',nrow(bd)),rep('log',nrow(rd)),rep('logit',2*nrow(rd)))
  ans$times<-c(bd$time,rep(rd$time,3))
  ans$filter_variance<-state_variance(ans$state_gradient,f$covariances,ans$times)
 }
 ans
}
clock0<-proc.time()[['elapsed']];zero<-rep(0,n);d0<-decode_local(zero);base<-feature_values(d0,TRUE)
stopifnot(abs(base$loglik-fitted$filter$loglik)<1e-6,abs(sum(base$contributions)-base$loglik)<1e-8)
differentiate<-function(step,features=TRUE) {
 scores<-matrix(NA_real_,nt,n);jac<-if(features)matrix(NA_real_,length(base$values),n)else NULL
 for(j in seq_len(n)) {
  ap<-am<-zero;ap[j]<-step;am[j]<- -step
  p<-feature_values(decode_local(ap));m<-feature_values(decode_local(am))
  scores[,j]<-(p$contributions-m$contributions)/(2*step)
  if(features)jac[,j]<-(p$values-m$values)/(2*step)
 }
 list(scores=scores,jacobian=jac)
}
deriv1<-differentiate(.001);deriv2<-differentiate(.002)
score_error<-max(abs(deriv1$scores-deriv2$scores))/max(1,max(abs(deriv1$scores)))
feature_error<-max(abs(deriv1$jacobian-deriv2$jacobian))/max(1,max(abs(deriv1$jacobian)))
stopifnot(score_error<.005,feature_error<.005)
scores<-deriv1$scores;G<-deriv1$jacobian
# The chosen coordinates whiten the saved observed-information covariance.
# Consequently the SUM negative Hessian is identity and the sandwich is B_L.
# No additional 1/T factor: B_L below is a sum of score cross products.
score_centered<-sweep(scores,2,colMeans(scores))
hac<-function(L) {
 B<-crossprod(score_centered)
 if(L>0)for(k in seq_len(L)) {
  C<-crossprod(score_centered[(k+1):nt,,drop=FALSE],score_centered[1:(nt-k),,drop=FALSE])
  B<-B+(1-k/(L+1))*(C+t(C))
 }
 B<-(B+t(B))/2;stopifnot(min(eigen(B,symmetric=TRUE,only.values=TRUE)$values)> -1e-9);B
}
covariances<-c(list(information=diag(n)),setNames(lapply(c(0,6,12,18),hac),c('White','NW6','NW12','NW18')))
tables<-lapply(names(covariances),function(method) {
 V<-covariances[[method]];vp<-pmax(0,rowSums((G%*%V)*G));vf<-base$filter_variance
 se<-sqrt(vp+vf);b<-base$rows;lo<-base$values-qnorm(.975)*se;hi<-base$values+qnorm(.975)*se
 islog<-b$transform=='log';b$lower<-ifelse(islog,exp(lo),plogis(lo));b$upper<-ifelse(islog,exp(hi),plogis(hi))
 b$filter_variance<-vf;b$parameter_variance<-vp;b$method<-method;b$model<-label
 b
})
table<-do.call(rbind,tables)
# State-derivative check on each feature on one state direction, including bins.
h<-1e-6;fplus<-fminus<-base$filter;fplus$states[,1]<-fplus$states[,1]+h;fminus$states[,1]<-fminus$states[,1]-h
gr<-grid_for(base$parameters)
plus<-arg_all_probability_derivatives(base$parameters,gr$u,gr$w,panel$cuts,fplus$states)$cdf
minus<-arg_all_probability_derivatives(base$parameters,gr$u,gr$w,panel$cuts,fminus$states)$cdf
exact<-arg_all_probability_derivatives(base$parameters,gr$u,gr$w,panel$cuts,base$filter$states)$gradient[,,1]
state_error<-max(abs((plus-minus)/(2*h)-exact))/max(1,max(abs(exact)))
stopifnot(state_error<1e-5)
diagnostic<-data.frame(model=label,months=nt,parameters=n,loglik=base$loglik,score_step_error=score_error,
 feature_step_error=feature_error,state_gradient_error=state_error,max_total_score=max(abs(colSums(scores))),
 median_NW12_sd_ratio=median(sqrt(diag(covariances$NW12))),elapsed_seconds=proc.time()[['elapsed']]-clock0)
saveRDS(list(table=table,base=base,scores=scores,jacobian=G,covariances=covariances,basis=basis,
 z=zc,free=free,diagnostic=diagnostic),file.path(dest,'results',paste0(label,'_uncertainty.rds')))
write.csv(table,file.path(dest,'results',paste0(label,'_intervals.csv')),row.names=FALSE)
write.csv(diagnostic,file.path(dest,'validation',paste0(label,'_checks.csv')),row.names=FALSE)
print(diagnostic)
