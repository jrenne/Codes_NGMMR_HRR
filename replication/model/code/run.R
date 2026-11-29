script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))
source(file.path(dirname(normalizePath(script)),'setup.R'))
baseline<-reference;curv<-readRDS(file.path(out,'inputs/baseline_curvature.rds'))
old_panel<-readRDS(file.path(out,'inputs/panel_real_reference.rds'))
old_grid<-grid_for(baseline$parameters)
old_check<-arg_extended_filter(baseline$parameters,old_grid$u,old_grid$w,old_panel$cuts,old_panel$groups,
 baseline$tau*old_panel$source_scales,FALSE,old_panel$cpi_lag2,nominal_spots=FALSE)
stopifnot(abs(old_check$loglik-baseline$filter$loglik)<1e-6)
x0<-baseline$best$z;anchor<-x0;n<-length(x0)
d0<-decode(x0);fstart<-filter_values(d0$parameters,d0$tau,TRUE)
stopifnot(max(abs(moment_values(d0)-baseline$moments))<1e-10)
cat('BASELINE',baseline$filter$loglik,'START',fstart$loglik,'gamma',d0$parameters['gamma'],'\n')
J<-diag(x0*(1-x0)/(baseline$anchor*(1-baseline$anchor)))%*%baseline$M%*%baseline$W
V<-J%*%solve(curv$H)%*%t(J);M<-t(chol((V+t(V))/2))
expand0<-function(w)plogis(qlogis(x0)+drop(M%*%w)/(x0*(1-x0)))
raw<-function(w) {
 d<-tryCatch(decode(expand0(w)),error=function(e)NULL)
 f<-if(is.null(d))NULL else tryCatch(filter_values(d$parameters,d$tau),error=function(e)NULL)
 if(is.null(f)||!is.finite(f$loglik))1e6 else -f$loglik
}
w0<-rep(0,n);f0<-raw(w0);hh<-.01;Hessian<-matrix(0,n,n)
for(i in seq_len(n)) {
 a<-b<-w0;a[i]<-hh;b[i]<- -hh;Hessian[i,i]<-(raw(a)-2*f0+raw(b))/hh^2
 if(i>1)for(j in seq_len(i-1)) {
  a<-b<-c<-d<-w0;a[c(i,j)]<-hh;b[i]<-hh;b[j]<- -hh;c[i]<- -hh;c[j]<-hh;d[c(i,j)]<- -hh
  Hessian[i,j]<-Hessian[j,i]<-(raw(a)-raw(b)-raw(c)+raw(d))/(4*hh^2)
 }
}
ev<-eigen(Hessian,symmetric=TRUE);W<-ev$vectors%*%diag(1/sqrt(pmax(abs(ev$values),.05)))
expand<-function(w)expand0(drop(W%*%w))
best<-list(value=f0,w=w0,z=anchor,decoded=d0)
calls<-0L;clock0<-proc.time()[['elapsed']];stage<-'initial';cache<-new.env(hash=TRUE,parent=emptyenv())
stages<-list();failures<-character()
cost<-function(w) {
 if(proc.time()[['elapsed']]-clock0>240||calls>6000)stop('Targeted estimation budget reached')
 key<-paste(sprintf('%.13g',w),collapse=',')
 if(exists(key,cache,inherits=FALSE))return(get(key,cache,inherits=FALSE))
 calls<<-calls+1L;z<-expand(w);d<-tryCatch(decode(z),error=function(e)NULL)
 f<-if(is.null(d))NULL else tryCatch(filter_values(d$parameters,d$tau),error=function(e)NULL)
 value<-if(is.null(f)||!is.finite(f$loglik))1e6 else -f$loglik
 if(value<best$value)best<<-list(value=value,w=w,z=z,decoded=d,stage=stage)
 if(calls%%250==0)cat(stage,'calls',calls,'best',format(-best$value,digits=13),
  'gamma',best$decoded$parameters['gamma'],'seconds',round(proc.time()[['elapsed']]-clock0,1),'\n')
 assign(key,value-f0,cache);value-f0
}
gradient<-function(w,h=.001)vapply(seq_len(n),function(j){a<-b<-w;a[j]<-a[j]+h;b[j]<-b[j]-h;(cost(a)-cost(b))/(2*h)},numeric(1))
capture<-function(expr)tryCatch(expr,error=function(e){failures<<-c(failures,paste(stage,conditionMessage(e)));NULL})
save_best<-function() {
 r<-list(parameters=best$decoded$parameters,tau=best$decoded$tau,
  filter=filter_values(best$decoded$parameters,best$decoded$tau,TRUE),best=best,
  moments=moment_values(best$decoded),variance_share=best$decoded$variance_share,
  drift_month=best$decoded$drift_month,gaussian_monthly_sd=best$decoded$gaussian_monthly_sd,
  calls=calls,seconds=proc.time()[['elapsed']]-clock0,stages=stages,failures=failures,M=M,W=W,anchor=anchor,
  specification='Independent exponential inflation and gamma consumption marks for high events; shared ARG-driven event count; fixed kappa_h=1; exact JST moments; NOMINAL spot targets')
 saveRDS(r,file.path(out,'results/fit.rds'));invisible(r)
}
stage<-'nlminb_1';stages[[stage]]<-capture(nlminb(best$w,cost,gradient=gradient,
 control=list(iter.max=70,eval.max=3000,rel.tol=1e-9,x.tol=1e-7)));save_best()
stage<-'Nelder_Mead';stages[[stage]]<-capture(optim(best$w,cost,method='Nelder-Mead',
 control=list(maxit=180,reltol=1e-9)));save_best()
stage<-'nlminb_2';stages[[stage]]<-capture(nlminb(best$w,cost,gradient=function(w)gradient(w,.0003),
 control=list(iter.max=80,eval.max=3000,rel.tol=1e-10,x.tol=1e-7)));r<-save_best()
fine<-filter_values(r$parameters,r$tau,FALSE,TRUE)
validation<-data.frame(loglik=r$filter$loglik,gamma=r$parameters['gamma'],
 mean_annual=r$moments[1],sd_5y=r$moments[2],sd_annual=r$moments[3],
 fine_loglik_difference=fine$loglik-r$filter$loglik,calls=calls,seconds=r$seconds)
stopifnot(max(abs(r$moments-baseline$moments))<1e-10,abs(validation$fine_loglik_difference)<.02)
write.csv(validation,file.path(out,'validation/moments_and_fit.csv'),row.names=FALSE)
print(validation);print(r$parameters);print(failures)
