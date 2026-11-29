script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))
source(file.path(dirname(normalizePath(script)),'setup.R'))
new<-readRDS(file.path(out,'results/fit.rds'))
# Local convergence check in the same scaled coordinates used for optimization.
M<-new$M;W<-new$W;x0<-new$anchor
expand<-function(w)plogis(qlogis(x0)+drop(M%*%W%*%w)/(x0*(1-x0)))
fn<-function(w){d<-decode(expand(w));-filter_values(d$parameters,d$tau)$loglik}
w0<-new$best$w;n<-length(w0);f0<-fn(w0)
grad<-function(h)vapply(seq_len(n),function(j){a<-b<-w0;a[j]<-a[j]+h;b[j]<-b[j]-h;(fn(a)-fn(b))/(2*h)},numeric(1))
grads<-sapply(c(.001,.0003),grad)
Hessian<-function(h) {
 A<-matrix(0,n,n)
 for(i in seq_len(n)) {
  a<-b<-w0;a[i]<-a[i]+h;b[i]<-b[i]-h;A[i,i]<-(fn(a)-2*f0+fn(b))/h^2
  if(i>1)for(j in seq_len(i-1)) {
   a<-b<-c<-d<-w0;a[c(i,j)]<-a[c(i,j)]+h;b[i]<-b[i]+h;b[j]<-b[j]-h
   c[i]<-c[i]-h;c[j]<-c[j]+h;d[c(i,j)]<-d[c(i,j)]-h
   A[i,j]<-A[j,i]<-(fn(a)-fn(b)-fn(c)+fn(d))/(4*h^2)
  }
 }
 A
}
H1<-Hessian(.005);H2<-NULL;info<-H1
ev<-eigen(info,symmetric=TRUE,only.values=TRUE)$values
decrement<-if(min(ev)>0)sqrt(drop(crossprod(grads[,2],solve(info,grads[,2]))))else NA_real_
dgamma<-vapply(seq_len(n),function(j){a<-b<-w0;a[j]<-a[j]+1e-5;b[j]<-b[j]-1e-5
 (decode(expand(a))$parameters['gamma']-decode(expand(b))$parameters['gamma'])/2e-5},numeric(1))
gamma_sd<-if(min(ev)>0)sqrt(drop(crossprod(dgamma,solve(info,dgamma))))else NA_real_
diagnostic<-data.frame(loglik=-f0,gamma=new$parameters['gamma'],newton_decrement=decrement,
 min_information_eigenvalue=min(ev),conditional_curvature_gamma_sd=gamma_sd,
 max_gradient=max(abs(grads[,2])))
saveRDS(list(fit=new,H=info,H1=H1,H2=H2,gradients=grads,diagnostic=diagnostic),file.path(out,'results/curvature.rds'))
write.csv(diagnostic,file.path(out,'validation/convergence.csv'),row.names=FALSE);print(diagnostic)
