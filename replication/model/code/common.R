script <- tryCatch(sys.frame(1)$ofile,error=function(e)NULL)
if(is.null(script))script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
here <- dirname(normalizePath(script)); out <- normalizePath(file.path(here,'..'))
workspace <- normalizePath(file.path(out,'../..'))

default_parameters <- function() c(mean=2,rho=.98,sigma=.12,gamma=10,
 delta=.95^(1/60),theta=.01,
 rate_h=.008,phi_h=.97,eta_h=.0002,mu_h=40,kappa_h=1,beta_h=.0007,
 rate_l=.005,phi_l=.95,eta_l=.00015,mu_l=25,kappa_l=1,beta_l=.001,transient=1)

# Inflation states and mark sizes use annualized log percentage points.
# Aggregated annualized log inflation is the arithmetic mean of these rates.
quadrature <- function(step=2,order=6,maximum=80) {
 j <- seq_len(order-1);b <- j/sqrt(4*j*j-1)
 J <- matrix(0,order,order);J[cbind(j,j+1)]<-b;J[cbind(j+1,j)]<-b
 e <- eigen(J,symmetric=TRUE); roots <- e$values;weights <- 2*e$vectors[1,]^2
 edges <- sort(unique(c(0,.002,.01,.05,.2,.5,seq(.5,maximum,by=step),maximum)))
 u <- w <- numeric()
 for(i in seq_len(length(edges)-1)) {
  half <- diff(edges[i+0:1])/2; mid <- mean(edges[i+0:1])
  u <- c(u,mid+half*roots);w <- c(w,half*weights)
 }
 o <- order(u);list(u=u[o],w=w[o],step=step,order=order,maximum=maximum)
}

coefficients <- function(p,g,all=FALSE) {
 windows <- list(Q5=c(0,60,1),Q10=c(0,120,1),P5=c(0,60,0),Pf=c(60,120,0))
 if(all)windows<-c(windows,list(P10=c(0,120,0),Qf=c(60,120,1)))
 lapply(windows,function(z)arg_coefficients(p,g$u,z[1],z[2],as.logical(z[3])))
}

evaluate_cdfs <- function(co,p,g,cuts,states) lapply(co,function(cc)arg_cdf(cc,g$u,g$w,cuts,states))

consumption_variance <- function(p,state,H=60,stationary=FALSE) {
 v <- H*(.04767265/sqrt(60))^2
 for(s in 0:1) {
  j <- 7+6*s; rate<-p[j];phi<-p[j+1];eta<-p[j+2]
  mu<-p[j+3];kappa<-p[j+4];beta<-p[j+5]
  nu<-rate*(1-phi)/eta;previous<-if(stationary)rate else state[s+2]
  sum_lambda<-var_sum<-0
  for(t in seq_len(H)) {
   innovation_var<-nu*eta^2+2*phi*eta*previous
   previous<-rate*(1-phi)+phi*previous;sum_lambda<-sum_lambda+previous
   var_sum<-var_sum+innovation_var*((1-phi^(H-t+1))/(1-phi))^2
  }
  if(stationary)var_sum<-var_sum+nu*(eta/(1-phi))^2*(phi*(1-phi^H)/(1-phi))^2
  mean_mark<-beta*kappa*mu
  var_mark<-p['theta']*mean_mark+beta^2*kappa*(kappa+1)*mu^2
  v<-v+var_mark*sum_lambda+mean_mark^2*var_sum
 }
 unname(v)
}

systematic <- function(w,uniform=runif(1)) {
 n<-length(w);u<-(uniform+0:(n-1))/n
 findInterval(u,cumsum(w))+1L
}

# The earlier particle filter uses a different observation model. It is kept
# in the previous exploration and must not silently be used with this panel.
particle_filter <- function(...) stop('Particle validation requires the new probability-bin observation model; use the compiled extended filter here.')
