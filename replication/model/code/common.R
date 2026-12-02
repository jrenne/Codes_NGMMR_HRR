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
