// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <complex>
#include <vector>
#include <cmath>
using namespace Rcpp;
using C = std::complex<double>;
const double PI_ARG = 3.14159265358979323846;

// Maximum admissible consumption loading at fixed ARG/mark parameters.
// This only reparameterizes the existing moment constraints.
// [[Rcpp::export]]
double arg_consumption_loading_cap(double phi,double eta,double mu,double kappa,
                                  double gamma=10,double delta=.999145477073051,
                                  double theta=.01,int months=120) {
  double b=delta*phi,root=std::sqrt(b);
  double fmax=1+(1-root)*(1-root)/eta;
  double alpha_log=std::log1p((1-gamma)*theta),gamma_log=std::log1p(-gamma*theta);
  bool fixed_mark=std::isinf(kappa);
  // In the deterministic limit mu stores the event amplitude, not a scale.
  double utility_cap=theta/(-mu*alpha_log)*(fixed_mark?std::log(fmax):-std::expm1(-std::log(fmax)/kappa));
  double upper=std::min(.02,fixed_mark?utility_cap:std::min(utility_cap,theta/(-mu*gamma_log)))*(1-1e-10);
  auto feasible=[&](double beta) {
    double da=1+mu*beta/theta*alpha_log,dg=1+mu*beta/theta*gamma_log;
    if(!fixed_mark&&(da<=0 || dg<=0))return false;
    double fa=fixed_mark?std::exp(-mu*beta/theta*alpha_log):std::exp(-kappa*std::log1p(mu*beta/theta*alpha_log));
    double fg=fixed_mark?std::exp(-mu*beta/theta*gamma_log):std::exp(-kappa*std::log1p(mu*beta/theta*gamma_log));
    double a=1-eta*(fa-1),disc=(a-b)*(a-b)-4*b*(1-a);
    if(a<=b || disc<=0)return false;
    double q=2*b*(1-a)/(a-b+std::sqrt(disc));
    double y=q/eta,normalizer=1-eta*(y+fa-1),B=0;
    if(b/(normalizer*normalizer)>=1)return false;
    for(int j=0;j<months;++j) {
      double d=1-eta*(B+y+fg-1);
      if(d<=1e-9 || !std::isfinite(d))return false;
      B=phi/eta*(1/d-1)-phi/eta*(1/normalizer-1);
    }
    return std::isfinite(B);
  };
  if(feasible(upper))return upper;
  double lower=0;
  for(int j=0;j<48;++j){double mid=(lower+upper)/2;if(feasible(mid))lower=mid;else upper=mid;}
  return lower;
}

// [[Rcpp::export]]
NumericVector arg_aggregate_moments(double rate,double phi,double eta,double mu,double kappa=1,int H=60) {
  double A=H;for(int j=1;j<H;++j)A+=2*(H-j)*std::pow(phi,j);
  double B=phi*std::pow((1-std::pow(phi,H))/(1-phi),2);
  double vl=rate*eta/(1-phi),nu=rate*(1-phi)/eta;
  double mark_mean=std::isinf(kappa)?mu:kappa*mu;
  double mark_second=mark_mean*mark_mean*(std::isinf(kappa)?1:1+1/kappa);
  double var=mark_second*rate/H+mark_mean*mark_mean*vl*A/(H*H);
  double cov=mark_mean*mark_mean*vl*B/(H*H);
  double a=0,b=0;
  for(int j=0;j<H;++j){double d=1-eta*(b-1);a-=nu*std::log(d);b=phi/eta*(1/d-1);}
  double logp=a-nu*std::log1p(-eta/(1-phi)*b);
  return NumericVector::create(_["mean"]=mark_mean*rate,_["variance"]=var,
    _["covariance"]=cov,_["correlation"]=cov/var,_["pzero"]=std::exp(logp));
}

// State: Gaussian annualized log-inflation component (percentage points),
// and two monthly event intensities. All structural parameters are common.
struct Model {
  double mean,rho,sigma,gamma,delta,theta,transient;
  double rate[2],phi[2],eta[2],mu[2],kappa[2],beta[2],nu[2],y[2],fa[2];
  Model(NumericVector p) {
    if(p.size()!=19) stop("Expected nineteen coordinates including transitory Gaussian SD");
    mean=p[0];rho=p[1];sigma=p[2];gamma=p[3];delta=p[4];theta=p[5];transient=p[18];
    if(transient<0)stop("Negative transitory SD");
    if(sigma<=0 || std::abs(rho)>=1 || gamma<=1 || delta<=0 || delta>=1 || theta<=0 || gamma*theta>=1)
      stop("Invalid Gaussian, preference or consumption moment domain");
    for(int s=0;s<2;++s) {
      bool fixed_loss=(s==0);
      int j=6+6*s;rate[s]=p[j];phi[s]=p[j+1];eta[s]=p[j+2];mu[s]=p[j+3];kappa[s]=p[j+4];beta[s]=p[j+5];
      if(rate[s]<=0 || phi[s]<0 || phi[s]>=1 || eta[s]<=0 || mu[s]<=0 || kappa[s]<=0 || beta[s]<0)
        stop("Invalid ARG or gamma mark parameters");
      nu[s]=rate[s]*(1-phi[s])/eta[s];
      double d=1+mu[s]*beta[s]/theta*std::log1p((1-gamma)*theta);
      if(!fixed_loss&&d<=0)stop("Consumption mark moment does not exist");
      fa[s]=fixed_loss?std::exp(-mu[s]*beta[s]/theta*std::log1p((1-gamma)*theta)):
        std::exp(-kappa[s]*std::log1p(mu[s]*beta[s]/theta*std::log1p((1-gamma)*theta)));
      double a=1-eta[s]*(fa[s]-1),b=delta*phi[s];
      double disc=(a-b)*(a-b)-4*b*(1-a);
      if(a<=0 || a<=b || disc<0)stop("No stable recursive-utility root");
      // Stable smaller root, using the conjugate to avoid cancellation.
      double q=(b==0 || a==1)?0:2*b*(1-a)/(a-b+std::sqrt(disc));
      y[s]=q/eta[s];
      if(a-q<=0 || b/((a-q)*(a-q))>=1)stop("Unstable utility branch");
      double dg=1+mu[s]*beta[s]/theta*std::log1p(-gamma*theta);
      if(!fixed_loss&&dg<=0)stop("Consumption pricing mark moment does not exist");
      double fg=fixed_loss?std::exp(-mu[s]*beta[s]/theta*std::log1p(-gamma*theta)):
        std::exp(-kappa[s]*std::log1p(mu[s]*beta[s]/theta*std::log1p(-gamma*theta)));
      if(!std::isfinite(fg) || 1-eta[s]*(y[s]+fg-1)<=0)stop("Real pricing moment does not exist");
    }
  }
  C mark(int s,double p,C z) const {
    // High-event consumption severity is independent of its inflation mark.
    // High mu is the inflation event mean; kappa=1 in this targeted trial.
    if(s==0) {
      C inflation=std::isinf(kappa[s])?std::exp(mu[s]*z):
        std::exp(-kappa[s]*std::log(C(1,0)-mu[s]/kappa[s]*z));
      return inflation*std::exp(-mu[s]*beta[s]/theta*std::log1p(theta*p));
    }
    if(std::isinf(kappa[s]))return std::exp(mu[s]*(z-beta[s]/theta*std::log1p(theta*p)));
    return std::exp(-kappa[s]*std::log(C(1+mu[s]*beta[s]/theta*std::log1p(theta*p),0)-mu[s]*z));
  }
};

struct Coeff { C a,b[3]; };

Coeff backward(const Model& m,double u,int start,int end,bool pricing,bool nominal=false) {
  if(nominal && pricing) {
    double dl=1+m.mu[1]*m.beta[1]/m.theta*std::log1p(-m.gamma*m.theta)-m.mu[1]/1200;
    if(dl<=0)stop("Nominal low-mark moment outside domain");
  }
  Coeff z;z.a=0;for(int j=0;j<3;++j)z.b[j]=0;
  for(int t=end;t>=1;--t) {
    double w=t>start?1.0/(end-start):0;
    C exposure=C(nominal?-1.0/1200:0,u*w);
    C v=z.b[0]+exposure;
    z.a+=exposure*m.mean+.5*m.sigma*m.sigma*v*v+.5*m.transient*m.transient*exposure*exposure;
    z.b[0]=m.rho*v;
    for(int s=0;s<2;++s) {
      C f=m.mark(s,pricing?-m.gamma:0,(s==0?1.0:-1.0)*exposure);
      C arg=z.b[s+1]+f-C(1,0)+(pricing?m.y[s]:0);
      C den=C(1,0)-m.eta[s]*arg;
      if(!std::isfinite(std::abs(den)) || (u==0 && den.real()<=0))stop("Horizon moment outside domain");
      z.a-=m.nu[s]*std::log(den);
      z.b[s+1]=(m.phi[s]/m.eta[s])*(C(1,0)/den-C(1,0));
      if(pricing) {
        double d=1-m.eta[s]*(m.y[s]+m.fa[s]-1);
        z.a+=m.nu[s]*std::log(d);
        z.b[s+1]-=(m.phi[s]/m.eta[s])*(1/d-1);
      }
    }
  }
  // The deterministic real-SDF factor cancels from normalized prices.
  return z;
}

// [[Rcpp::export]]
ComplexMatrix arg_coefficients(NumericVector p,NumericVector frequencies,int start,int end,bool pricing,bool nominal=false) {
  Model m(p);if(start<0 || end<=start)stop("Invalid monthly window");
  Coeff zero=backward(m,0,start,end,pricing,nominal);
  ComplexMatrix ans(frequencies.size(),4);
  for(int i=0;i<frequencies.size();++i) {
    Coeff z=backward(m,frequencies[i],start,end,pricing,nominal);
    C a=z.a-zero.a;Rcomplex r;r.r=a.real();r.i=a.imag();ans(i,0)=r;
    for(int j=0;j<3;++j){C b=z.b[j]-zero.b[j];r.r=b.real();r.i=b.imag();ans(i,j+1)=r;}
  }
  return ans;
}

// [[Rcpp::export]]
NumericMatrix arg_cdf(ComplexMatrix coefficients,NumericVector u,NumericVector weights,
                      NumericVector cutoffs,NumericMatrix states) {
  int n=states.nrow(),nc=cutoffs.size(),ng=u.size();
  NumericMatrix ans(n,nc);std::vector<C> kernel(ng*nc);
  for(int j=0;j<ng;++j)for(int c=0;c<nc;++c)
    kernel[j*nc+c]=weights[j]/(PI_ARG*u[j])*std::exp(C(0,-u[j]*cutoffs[c]));
  for(int i=0;i<n;++i) {
    for(int c=0;c<nc;++c)ans(i,c)=.5;
    for(int j=0;j<ng;++j) {
      Rcomplex a=coefficients(j,0);C v(a.r,a.i);
      for(int k=0;k<3;++k){Rcomplex b=coefficients(j,k+1);v+=C(b.r,b.i)*states(i,k);}
      C cf=std::exp(v);
      if(!std::isfinite(std::abs(cf)))stop("Nonfinite characteristic function");
      for(int c=0;c<nc;++c)ans(i,c)-=std::imag(kernel[j*nc+c]*cf);
    }
  }
  return ans;
}

// [[Rcpp::export]]
NumericVector arg_utility(NumericVector p) {
  Model m(p);return NumericVector::create(m.y[0],m.y[1],m.nu[0],m.nu[1]);
}

// [[Rcpp::export]]
NumericMatrix arg_propagate(NumericVector p,NumericMatrix states,bool stationary=false) {
  Model m(p);NumericMatrix ans(states.nrow(),3);
  for(int i=0;i<states.nrow();++i) {
    ans(i,0)=stationary?R::rnorm(0,m.sigma/std::sqrt(1-m.rho*m.rho)):
      m.rho*states(i,0)+R::rnorm(0,m.sigma);
    for(int s=0;s<2;++s) {
      if(stationary)ans(i,s+1)=R::rgamma(m.nu[s],m.eta[s]/(1-m.phi[s]));
      else {
        double count=R::rpois(m.phi[s]*states(i,s+1)/m.eta[s]);
        ans(i,s+1)=R::rgamma(m.nu[s]+count,m.eta[s]);
      }
    }
  }
  return ans;
}

// Fixed primitive draws make repeated likelihood evaluations reproducible.
// Inverse-CDF sampling avoids parameter-dependent consumption of random draws.
// [[Rcpp::export]]
NumericMatrix arg_propagate_crn(NumericVector p,NumericMatrix states,NumericMatrix draws,bool stationary=false) {
  Model m(p);NumericMatrix ans(states.nrow(),3);
  for(int i=0;i<states.nrow();++i) {
    ans(i,0)=stationary?m.sigma/std::sqrt(1-m.rho*m.rho)*draws(i,0):
      m.rho*states(i,0)+m.sigma*draws(i,0);
    for(int s=0;s<2;++s) {
      double count=stationary?0:R::qpois(draws(i,1+2*s),m.phi[s]*states(i,s+1)/m.eta[s],true,false);
      double scale=stationary?m.eta[s]/(1-m.phi[s]):m.eta[s];
      ans(i,s+1)=R::qgamma(draws(i,2+2*s),m.nu[s]+count,scale,true,false);
    }
  }
  return ans;
}

// C2 positive-part function from the MRT smooth-filter construction.
// Projection is an approximation; no arbitrary projection penalty is added
// to the Gaussian observation criterion.
double arg_positive(double x,double eps) {
  if(x<=-eps)return 0;
  if(x>=eps)return x;
  double t=x/eps;return eps*std::pow(1+t,3)*(3-t)/16;
}

// [[Rcpp::export]]
List arg_extended_filter(NumericVector p,NumericVector frequencies,NumericVector weights,
                          NumericVector cutoffs,List time_groups,NumericVector noise,
                          bool keep=true,Nullable<NumericVector> cpi=R_NilValue,bool nominal_spots=false) {
  using Eigen::MatrixXd;using Eigen::VectorXd;
  Model m(p);int ng=frequencies.size(),nc=cutoffs.size(),nt=time_groups.size();
  NumericVector cpi_lag2(nt,NA_REAL);if(cpi.isNotNull())cpi_lag2=as<NumericVector>(cpi);
  if(cpi_lag2.size()!=nt)stop("CPI length mismatch");
  std::vector<Coeff> coefficients[4];
  int starts[4]={0,0,0,60},ends[4]={60,120,60,120};
  for(int h=0;h<4;++h) {
    Coeff zero=backward(m,0,starts[h],ends[h],h<2,nominal_spots&&h<2);
    for(int j=0;j<ng;++j) {
      Coeff z=backward(m,frequencies[j],starts[h],ends[h],h<2,nominal_spots&&h<2);
      z.a-=zero.a;for(int k=0;k<3;++k)z.b[k]-=zero.b[k];
      coefficients[h].push_back(z);
    }
  }
  std::vector<C> kernels(ng*nc);
  for(int j=0;j<ng;++j)for(int c=0;c<nc;++c)
    kernels[j*nc+c]=weights[j]/(PI_ARG*frequencies[j])*std::exp(C(0,-frequencies[j]*cutoffs[c]));
  const int ns=9;
  VectorXd state(ns);for(int lag=0;lag<3;++lag)state.segment(3*lag,3)<<0,m.rate[0],m.rate[1];
  MatrixXd base=MatrixXd::Zero(3,3);
  base(0,0)=m.sigma*m.sigma/(1-m.rho*m.rho);
  for(int k=0;k<2;++k)base(k+1,k+1)=m.nu[k]*std::pow(m.eta[k]/(1-m.phi[k]),2);
  VectorXd persistence(3);persistence<<m.rho,m.phi[0],m.phi[1];
  MatrixXd P=MatrixXd::Zero(ns,ns);
  for(int a=0;a<3;++a)for(int b=0;b<3;++b)for(int k=0;k<3;++k)
    P(3*a+k,3*b+k)=base(k,k)*std::pow(persistence[k],std::abs(a-b));
  MatrixXd F=MatrixXd::Zero(ns,ns);F.topLeftCorner(3,3)=persistence.asDiagonal();
  F.block(3,0,6,6)=MatrixXd::Identity(6,6);
  NumericMatrix states(nt,3),augmented(nt,ns);List covariance(keep?nt:0);NumericVector contributions(nt);
  double total=0;int projected=0;int projected_by_lag[3]={0,0,0};double minimum_raw=R_PosInf;
  for(int t=0;t<nt;++t) {
    if(t>0) {
      MatrixXd Q=MatrixXd::Zero(ns,ns);Q(0,0)=m.sigma*m.sigma;
      for(int s=0;s<2;++s)Q(s+1,s+1)=m.nu[s]*m.eta[s]*m.eta[s]+2*m.phi[s]*m.eta[s]*state[s+1];
      P=F*P*F.transpose()+Q;
      state=F*state;
      for(int s=0;s<2;++s)state[s+1]+=m.rate[s]*(1-m.phi[s]);
    }
    MatrixXd cdfs[4],deriv[4];
    for(int h=0;h<4;++h) {
      cdfs[h]=MatrixXd::Constant(nc,1,.5);deriv[h]=MatrixXd::Zero(nc,3);
      for(int j=0;j<ng;++j) {
        Coeff z=coefficients[h][j];C cf=std::exp(z.a+z.b[0]*state[0]+z.b[1]*state[1]+z.b[2]*state[2]);
        if(!std::isfinite(std::abs(cf)))stop("Nonfinite EKF characteristic function");
        for(int c=0;c<nc;++c) {
          C integrand=kernels[j*nc+c]*cf;
          cdfs[h](c,0)-=std::imag(integrand);
          for(int k=0;k<3;++k)deriv[h](c,k)-=std::imag(integrand*z.b[k]);
        }
      }
    }
    List groups=time_groups[t];bool has_cpi=std::isfinite(cpi_lag2[t]);int dimension=has_cpi?1:0;
    for(int j=0;j<groups.size();++j){List group=groups[j];NumericVector target=group["probabilities"];dimension+=target.size()-1;}
    VectorXd residual(dimension);MatrixXd H=MatrixXd::Zero(dimension,ns),R=MatrixXd::Zero(dimension,dimension);int offset=0;
    for(int j=0;j<groups.size();++j) {
      List group=groups[j];int map=as<int>(group["map"]),source=as<int>(group["source"]);
      IntegerVector edges=group["edges"];NumericVector target=group["probabilities"];int B=target.size();
      VectorXd probabilities(B);MatrixXd gradients(B,3);double previous=0;
      Eigen::RowVector3d prevgrad=Eigen::RowVector3d::Zero();
      for(int k=0;k<B;++k) {
        double current=k==B-1?1:cdfs[map](edges[k],0);Eigen::RowVector3d grad=Eigen::RowVector3d::Zero();
        if(k<B-1)grad=deriv[map].row(edges[k]);
        probabilities[k]=current-previous;
        if(probabilities[k]< -1e-5 || probabilities[k]>1.00001 || !std::isfinite(probabilities[k]))stop("Invalid probability-bin EKF observation");
        gradients.row(k)=grad-prevgrad;previous=current;prevgrad=grad;
      }
      IntegerVector kept=group["kept"];NumericMatrix covariance=group["base_covariance"];
      for(int k=0;k<B-1;++k) {
        int bin=kept[k];residual[offset+k]=target[bin]-probabilities[bin];
        H.block(offset+k,0,1,3)=gradients.row(bin);
        for(int l=0;l<B-1;++l)R(offset+k,offset+l)=noise[source]*noise[source]*covariance(bin,kept[l]);
      }
      offset+=B-1;
    }
    if(has_cpi) {
      double mh=std::isinf(m.kappa[0])?m.mu[0]:m.kappa[0]*m.mu[0];
      double ml=std::isinf(m.kappa[1])?m.mu[1]:m.kappa[1]*m.mu[1];
      residual[offset]=cpi_lag2[t]-m.mean-state[6]-mh*state[7]+ml*state[8];
      H(offset,6)=1;H(offset,7)=mh;H(offset,8)=-ml;
      R(offset,offset)=std::max(1e-8,m.transient*m.transient+
        mh*mh*(std::isinf(m.kappa[0])?1:1+1/m.kappa[0])*state[7]+
        ml*ml*(std::isinf(m.kappa[1])?1:1+1/m.kappa[1])*state[8]);
    }
    if(dimension>0) {
      MatrixXd V=H*P*H.transpose()+R;V=(V+V.transpose()).eval()*.5;
      Eigen::LLT<MatrixXd> factor(V);
      if(factor.info()!=Eigen::Success)stop("EKF innovation covariance is not positive definite");
      MatrixXd lower=factor.matrixL();double ld=2*lower.diagonal().array().log().sum();
      double ll=-.5*(ld+residual.dot(factor.solve(residual)));
      // Same omitted additive 2*pi constant as particle observation criterion.
      contributions[t]=ll;total+=ll;
      MatrixXd K=factor.solve(H*P.transpose()).transpose();state+=K*residual;
      MatrixXd I=MatrixXd::Identity(ns,ns)-K*H;
      P=I*P*I.transpose()+K*R*K.transpose();P=(P+P.transpose()).eval()*.5;
      for(int lag=0;lag<3;++lag)for(int s=0;s<2;++s) {
        int index=3*lag+s+1;double raw=state[index];minimum_raw=std::min(minimum_raw,raw);
        if(raw<0){++projected;++projected_by_lag[lag];}
        state[index]=arg_positive(raw,1e-4*m.rate[s]);
      }
    }
    for(int k=0;k<3;++k)states(t,k)=state[k];
    for(int k=0;k<ns;++k)augmented(t,k)=state[k];
    if(keep)covariance[t]=P;
  }
  return List::create(_["loglik"]=total,_["contributions"]=contributions,
    _["states"]=states,_["augmented_states"]=augmented,_["covariances"]=covariance,_["negative_updates"]=projected,
    _["negative_updates_by_lag"]=IntegerVector::create(projected_by_lag[0],projected_by_lag[1],projected_by_lag[2]),
    _["minimum_raw_intensity"]=minimum_raw,_["criterion"]="Probability-bin heteroscedastic extended Kalman approximation, no projection penalty");
}

// Payment-specific transforms for annual forward contracts.
// E_t[M^R(t,payment) exp(-sum_{1:prefix} pi) exp(i*u*Ywindow)].
// Inflation states are annualized log percentage points, so pi_month=r/1200.
// prefix=0: real payment-forward; prefix=payment: nominal payment-forward;
// prefix=window_start: annual-inflation reweighting of nominal forward quotes.
Coeff window_raw(const Model& m,C u,int start,int end,int payment,int prefix) {
  Coeff z;z.a=0;for(int j=0;j<3;++j)z.b[j]=0;
  for(int t=payment;t>=1;--t) {
    double w=(t>start&&t<=end)?1.0/(end-start):0;
    C exposure=C(t<=prefix?-1.0/1200:0,0)+C(0,1)*u*w;
    C v=z.b[0]+exposure;
    z.a+=exposure*m.mean+.5*m.sigma*m.sigma*v*v+.5*m.transient*m.transient*exposure*exposure;
    z.b[0]=m.rho*v;
    for(int s=0;s<2;++s) {
      C f=m.mark(s,-m.gamma,(s==0?1.0:-1.0)*exposure);
      C arg=z.b[s+1]+f-C(1,0)+m.y[s],den=C(1,0)-m.eta[s]*arg;
      if(!std::isfinite(std::abs(den))||(std::abs(u)==0&&den.real()<=0))stop("Mixed real/nominal horizon moment outside domain");
      z.a-=m.nu[s]*std::log(den);
      z.b[s+1]=(m.phi[s]/m.eta[s])*(C(1,0)/den-C(1,0));
      double d=1-m.eta[s]*(m.y[s]+m.fa[s]-1);
      z.a+=m.nu[s]*std::log(d);
      z.b[s+1]-=(m.phi[s]/m.eta[s])*(1/d-1);
    }
  }
  return z;
}

// [[Rcpp::export]]
ComplexMatrix arg_window_coefficients(NumericVector p,ComplexVector frequencies,
 int start,int end,int payment,int prefix) {
  if(start<0||end<=start||payment<end||prefix<0||prefix>payment)stop("Invalid window/payment/prefix");
  Model m(p);Coeff zero=window_raw(m,C(0,0),start,end,payment,prefix);
  ComplexMatrix ans(frequencies.size(),4);
  for(int i=0;i<frequencies.size();++i) {
    Rcomplex ui=frequencies[i];Coeff z=window_raw(m,C(ui.r,ui.i),start,end,payment,prefix);
    Rcomplex r;r.r=(z.a-zero.a).real();r.i=(z.a-zero.a).imag();ans(i,0)=r;
    for(int k=0;k<3;++k){C b=z.b[k]-zero.b[k];r.r=b.real();r.i=b.imag();ans(i,k+1)=r;}
  }
  return ans;
}


// Probability and state derivatives used for uncertainty propagation.
// [[Rcpp::export]]
List arg_all_probability_derivatives(NumericVector p,NumericVector u,NumericVector weights,
 NumericVector cuts,NumericMatrix states) {
 Model m(p);int ng=u.size(),nt=states.nrow(),nc=cuts.size();
 int starts[9]={0,0,0,60,0,60,0,0,60},ends[9]={60,120,60,120,120,120,60,120,120};
 bool pricing[9]={true,true,false,false,false,true,true,true,true};
 bool nominal[9]={false,false,false,false,false,false,true,true,true};
 std::vector<Coeff> co[9];std::vector<C> kernels(ng*nc);
 for(int h=0;h<9;++h){Coeff zero=backward(m,0,starts[h],ends[h],pricing[h],nominal[h]);
  for(int j=0;j<ng;++j){Coeff z=backward(m,u[j],starts[h],ends[h],pricing[h],nominal[h]);z.a-=zero.a;
   for(int k=0;k<3;++k)z.b[k]-=zero.b[k];co[h].push_back(z);}}
 for(int j=0;j<ng;++j)for(int c=0;c<nc;++c)
  kernels[nc*j+c]=weights[j]/(PI_ARG*u[j])*std::exp(C(0,-u[j]*cuts[c]));
 NumericMatrix means(nt,9*nc);NumericVector derivatives(nt*9*nc*3);
 derivatives.attr("dim")=IntegerVector::create(nt,9*nc,3);
 for(int t=0;t<nt;++t)for(int h=0;h<9;++h)for(int c=0;c<nc;++c){
  int col=h*nc+c;means(t,col)=.5;
  for(int j=0;j<ng;++j){const Coeff& z=co[h][j];
   C cf=std::exp(z.a+z.b[0]*states(t,0)+z.b[1]*states(t,1)+z.b[2]*states(t,2));
   C v=kernels[nc*j+c]*cf;means(t,col)-=std::imag(v);
   for(int k=0;k<3;++k)derivatives[t+nt*col+nt*9*nc*k]-=std::imag(v*z.b[k]);}}
 return List::create(_["cdf"]=means,_["gradient"]=derivatives);
}


// Derivatives at v=0 of E[exp(i*u*average_inflation+v*loss)].
// component: 0=both disaster losses, 1=high loss, 2=low loss,
// 3=high count, 4=low count. No re-estimation or pricing tilt.
struct JointJet { Coeff z[3]; };
JointJet joint_jet(const Model& m,double u,int start,int end,int loss_start,int loss_end,int component) {
  JointJet j;
  for(int k=0;k<3;++k){j.z[k].a=0;for(int s=0;s<3;++s)j.z[k].b[s]=0;}
  for(int t=std::max(end,loss_end);t>=1;--t) {
    double w=(t>start && t<=end)?1.0/(end-start):0;
    C v=j.z[0].b[0]+C(0,u*w);
    j.z[0].a+=C(0,u*w*m.mean)+.5*m.sigma*m.sigma*v*v-.5*m.transient*m.transient*u*u*w*w;
    j.z[0].b[0]=m.rho*v;
    for(int s=0;s<2;++s) {
      C f=m.mark(s,0,C(0,(s==0?1:-1)*u*w)),f1=0,f2=0;
      bool active=t>loss_start && t<=loss_end;
      bool loss=component==0 || component==s+1;
      bool count=component==s+3;
      if(active && loss) {
        double q=m.beta[s]*m.mu[s];
        if(s==0 || std::isinf(m.kappa[s])){f1=f*q;f2=f*(q*q+m.theta*q);}
        else {
          // Retained low-inflation marks have gamma shape one.
          if(m.kappa[s]!=1)stop("Diagnostic expects exponential random marks");
          f1=f*f*q;f2=2.0*f*f*f*q*q+f*f*m.theta*q;
        }
      }
      if(active && count){f1=f;f2=f;}
      C arg=j.z[0].b[s+1]+f-C(1,0),d=C(1,0)-m.eta[s]*arg;
      C a1=j.z[1].b[s+1]+f1,a2=j.z[2].b[s+1]+f2;
      j.z[0].a-=m.nu[s]*std::log(d);
      j.z[1].a+=m.nu[s]*m.eta[s]*a1/d;
      j.z[2].a+=m.nu[s]*(m.eta[s]*a2/d+m.eta[s]*m.eta[s]*a1*a1/(d*d));
      j.z[0].b[s+1]=m.phi[s]*arg/d;
      j.z[1].b[s+1]=m.phi[s]*a1/(d*d);
      j.z[2].b[s+1]=m.phi[s]*(a2/(d*d)+2*m.eta[s]*a1*a1/(d*d*d));
    }
  }
  return j;
}

// [[Rcpp::export]]
List conditional_loss_moments(NumericVector p,NumericVector frequencies,NumericVector weights,
  NumericVector cutoffs,NumericMatrix states,int start,int end,int loss_start,int loss_end,int component=0) {
  Model m(p);int n=states.nrow(),nc=cutoffs.size();
  NumericMatrix probability(n,nc),first(n,nc),second(n,nc),unconditional(n,2);
  JointJet z0=joint_jet(m,0,start,end,loss_start,loss_end,component);
  for(int i=0;i<n;++i) {
    C v[3];for(int k=0;k<3;++k){v[k]=z0.z[k].a;for(int s=0;s<3;++s)v[k]+=z0.z[k].b[s]*states(i,s);}
    unconditional(i,0)=v[1].real();unconditional(i,1)=(v[2]+v[1]*v[1]).real();
    for(int c=0;c<nc;++c){probability(i,c)=.5;first(i,c)=.5*unconditional(i,0);second(i,c)=.5*unconditional(i,1);}
  }
  for(int g=0;g<frequencies.size();++g) {
    double u=frequencies[g];JointJet z=joint_jet(m,u,start,end,loss_start,loss_end,component);
    for(int i=0;i<n;++i) {
      C v[3];for(int k=0;k<3;++k){v[k]=z.z[k].a;for(int s=0;s<3;++s)v[k]+=z.z[k].b[s]*states(i,s);}
      C cf=std::exp(v[0]),cf1=cf*v[1],cf2=cf*(v[2]+v[1]*v[1]);
      for(int c=0;c<nc;++c) {
        C kernel=weights[g]/(PI_ARG*u)*std::exp(C(0,-u*cutoffs[c]));
        probability(i,c)+=std::imag(kernel*cf);
        first(i,c)+=std::imag(kernel*cf1);second(i,c)+=std::imag(kernel*cf2);
      }
    }
  }
  return List::create(_["probability"]=probability,_["first"]=first,_["second"]=second,_["unconditional"]=unconditional);
}

Coeff joint_laplace(const Model& m,double u,int start,int end,int loss_start,int loss_end,double tilt) {
  Coeff z;z.a=0;for(int s=0;s<3;++s)z.b[s]=0;
  for(int t=std::max(end,loss_end);t>=1;--t) {
    double w=(t>start && t<=end)?1.0/(end-start):0;
    C v=z.b[0]+C(0,u*w);
    z.a+=C(0,u*w*m.mean)+.5*m.sigma*m.sigma*v*v-.5*m.transient*m.transient*u*u*w*w;
    z.b[0]=m.rho*v;
    for(int s=0;s<2;++s) {
      C f=m.mark(s,(t>loss_start && t<=loss_end)?-tilt:0,C(0,(s==0?1:-1)*u*w));
      C arg=z.b[s+1]+f-C(1,0),den=C(1,0)-m.eta[s]*arg;
      z.a-=m.nu[s]*std::log(den);z.b[s+1]=m.phi[s]*arg/den;
    }
  }
  return z;
}

// [[Rcpp::export]]
List conditional_loss_laplace(NumericVector p,NumericVector frequencies,NumericVector weights,
  NumericVector cutoffs,NumericMatrix states,int start,int end,int loss_start,int loss_end,double tilt) {
  Model m(p);int n=states.nrow(),nc=cutoffs.size();
  NumericMatrix weighted_probability(n,nc);NumericVector marginal(n);
  Coeff zero=joint_laplace(m,0,start,end,loss_start,loss_end,tilt);
  for(int i=0;i<n;++i) {
    C v=zero.a;for(int s=0;s<3;++s)v+=zero.b[s]*states(i,s);
    marginal[i]=std::exp(v.real());
    for(int c=0;c<nc;++c)weighted_probability(i,c)=.5*marginal[i];
  }
  for(int g=0;g<frequencies.size();++g) {
    double u=frequencies[g];Coeff z=joint_laplace(m,u,start,end,loss_start,loss_end,tilt);
    for(int i=0;i<n;++i) {
      C v=z.a;for(int s=0;s<3;++s)v+=z.b[s]*states(i,s);
      C cf=std::exp(v);
      for(int c=0;c<nc;++c)weighted_probability(i,c)+=std::imag(weights[g]/(PI_ARG*u)*std::exp(C(0,-u*cutoffs[c]))*cf);
    }
  }
  return List::create(_["weighted_probability"]=weighted_probability,_["marginal"]=marginal);
}
