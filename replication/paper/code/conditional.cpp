#include "model_snapshot.h"
// [[Rcpp::depends(RcppEigen)]]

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
