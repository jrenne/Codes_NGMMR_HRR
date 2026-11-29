# Same inflation prices and five-year loss calibration. With at most one
# loss on HH, physical probabilities differ at 10y spot and 5y5y.
args<-commandArgs();script<-sub('^--file=','',grep('^--file=',args,value=TRUE))
root<-dirname(dirname(normalizePath(script)));out<-file.path(root,'results','forward_identification')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
alpha<-.356;gamma<-3;beta<-.95;z0<-1.03;shape<-5.45
# Five-year disaster frequency used in HRR's replication as auxiliary input.
d<-1-(1-.013)^5
moment<-function(k)shape*z0^k/(shape-k)
m<-moment(gamma);mu<-1+d*(m-1);w<-1+alpha*(m-1)
p1<-.10;q1<-p1*w/mu
qHH<-.20;qLH<-.10 # chosen Q transitions, not physical stationarity
qf<-q1*qHH+(1-q1)*qLH
st<-expand.grid(h1=0:1,d1=0:1,d2=0:1)
prob_h1_given_d1<-ifelse(st$d1==1,p1*alpha/d,p1*(1-alpha)/(1-d))
u<-ifelse(st$h1==1,prob_h1_given_d1,1-prob_h1_given_d1)*
 ifelse(st$d1==1,d,1-d)*ifelse(st$d2==1,d,1-d)
stopifnot(all(u>0),abs(sum(u)-1)<1e-12)
# x indexes P(H2=1,H1,D1,D2). State-independent real interest rates follow
# because D2 and Z2 are independent of date-1 information (H1,D1,Z1).
weight2<-m^(st$d1+st$d2)/mu^2
double_hh <- st$h1*st$d1*st$d2
A<-rbind(weight2*(st$h1==0),weight2*(st$h1==1),st$d2-alpha,double_hh)
rhs<-c((1-q1)*qLH,q1*qHH,0,0)
# Each basic feasible vertex fixes the nonbasic masses at zero or their upper bounds.
feasible_vertices <- function(constraints, targets) {
 vertices <- list()
 for (free in combn(seq_along(u), nrow(constraints), simplify=FALSE)) {
  fixed <- setdiff(seq_along(u), free)
  free_matrix <- constraints[,free,drop=FALSE]
  if (abs(det(free_matrix))<1e-10) next
  configurations <- as.matrix(expand.grid(rep(list(0:1), length(fixed))))
  for (i in seq_len(nrow(configurations))) {
   x <- numeric(length(u))
   x[fixed] <- configurations[i,]*u[fixed]
   x[free] <- solve(free_matrix, targets-constraints[,fixed,drop=FALSE]%*%x[fixed])
   if (all(x>=-1e-10 & x<=u+1e-10)) vertices[[length(vertices)+1L]] <- x
  }
 }
 stopifnot(length(vertices)>1L)
 do.call(rbind, vertices)
}
vertices <- feasible_vertices(A, rhs)
at_incidence <- function(incidence) {
 incidence_constraint <- st$h1*((st$d1+st$d2>0)-incidence)
 feasible_vertices(rbind(A, incidence_constraint), c(rhs, 0))
}
# Pick illustrative ten-year frequencies and opposite ends of the forward ranges there.
incidences <- c(A=.45, B=.25)
vertices_a <- at_incidence(incidences["A"])
vertices_b <- at_incidence(incidences["B"])
sol <- list(A=vertices_a[which.min(rowSums(vertices_a)),],
            B=vertices_b[which.max(rowSums(vertices_b)),])
fixed_spot <- at_incidence(alpha)
fixed_spot_A <- fixed_spot[which.min(rowSums(fixed_spot)),]
fixed_spot_B <- fixed_spot[which.max(rowSums(fixed_spot)),]
pathrows<-list();summaries<-list();constraints<-list()
verify<-function(x) {
 z<-rbind(data.frame(st,h2=1,P=x),data.frame(st,h2=0,P=u-x))
 stopifnot(min(z$P)>-1e-12,abs(sum(z$P)-1)<1e-12,max(abs(A%*%x-rhs))<1e-12)
 z$Q10<-z$P*m^(z$d1+z$d2)/mu^2
 z$Q5<-z$P*m^z$d1/mu
 E<-cbind(z$h1==1,z$h1*z$h2==1,z$h2==1)
 D<-cbind(z$d1==1,z$d1+z$d2>0,z$d2==1)
 pp<-colSums(E*z$P)
 qq<-c(sum(E[,1]*z$Q5),sum(E[,2]*z$Q10),sum(E[,3]*z$Q10))
 overlap<-colSums(E*D*z$P)/pp
 stopifnot(max(abs(overlap[c(1,3)]-alpha))<1e-12,
  max(abs(qq-c(q1,q1*qHH,qf)))<1e-12,
  abs(sum(z$Q10)-1)<1e-12,abs(sum(z$Q5)-1)<1e-12,
  abs(sum(z$P*z$d1)-d)<1e-12,abs(sum(z$P*z$d2)-d)<1e-12,
  abs(sum(z$P*z$d1*z$d2)-d^2)<1e-12)
 # D2 independent of full discrete date-1 information, not merely of D1.
 for(h in 0:1)for(k in 0:1){ss<-z$h1==h & z$d1==k
  stopifnot(abs(sum(z$P[ss]*z$d2[ss])/sum(z$P[ss])-d)<1e-12)}
 qpaths<-vapply(0:3,function(i)sum(z$Q10[z$h1==i%/%2 & z$h2==i%%2]),numeric(1))
 nominal<-c(beta*mu*sum(z$Q5/ifelse(z$h1==1,1.25,1.10)),
 beta^2*mu^2*sum(z$Q10/(ifelse(z$h1==1,1.25,1.10)*ifelse(z$h2==1,1.25,1.10))))
 past<-sum(z$P*z$d1*z$h2)/pp[3]
 double_given_spot10 <- sum(z$P*z$h1*z$h2*z$d1*z$d2)/pp[2]
 stopifnot(abs(double_given_spot10)<1e-12,
           abs(qq[2]/pp[2]*mu^2 - (1+overlap[2]*(m-1)))<1e-12)
 full_weight<-sum(z$P*m^(z$d1+z$d2)*z$h2)/pp[3]
 list(paths=z,P=pp,Q=qq,overlap=overlap,qpaths=qpaths,nominal=nominal,
  double_given_spot10=double_given_spot10, severity_moment=rep(m,3),
  past_disaster_given_forward=past,full_weight=full_weight,
  omitted_factor=full_weight/(mu*w))
}
for(name in names(sol)) {
 a<-verify(sol[[name]])
 pathrows[[name]]<-data.frame(economy=name,a$paths)
 summaries[[name]]<-data.frame(economy=name,horizon=c('5y','10y','5y5y'),
  P=a$P,Q=a$Q,ratio=a$P/a$Q,disaster_conditional=a$overlap,
  severity_moment=a$severity_moment)
 constraints[[name]]<-data.frame(economy=name,disaster_probability=d,
  d1d2=d^2,bond5=beta*mu,bond10=beta^2*mu^2,
  nominal_bond5=a$nominal[1],nominal_bond10=a$nominal[2],
  two_losses_given_spot10=a$double_given_spot10,
  past_disaster_given_forward=a$past_disaster_given_forward,
  full_weight_forward=a$full_weight,omitted_factor=a$omitted_factor)
}
a<-verify(sol$A);b<-verify(sol$B)
stopifnot(max(abs(a$qpaths-b$qpaths),abs(a$nominal-b$nominal))<1e-12,
          max(abs(c(a$overlap[2],b$overlap[2])-incidences))<1e-12,
          abs(a$P[1]-b$P[1])<1e-12, all(a$P[2:3]<b$P[2:3]))
fixed_a <- verify(fixed_spot_A)
fixed_b <- verify(fixed_spot_B)
stopifnot(max(abs(fixed_a$P[1:2]-fixed_b$P[1:2]))<1e-12,
          abs(fixed_a$P[3]-fixed_b$P[3])>1e-3)
for(t in seq(0,1,length.out=101))verify(t*sol$A+(1-t)*sol$B)
quad<-integrate(function(z)shape*z0^shape*z^(gamma-shape-1),z0,Inf,rel.tol=1e-10)$value
stopifnot(abs(quad-m)<1e-8)
summary<-do.call(rbind,summaries)
write.csv(summary,file.path(out,'two_economies.csv'),row.names=FALSE)
write.csv(do.call(rbind,pathrows),file.path(out,'full_joint_probabilities.csv'),row.names=FALSE)
write.csv(do.call(rbind,constraints),file.path(out,'validation_and_missing_moment.csv'),row.names=FALSE)
write.csv(data.frame(st,upper=u,x_A=sol$A,x_B=sol$B),file.path(out,'construction.csv'),row.names=FALSE)
saveRDS(list(alpha=alpha,gamma=gamma,beta=beta,d=d,m=m,mu=mu,w=w,p1=p1,q1=q1,qHH=qHH,qLH=qLH,
 A=A,rhs=rhs,vertices=vertices,solutions=sol,fixed_spot_A=fixed_spot_A,fixed_spot_B=fixed_spot_B,
 summary=summary),file.path(out,'witness.rds'))
writeLines(c('All checks passed: exact full inflation-Q law, nominal and real bond prices,',
 'same conditional loss frequency in both five-year windows, same Pareto block loss law,',
 'iid consumption disasters independent of date-1 information, same CRRA preferences.',
 'Validated 101 convex combinations and independent Pareto quadrature.',
 sprintf('Fixing the HH loss frequency at 35.6 percent fixes both spot ratios. Forward P ranges from %.3f to %.3f percent.',
         100*fixed_a$P[3],100*fixed_b$P[3]),
 capture.output(print(summary,digits=5)),capture.output(print(do.call(rbind,constraints),digits=5))),
 file.path(out,'verification.txt'))
print(summary,digits=5);print(do.call(rbind,constraints),digits=5)
