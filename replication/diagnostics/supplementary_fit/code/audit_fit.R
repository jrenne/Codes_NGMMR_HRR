args<-commandArgs(trailingOnly=TRUE)
root<-normalizePath(args[1]);out<-normalizePath(args[2])
suppressPackageStartupMessages(library(R.matlab))
un<-function(x){while(is.list(x)&&length(x)==1)x<-x[[1]];x}
allbins<-list();allstats<-list();structures<-list();loaded<-list()
for(country in c('US','EZ'))for(freq in c('quart_mid','monthquart')) {
  file<-file.path(root,'input',paste0('results_est_101_',country,'_',freq,'.mat'))
  z<-readMat(file);fd<-un(z$fs.data);fm<-un(z$fs.model);gd<-un(z$gs.data);gm<-un(z$gs.model)
  n<-dim(gd)[3]
  structures[[length(structures)+1]]<-data.frame(country,freq,data_dates=n,
    model_dates=dim(gm)[3],parameter_count=length(un(if(freq=='quart_mid')z$pis else z$pinew)))
  fm<-fm[,seq_len(n)];gm<-gm[,,seq_len(n)]
  dates<-if(freq=='quart_mid')seq(as.Date('2011-02-01'),by='3 months',length.out=n)else
    seq(as.Date('2011-01-01'),by='month',length.out=n)
  data<-rbind(gd[,1,],gd[,2,],fd);model<-rbind(gm[,1,],gm[,2,],fm)
  e<-model-data;rmse<-sqrt(colMeans(e^2));mse<-colMeans(e^2)
  qs<-drop(z$Qs);kind<-if(max(abs(qs-rmse))<1e-12)'RMSE'else if(max(abs(qs-mse))<1e-12)'MSE'else'neither'
  stopifnot(kind!='neither')
  r2<-1-colSums(e^2)/colSums(sweep(data,2,colMeans(data))^2)
  stopifnot(max(abs(z$R2[,1]-r2))<1e-7)
  allstats[[length(allstats)+1]]<-data.frame(country,freq,date=dates,Qs=qs,Qs_kind=kind,
    overall_rmse_pp=100*rmse,overall_mse=mse,r2,
    spot5_rmse_pp=100*sqrt(colMeans(e[1:8,]^2)),
    spot10_rmse_pp=100*sqrt(colMeans(e[9:16,]^2)),
    annual_forward_rmse_pp=100*sqrt(colMeans(e[17:24,]^2)))
  for(i in seq_len(n))allbins[[length(allbins)+1]]<-data.frame(country,freq,date=dates[i],
    horizon=rep(c('5y','10y','annual_forward'),each=8),bin=rep(1:8,3),data=data[,i],model=model[,i])
  loaded[[paste(country,freq)]]<-list(z=z,data=data,model=model,dates=dates)
}
stats<-do.call(rbind,allstats);bins<-do.call(rbind,allbins)
write.csv(stats,file.path(out,'data/recomputed_errors.csv'),row.names=FALSE)
write.csv(bins,file.path(out,'data/stored_bins.csv'),row.names=FALSE)
write.csv(do.call(rbind,structures),file.path(out,'data/object_dimensions.csv'),row.names=FALSE)
pdf<-read.csv(file.path(out,'data/pdf_curves.csv'))
metric<-function(z)data.frame(variant=z$variant[1],horizon=z$horizon[1],
  rmse_pp=100*sqrt(mean((z$model-z$data)^2)),max_abs_error_pp=100*max(abs(z$model-z$data)))
scores<-do.call(rbind,lapply(split(pdf,list(pdf$variant,pdf$horizon)),metric))
for(v in unique(pdf$variant)) {
  a<-pdf[pdf$variant==v,]
  scores<-rbind(scores,data.frame(variant=v,horizon='all_24',rmse_pp=100*sqrt(mean((a$model-a$data)^2)),
    max_abs_error_pp=100*max(abs(a$model-a$data))))
}
write.csv(scores,file.path(out,'data/figure_rmse_comparison.csv'),row.names=FALSE)

# The three packaged quart_mid PDF curves match the stored quarter 2021Q1.
q<-loaded[['US quart_mid']];i<-which(q$dates==as.Date('2021-02-01'))
p<-pdf[pdf$variant=='packaged_quart_mid',]
p<-p[order(match(p$horizon,c('5y','10y','annual_forward')),p$bin),]
err<-max(abs(c(p$data-q$data[,i],p$model-q$model[,i])))
stopifnot(err<1e-6)
cat('Packaged quart_mid PDF vs saved arrays max abs error:',err,'\n')

# Search all supplied US dates, with the same bins and measures, for the figure's
# data and model lines. This tests a mistaken month/quarter index directly.
nearest<-list()
for(v in unique(pdf$variant))for(freq in c('quart_mid','monthquart'))for(series in c('data','model')) {
  z<-loaded[[paste('US',freq)]]
  p<-pdf[pdf$variant==v,];p<-p[order(match(p$horizon,c('5y','10y','annual_forward')),p$bin),]
  errs<-sqrt(colMeans((z[[series]]-p[[series]])^2))
  ids<-head(order(errs),5)
  nearest[[length(nearest)+1]]<-data.frame(variant=v,freq,series,rank=1:5,date=z$dates[ids],rmse_distance_pp=100*errs[ids])
}
write.csv(do.call(rbind,nearest),file.path(out,'data/nearest_stored_dates.csv'),row.names=FALSE)

# Independent exact sum-state recursion verifies the fitted parameters, not just
# the arrays. Half-point integer states avoid the MATLAB tolerance/grouping step.
state<-c(-4,-1,1,3,5,7,9,12);sums<- -40:120
transition<-function(x) {
  dm<-c(-x[3]-x[4]-x[5]-x[6],-x[3]-x[4]-2*x[5])
  A<-diag(8)+diag(c(-5*x[1],-x[3]-x[5]-x[6],dm,rev(dm),-x[4]-x[5]-x[6],-5*x[2]))
  A[cbind(1:7,2:8)]<-c(x[1],x[6],x[6],x[5],x[5],x[5],x[4]+x[5])
  A[cbind(2:8,1:7)]<-c(x[3]+x[5],x[5],x[5],x[5],x[6],x[6],x[2])
  A[3:6,1]<-x[3];A[3:6,8]<-x[4];A[1,3:6]<-x[1];A[8,3:6]<-x[2];A
}
distributions<-function(A,bt) {
  mass<-matrix(0,length(sums),8);mass[cbind(match(state,sums),1:8)]<-A[bt,]
  spot<-list()
  for(h in 2:10) {
    moved<-mass%*%A;nextmass<-mass*0
    for(j in 1:8){dest<-match(sums+state[j],sums);ok<-!is.na(dest);nextmass[dest[ok],j]<-moved[ok,j]}
    mass<-nextmass
    if(h%in%c(5,10)) {
      p<-rowSums(mass);avg<-sums/(2*h);limits<-c(-Inf,-1:5,Inf)
      spot[[as.character(h)]]<-vapply(1:8,function(j)sum(p[avg>limits[j]+1e-8&avg<=limits[j+1]+1e-8]),numeric(1))
    }
  }
  v<-diag(8)[bt,];ff<-numeric(8)
  for(h in 1:10){v<-drop(v%*%A);if(h>=6)ff<-ff+v/5}
  c(spot[['5']],spot[['10']],ff)
}
raw<-readMat(file.path(root,'input/dists_US.mat'));infl<-as.vector(raw$infl)
validation<-list()
for(freq in c('quart_mid','monthquart')) {
  q<-loaded[[paste('US',freq)]]
  ids<-if(freq=='quart_mid')41 else 121:123
  for(i in ids) {
    if(freq=='quart_mid') {
      pars<-as.vector(un(q$z$pis));x<-c(pars[1:3],pars[(3*i+1):(3*i+3)])
      x<-x[c(1,2,4,5,6,3)];monthid<-2+(i-1)*3
    }else{x<-un(q$z$pinew)[,i];monthid<-i}
    bt<-which(c(-1:5,Inf)>=infl[monthid])[1]
    rebuilt<-distributions(transition(x),bt)
    err<-max(abs(rebuilt-q$model[,i]));stopifnot(err<1e-10)
    validation[[length(validation)+1]]<-data.frame(freq,date=q$dates[i],initial_bin=bt,max_abs_error=err)
  }
}
write.csv(do.call(rbind,validation),file.path(out,'data/parameter_reconstruction_checks.csv'),row.names=FALSE)
published<-read.csv(file.path(out,'data/published_figure3_rmse.csv'));published$date<-as.Date(published$date)
q<-stats[stats$country=='US'&stats$freq=='monthquart',]
published$stored_rmse_pp<-q$overall_rmse_pp[match(published$date,q$date)]
published$difference_pp<-published$published_figure3_rmse_pp-published$stored_rmse_pp
write.csv(published,file.path(out,'data/figure3_vs_stored_errors.csv'),row.names=FALSE)
cat('Published Figure3 vs recomputed monthly: max difference pp',max(abs(published$difference_pp)),'\n')
print(scores,row.names=FALSE,digits=6)
print(subset(stats,country=='US'&date>=as.Date('2021-01-01')&date<=as.Date('2021-03-01')),row.names=FALSE,digits=6)
print(head(do.call(rbind,nearest),10),row.names=FALSE,digits=6)
