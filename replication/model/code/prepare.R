script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE));task<-normalizePath(file.path(dirname(script),'..'))
panel<-readRDS(file.path(task,'inputs/panel_real_reference.rds'));previous<-panel
rawdir<-file.path(task,'../data/HRR')
aggregate_bins<-function(x) {
 bins<-cut(round(x$support*200),c(-Inf,-2,0,2,4,6,8,10,Inf),right=TRUE,labels=FALSE)
 vapply(1:8,function(b)sum(x$frequency[bins==b]),numeric(1))
}
spot<-as.data.frame(haven::read_dta(file.path(rawdir,'US_dist_Z_monthly.dta')))
spot$month<-paste0(format(spot$date_stata,'%Y-%m'),'-01')
spot<-subset(spot,month%in%panel$months&maturity%in%c(5,10))
observations<-tails<-list();alignment<-numeric()
for(t in seq_along(panel$months))for(h in 1:2) {
 month<-panel$months[t];H<-c(5,10)[h]
 for(type in c('N','Q')) {
  a<-spot[spot$month==month&spot$maturity==H&spot$type==type,]
  stopifnot(nrow(a)==21,all(is.finite(a$frequency)))
  pr<-aggregate_bins(a);stopifnot(abs(sum(pr)-1)<1e-7,min(pr)>0)
  observations[[length(observations)+1]]<-data.frame(month=month,quote_date=as.character(a$date_stata[1]),
   horizon=paste0(H,'y'),measure=if(type=='N')'nominal'else'real',bin=1:8,observed=pr)
  for(k in c(0,3,3.5,4,5)) {
   high<-k>0;prob<-sum(a$frequency[if(high)round(a$support*200)>k*2 else round(a$support*200)<=k*2])
   tails[[length(tails)+1]]<-data.frame(month=month,horizon=paste0(H,'y'),measure=if(type=='N')'nominal'else'real',
    tail=if(high)'high'else'low',cutoff_pct=k,observed=prob)
  }
  if(type=='Q')alignment<-c(alignment,max(abs(pr-previous$groups[[t]][[h]]$probabilities)))
  if(type=='N')panel$groups[[t]][[h]]$probabilities<-pr
 }
}
stopifnot(max(alignment)<1e-10)
# Keep survey groups and CPI exactly. Recompute only the market probability-
# dependent covariance reference, using the same normalization rule as before.
for(h in 1:2) {
 pm<-colMeans(do.call(rbind,lapply(panel$groups,function(gs)gs[[h]]$probabilities)))
 pm<-pmax(pm,1e-6);pm<-pm/sum(pm);normalization<-sum(1/pm)
 for(t in seq_along(panel$months)) {
  z<-panel$groups[[t]][[h]];z$mean_probabilities<-pm
  z$base_covariance<-normalization*(diag(pm)-tcrossprod(pm));z$normalization<-normalization
  z$kept<-as.integer(setdiff(1:8,which.max(pm))-1L);panel$groups[[t]][[h]]<-z
 }
}
stopifnot(identical(panel$cpi_lag2,previous$cpi_lag2))
for(t in seq_along(panel$months))stopifnot(identical(panel$groups[[t]][-(1:2)],previous$groups[[t]][-(1:2)]))
panel$provenance<-'Nominal payment-forward market spot 5y/10y distributions; unchanged PDS/SMP physical surveys and lagged CPI. No market forwards fitted.'
saveRDS(panel,file.path(task,'inputs/panel_heteroscedastic.rds'))
write.csv(do.call(rbind,observations),file.path(task,'inputs/spot_observations.csv'),row.names=FALSE)
write.csv(do.call(rbind,tails),file.path(task,'inputs/spot_tail_observations.csv'),row.names=FALSE)
annual<-as.data.frame(haven::read_dta(file.path(rawdir,'US_dist_Y_monthly.dta')))
annual$month<-paste0(format(annual$date_stata,'%Y-%m'),'-01')
annual<-subset(annual,month%in%panel$months)
annual<-unique(annual)
rows<-list()
for(month in panel$months)for(type in c('N','Q'))for(year in 6:10) {
 a<-annual[annual$month==month&annual$type==type&annual$maturity==year,]
 stopifnot(nrow(a)>0,abs(sum(a$frequency)-1)<1e-6)
 rows[[length(rows)+1]]<-data.frame(month=month,year=year,measure=if(type=='N')'nominal'else'HRR_adjusted',bin=1:8,observed=aggregate_bins(a))
}
annual<-do.call(rbind,rows);write.csv(annual,file.path(task,'inputs/annual_forward_observations.csv'),row.names=FALSE)
checks<-data.frame(months=length(panel$months),max_real_reference_discrepancy=max(alignment),
 min_nominal_bin=min(do.call(rbind,observations)$observed),market_forward_targets=0)
write.csv(checks,file.path(task,'validation/target_alignment.csv'),row.names=FALSE)
print(checks)
