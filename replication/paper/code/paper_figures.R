script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))
out<-normalizePath(file.path(dirname(normalizePath(script)),'..'))
inp<-file.path(out,'inputs');dest<-file.path(out,'results/Figures')
source(file.path(out,'code/paper_style.R'))
rat<-read.csv(file.path(inp,'ratios.csv'))
fit<-read.csv(file.path(inp,'fit.csv'))
rmse<-read.csv(file.path(inp,'fit_rmse.csv'))
annual<-read.csv(file.path(inp,'forward_annual.csv'))
emp<-read.csv(file.path(inp,'empirical_ratios.csv'))
phys<-read.csv(file.path(inp,'empirical_P.csv'))
growth<-read.csv(file.path(inp,'growth_standardized.csv'))
cg<-read.csv(file.path(inp,'consumption_diagnostics.csv'))
nber<-read.csv(file.path(inp,'nber.csv'))
ref<-readRDS(file.path(inp,'hamilton_reference.rds'))
paneldata<-readRDS(file.path(inp,'panel.rds'))
hrr_high<-1/(1+.356*(5.45*1.03^3/(5.45-3)-1))
hrr_low<-.9604566
start<-as.Date('2015-01-01');finish<-as.Date('2024-10-31')
begin<-function(name,w=6.8,h=5.3)paper_pdf(file.path(dest,name),w,h)
times<-function(from=start,to=finish) {
 yy<-as.integer(format(c(from,to),'%Y'));y<-seq(yy[1],yy[2],by=if(diff(yy)>5)2 else 1)
 axis(1,at=as.numeric(as.Date(paste0(y,'-01-01'))),labels=y)
}
shade<-function(yr)for(j in seq_len(nrow(nber)))
 rect(as.numeric(as.Date(nber$start[j])),yr[1],as.numeric(as.Date(nber$end_exclusive[j])),yr[2],col='grey91',border=NA)
frame<-function(yr,label,ylab=expression(P/Q^{(r)}),from=start,to=finish,shade_nber=TRUE) {
 paper_par(mar=c(2.1,3.4,1.6,.5))
 plot(as.numeric(c(from,to)),yr,type='n',axes=FALSE,xlab='',ylab=ylab,xaxs='i',yaxs='i')
 if(shade_nber)shade(yr)
 abline(h=pretty(yr,n=4),col='grey92',lwd=.5)
 times(from,to);axis(2,at=pretty(yr,n=4),las=1);box(bty='l')
 title(main=label,line=.45,font.main=1,cex.main=.95)
}
model_band<-function(z) {
 xx<-as.numeric(as.Date(z$month))
 polygon(c(xx,rev(xx)),c(z$lower_95,rev(z$upper_95)),col='#D0DEE8',border=NA)
 lines(xx,z$ratio,col='black',lwd=1.3)
}
legend_box<-function(legend,...,ncol=2,cex=.86) {
 par(mar=rep(0,4));plot.new();legend('center',legend=legend,ncol=ncol,bty='n',cex=cex,...)
}
# Same eight spot bins and same saved HRR fitted values.
begin('PG_monthly_fit_RMSE.pdf',6.8,4.7)
layout(rbind(1,2,3),heights=c(3,3,.65))
for(h in c('5y','10y')) {
 z<-subset(rmse,source==paste0('market_',h));z<-z[order(z$month),]
 yr<-c(0,1.06*max(z$model_rmse_pp,z$hrr_rmse_pp))
 frame(yr,if(h=='5y')'(a) Real spot 5 years'else'(b) Real spot 10 years','RMSE (probability points)',as.Date('2011-01-01'))
 lines(as.numeric(as.Date(z$month)),z$hrr_rmse_pp,col='grey50',lty=2,lwd=1.2)
 lines(as.numeric(as.Date(z$month)),z$model_rmse_pp,lwd=1.3)
}
legend_box(c('Monthly model','HRR'),col=c('black','grey50'),lty=c(1,2),lwd=1.3,ncol=2);dev.off()

ratios_figure<-function(side,cuts,name) {
 begin(name,6.8,7.8);layout(rbind(matrix(1:6,ncol=2,byrow=TRUE),c(7,7)),heights=c(3,3,3,.75))
 reference<-if(side=='high')hrr_high else hrr_low
 count<-0
 for(cutoff in cuts)for(h in c('5y','5y5y')) {
  count<-count+1;z<-subset(rat,tail==side&horizon==h&cutoff_pct==cutoff&as.Date(month)>=start)
  z<-z[order(z$month),];yr<-c(0,max(z$upper_95,reference)*1.08)
  label<-paste0('(',letters[count],') ',if(h=='5y')'5 years'else'5y5y',
   ': inflation ',if(side=='high')'> 'else'<= ',cutoff,'%')
  frame(yr,label);model_band(z);abline(h=reference,col='grey45',lty=3,lwd=1)
 }
 legend_box(c('Model P / Q','95%: HAC parameters + filtering','HRR scalar benchmark'),
  col=c('black','#D0DEE8','grey45'),lty=c(1,NA,3),lwd=c(1.3,NA,1),pch=c(NA,15,NA),
  pt.cex=1.3,ncol=2);dev.off()
}
ratios_figure('high',c(3,3.5,4),'PG_monthly_model_ratios.pdf')
ratios_figure('low',c(1,.5,0),'PG_monthly_low_ratios.pdf')

begin('PG_monthly_empirical_spot.pdf',6.8,5.6);layout(rbind(1,2,3),heights=c(3,3,.95))
for(cutoff in c(3,3.5)) {
 z<-emp[emp$cutoff_pct==cutoff,];z<-z[order(z$date),]
 a<-subset(rat,tail=='high'&horizon=='5y'&cutoff_pct==cutoff&as.Date(month)>=start)
 yr<-c(0,1.05*max(z$upper_ratio,z$ratio_pds,z$ratio_smp,a$upper_95,hrr_high))
 frame(yr,paste0(if(cutoff==3)'(a)'else'(b)',' 5 years: inflation > ',cutoff,'%'))
 model_band(a);abline(h=hrr_high,col='grey45',lty=3,lwd=.9)
 xx<-as.numeric(as.Date(z$date))
 segments(xx,z$lower_ratio,xx,z$upper_ratio,col='#B78B51',lwd=.8)
 points(xx,z$consensus_ratio,pch=18,col='#7B5424',cex=.65)
 points(xx,z$ratio_pds,pch=1,col='#23748A',cex=.6)
 points(xx,z$ratio_smp,pch=2,col='#A3532C',cex=.6)
}
legend_box(c('Model P / Q','95%: HAC parameters + filtering','PDS / option Q','SMP / option Q','Consensus / option Q','95% empirical band; Q fixed'),
 col=c('black','#D0DEE8','#23748A','#A3532C','#7B5424','#B78B51'),
 lty=c(1,NA,NA,NA,NA,1),pch=c(NA,15,1,2,18,NA),lwd=1.1,pt.cex=1.1,ncol=2,cex=.81);dev.off()

begin('PG_monthly_forward_P.pdf',6.8,5.5);layout(rbind(1,2,3),heights=c(3,3,.8))
for(cutoff in c(3,3.5)) {
 z<-subset(phys,horizon=='5y5y'&cutoff_pct==cutoff);z<-z[order(z$date),]
 a<-subset(rat,tail=='high'&horizon=='5y5y'&cutoff_pct==cutoff&as.Date(month)>=start)
 yr<-c(0,100*max(z$upper_P,z$p_dealers,z$p_smp,a$p_upper)*1.08)
 frame(yr,paste0(if(cutoff==3)'(a)'else'(b)',' 5y5y: inflation > ',cutoff,'%'),'Probability P (%)')
 xx_model<-as.numeric(as.Date(a$month))
 polygon(c(xx_model,rev(xx_model)),100*c(a$p_lower,rev(a$p_upper)),col='#D0DEE8',border=NA)
 lines(xx_model,100*a$p,lwd=1.3)
 xx<-as.numeric(as.Date(z$date))
 segments(xx,100*z$lower_P,xx,100*z$upper_P,col='#B78B51',lwd=.8)
 points(xx,100*z$consensus_P,pch=18,col='#7B5424',cex=.65)
 points(xx,100*z$p_dealers,pch=1,col='#23748A',cex=.6)
 points(xx,100*z$p_smp,pch=2,col='#A3532C',cex=.6)
}
legend_box(c('Model P','95% model interval','PDS','SMP','Consensus','95% empirical band'),
 col=c('black','#D0DEE8','#23748A','#A3532C','#7B5424','#B78B51'),
 lty=c(1,NA,NA,NA,NA,1),pch=c(NA,15,1,2,18,NA),lwd=1.1,ncol=3,cex=.80);dev.off()

# External indicators are the approved frozen, centered/scaled series.
begin('PG_external_risk_gap.pdf',6.8,4.5);layout(rbind(1,2),heights=c(4.8,1.25))
g<-growth[as.Date(growth$date)>=start,]
yr<-range(g$z);yr<-yr+diff(yr)*c(-.06,.07)
frame(yr,'','Risk (standard deviations)')
abline(h=0,col='grey65',lwd=.6)
keys<-c('model_probability','model_gap','nyfed_gap','pds','smp')
cols<-c('#111111','#666666','#A33D3D','#23748A','#5E7F32')
ltys<-c(1,2,1,3,4)
for(j in c(4,5,3,2,1)) {
 z<-g[g$series==keys[j],];z<-z[order(z$date),]
 lines(as.numeric(as.Date(z$date)),z$z,col=cols[j],lty=ltys[j],lwd=1.3)
}
legend_box(c('Model: consumption decline, 5 years','Model: Q50-Q10 of C, 5 years',
 'NYFed: Q50-Q10 of GDP, 1 year','PDS: NBER recession in 6 months',
 'SMP: NBER recession in 6 months','NBER recessions'),
 col=c(cols,'grey70'),lty=c(ltys,NA),lwd=c(rep(1.3,5),NA),
 pch=c(rep(NA,5),22),pt.bg=c(rep(NA,5),'grey91'),pt.cex=1.3,ncol=2,cex=.8);dev.off()

begin('PG_monthly_states.pdf',6.8,6.2);layout(rbind(1,2,3))
states<-ref$filter$states
for(k in 1:3) {
 v<-if(k==1)states[,k]else 12*states[,k]
 yr<-range(v);yr<-yr+diff(yr)*c(-.06,.08)
 frame(yr,c('(a) Gaussian inflation factor','(b) High-inflation intensity','(c) Low-inflation intensity')[k],
  if(k==1)'Annualized log pp'else'Expected arrivals per year',as.Date('2011-01-01'))
 lines(as.numeric(as.Date(paneldata$months)),v,lwd=1.1)
};dev.off()

dates<-c('2011-09-01','2021-02-01','2022-06-01','2024-10-01')
binlabels<-c('<=-1','(-1,0]','(0,1]','(1,2]','(2,3]','(3,4]','(4,5]','>5')
distributions<-function(forward=FALSE) {
 begin(if(forward)'PG_monthly_annual_distributions.pdf'else'PG_monthly_spot_distributions.pdf',
  6.8,if(forward)5.8 else 8)
 if(forward)layout(rbind(c(1,2),c(3,4),c(5,5)),heights=c(3,3,.7))
 else layout(rbind(matrix(1:8,ncol=2,byrow=TRUE),c(9,9)),heights=c(3,3,3,3,.7))
 counter<-0
 for(date in dates)for(h in if(forward)'annual'else c('5y','10y')) {
  counter<-counter+1
  if(forward) {
   z<-annual[annual$month==date,];v<-z$model_14;obs<-z$observed;hr<-z$hrr
  }else {
   z<-fit[fit$month==date&fit$source==paste0('market_',h),];v<-z$fitted;obs<-z$observed;hr<-z$hrr
  }
  stopifnot(nrow(z)==8,identical(z$bin,1:8))
  yr<-c(0,100*max(v,obs,hr,if(!forward)z$upper else 0)*1.1)
  paper_par(mar=c(2.5,3.1,1.55,.5))
  plot(1:8,yr[1]+rep(0,8),type='n',ylim=yr,xlim=c(1,8),axes=FALSE,xlab='',ylab='Probability (%)',yaxs='i')
  abline(h=pretty(yr,n=4),col='grey92',lwd=.5)
  axis(1,at=1:8,labels=binlabels,cex.axis=.64);axis(2,at=pretty(yr,n=4),las=1);box(bty='l')
  if(!forward)segments(1:8,100*z$lower,1:8,100*z$upper,col='#86A5B9',lwd=1)
  lines(1:8,100*hr,col='grey50',lty=2,lwd=1.1);lines(1:8,100*v,lwd=1.2)
  points(1:8,100*obs,pch=1,cex=.65)
  title(main=paste0('(',letters[counter],') ',substr(date,1,7),if(forward)''else paste0(' - ',h)),line=.45,font.main=1,cex.main=.95)
 }
 legend_box(c('Observed bins','Monthly model','HRR'),col=c('black','black','grey50'),pch=c(1,NA,NA),
  lty=c(NA,1,2),lwd=1.2,ncol=3,cex=.85);dev.off()
}
distributions(FALSE);distributions(TRUE)

begin('PG_monthly_consumption.pdf',6.8,4.8);layout(rbind(1,2,3),heights=c(3,3,.7))
for(H in c(60,120)) {
 z<-cg[cg$horizon_months==H,];z<-z[order(z$month),]
 yr<-range(z$mean_annual_cagr_pct,z$gar95_annual_cagr_pct,0);yr<-yr+diff(yr)*c(-.07,.08)
 frame(yr,paste0(if(H==60)'(a)'else'(b)',' Consumption growth over ',H/12,' years'),
  'Percent per year',as.Date('2011-01-01'))
 abline(h=0,col='grey65',lwd=.6)
 lines(as.numeric(as.Date(z$month)),z$mean_annual_cagr_pct,lwd=1.3)
 lines(as.numeric(as.Date(z$month)),z$gar95_annual_cagr_pct,lwd=1.2,col='grey45',lty=2)
}
legend_box(c('Expected annualized geometric growth','Lower 5% quantile (Growth-at-Risk)'),
 col=c('black','grey45'),lty=c(1,2),lwd=1.2,ncol=1,cex=.85);dev.off()


source(file.path(out,'code/add_figures_tables.R'))
