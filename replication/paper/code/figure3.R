script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))
out<-normalizePath(file.path(dirname(normalizePath(script)),'..'))
source(file.path(out,'code/paper_style.R'))
rat<-read.csv(file.path(out,'inputs/ratios.csv'))
emp<-read.csv(file.path(out,'inputs/empirical_ratios.csv'))
nber<-read.csv(file.path(out,'inputs/nber.csv'))
stopifnot(all(abs(emp$ratio_pds-emp$p_dealers/emp$q_option)<1e-12),
          all(abs(emp$ratio_smp-emp$p_smp/emp$q_option)<1e-12))
start<-as.Date('2015-01-01');finish<-as.Date('2024-10-31')
hrr<-1/(1+.356*(5.45*1.03^3/(5.45-3)-1))
dest<-file.path(out,'results/Figures/PG_monthly_model_ratios.pdf')
paper_pdf(dest,7.2,8.2)
layout(rbind(matrix(1:9,ncol=3,byrow=TRUE),rep(10,3)),heights=c(3,3,3,.8))
audit<-list();index<-0
for(cutoff in c(3,3.5,4))for(h in c('5y','10y','5y5y')) {
  index<-index+1
  z<-subset(rat,tail=='high'&horizon==h&cutoff_pct==cutoff&as.Date(month)>=start)
  z<-z[order(z$month),]
  stopifnot(nrow(z)>0,!anyDuplicated(z$month),all(z$lower_95<=z$ratio),all(z$ratio<=z$upper_95),
            all(z$pricing_measure=='real'),all(z$model=='nominal'),all(z$method=='NW12'))
  e<-emp[FALSE,]
  if(h=='5y')e<-subset(emp,cutoff_pct==cutoff&as.Date(date)>=start&as.Date(date)<=finish)
  yr<-c(0,1.08*max(z$upper_95,hrr,e$ratio_pds,e$ratio_smp,na.rm=TRUE))
  paper_par(mar=c(2.05,3.1,1.65,.45),mgp=c(2,.5,0))
  plot(as.numeric(c(start,finish)),yr,type='n',axes=FALSE,xlab='',ylab=expression(P/Q^{(r)}),xaxs='i',yaxs='i')
  for(j in seq_len(nrow(nber)))rect(as.numeric(as.Date(nber$start[j])),yr[1],as.numeric(as.Date(nber$end_exclusive[j])),yr[2],col='grey91',border=NA)
  ticks<-as.Date(paste0(c(2015,2019,2023),'-01-01'))
  axis(1,at=as.numeric(ticks),labels=c(2015,2019,2023));axis(2,at=pretty(yr,n=4),las=1);box(bty='l')
  abline(h=pretty(yr,n=4),col='grey92',lwd=.5)
  xx<-as.numeric(as.Date(z$month))
  polygon(c(xx,rev(xx)),c(z$lower_95,rev(z$upper_95)),col='#D0DEE8',border=NA)
  abline(h=hrr,col='grey45',lty=3,lwd=1)
  lines(xx,z$ratio,col='black',lwd=1.3)
  if(nrow(e)>0) {
    ex<-as.numeric(as.Date(e$date))
    points(ex,e$ratio_pds,pch=1,col='#23748A',cex=.65,lwd=.85)
    points(ex,e$ratio_smp,pch=2,col='#A3532C',cex=.65,lwd=.85)
  }
  title(main=paste0('(',letters[index],') ',switch(h,'5y'='5y spot','10y'='10y spot','5y5y'='5y5y'),': > ',cutoff,'%'),line=.45,font.main=1,cex.main=.95)
  audit[[index]]<-data.frame(horizon=h,cutoff_pct=cutoff,model_months=nrow(z),survey_dates=nrow(e),ymax=yr[2])
}
par(mar=rep(0,4));plot.new()
legend('center',legend=c('Model P / Q','95%: HAC parameters + filtering','HRR scalar benchmark',
                         'PDS / option Q (5y)','SMP / option Q (5y)'),
       col=c('black','#D0DEE8','grey45','#23748A','#A3532C'),lty=c(1,NA,3,NA,NA),
       pch=c(NA,15,NA,1,2),lwd=c(1.3,NA,1,NA,NA),pt.cex=1.1,ncol=2,bty='n',cex=.87)
dev.off()
write.csv(do.call(rbind,audit),file.path(out,'validation/figure3_panels.csv'),row.names=FALSE)
print(do.call(rbind,audit))
