args<-commandArgs(trailingOnly=TRUE)
script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE));revision<-normalizePath(file.path(dirname(script),'..'))
figures<-file.path(revision,'../paper/results/Figures')
suppressPackageStartupMessages(library(ragg))
draw_files<-function(name,width,height,draw) {
  pdf(file.path(figures,paste0(name,'.pdf')),width=width,height=height,
      family='Times',pointsize=16.5,useDingbats=FALSE)
  tryCatch(draw(),finally=dev.off())
  agg_png(file.path(revision,'figures',paste0(name,'.png')),width=width,height=height,
          units='in',res=180,pointsize=16.5)
  tryCatch(draw(),finally=dev.off())
}
defaults<-function()par(family='serif',las=1,mgp=c(2.5,.65,0),tck=-.02,
                         oma=c(.2,.4,.3,.3),lend='butt')
tail_data<-read.csv(file.path(revision,'inputs/hrr_survey_bounds.csv'))
draw_survey<-function() {
  defaults()
  layout(matrix(c(1,2,3,4,5,5),ncol=2,byrow=TRUE),heights=c(1,1,.35))
  par(cex=1)
  panel<-0
  for(t in c('low','high')) {
    all<-tail_data[tail_data$tail==t,]
    ymax<-1.12*100*max(all$p_hrr,all$p_pds,all$p_smp,na.rm=TRUE)
    for(h in c('0y5y','5y5y')) {
      panel<-panel+1;par(mar=c(2.2,3.9,3.1,.8))
      a<-all[all$horizon==h,];a$date<-as.Date(paste0(a$month,'-01'));a<-a[order(a$date),]
      plot(range(a$date),c(0,ymax),type='n',axes=FALSE,xlab='',ylab='Probability (%)',
           ylim=c(-.025*ymax,ymax),xaxs='r',yaxs='i')
      polygon(c(a$date,rev(a$date)),100*c(pmin(a$p_pds,a$p_smp),rev(pmax(a$p_pds,a$p_smp))),
              col='grey90',border=NA)
      lines(a$date,100*a$p_hrr,lty=3,lwd=1.6)
      points(a$date,100*a$p_pds,pch=1,cex=.65,lwd=.9)
      points(a$date,100*a$p_smp,pch=2,cex=.65,lwd=.9)
      axis.Date(1,at=pretty(a$date,n=3),format='%Y-%m')
      axis(2,at=pretty(c(0,ymax)));box(bty='l')
      title(main=paste0('(',letters[panel],') ',if(t=='low')'Deflation'else'High inflation',
                       ' - ',if(h=='0y5y')'5 years'else'5y5y'),font.main=1,cex.main=1.05,line=1.8)
      sub<-if(t=='low')expression(pi < 0*'%'~'(HRR);'~~pi <= 0.5*'%'~'(surveys)')else
        if(h=='0y5y')expression(pi > 3.5*'%'~'(HRR and surveys)')else
          expression(pi > 4*'%'~'(HRR);'~~pi > 3.5*'%'~'(surveys)')
      mtext(sub,side=3,line=.35,cex=.85)
    }
  }
  par(mar=c(0,0,0,0));plot.new();plot.window(xlim=c(0,1),ylim=c(0,1))
  legend(.5,.82,legend='HRR published series',lty=3,lwd=1.6,bty='n',
         xjust=.5,yjust=1,cex=.9,seg.len=3)
  legend(.5,.20,legend=c('PDS','SMP','Range between PDS and SMP'),pch=c(1,2,22),
         pt.bg=c(NA,NA,'grey90'),col=c('black','black','grey90'),pt.cex=c(.8,.8,1.7),
         horiz=TRUE,bty='n',xjust=.5,yjust=.5,cex=.9)
}
draw_files('R2_hrr_survey_bounds',10.5,8,draw_survey)

d<-read.csv(file.path(revision,'inputs/threshold_4_comparison.csv'));d$date<-as.Date(d$date)
draw_grid<-function() {
  defaults()
  layout(matrix(c(1:6,7,7),ncol=2,byrow=TRUE),heights=c(1,1,1,.27))
  par(cex=1)
  k<-0
  for(h in c('5','10','5y5y')) {
    ymax<-max(d$ge_pct[d$horizon==h])*1.08
    for(country in c('US','EZ')) {
      k<-k+1;z<-d[d$country==country&d$horizon==h,];z<-z[order(z$date),]
      par(mar=c(2.05,3.9,3.15,.8))
      plot(z$date,z$ge_pct,type='n',axes=FALSE,xlab='',ylab='Probability (%)',
           ylim=c(0,ymax),xaxs='i',yaxs='i')
      polygon(c(z$date,rev(z$date)),c(z$ge_pct,rev(z$gt_pct)),col='grey86',border=NA)
      lines(z$date,z$ge_pct,lwd=1.6);lines(z$date,z$gt_pct,lwd=1.6,lty=2)
      ticks<-as.Date(paste0(c(2012,2016,2020,2024),'-01-01'))
      axis.Date(1,at=ticks,format='%Y');axis(2);box(bty='l')
      title(main=paste0('(',letters[k],') ',if(country=='US')'United States'else'Euro area',
                       ' - ',if(h=='5y5y')'5y5y'else paste(h,'years')),
            font.main=1,cex.main=1.02,line=1.85)
      sub<-if(h=='5y5y')expression('Discrete forward:'~~pi >= 4*'%'~~'/'~~pi > 4*'%')else
        expression('Spot bins:'~~pi > 3.5*'%'~~'/'~~pi > 4*'%')
      mtext(sub,side=3,line=.35,cex=.85)
    }
  }
  par(mar=c(0,0,0,0));plot.new()
  legend('center',legend=c('Include the 4% entry','Exclude the 4% entry'),
         lty=c(1,2),lwd=1.6,horiz=TRUE,bty='n',cex=.94,seg.len=3)
}
draw_files('R2_HRR_threshold_grid',10.5,10.2,draw_grid)
