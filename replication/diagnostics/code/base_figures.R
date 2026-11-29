# Monochrome scientific figures using base R graphics exclusively.
base_devices<-function(path,width,height,draw){
 for(ext in c('pdf','png')){
  if(ext=='pdf')pdf(paste0(path,'.pdf'),width=width,height=height,family='Times',pointsize=11)
  else ragg::agg_png(paste0(path,'.png'),width=width,height=height,units='in',res=180,pointsize=11)
  tryCatch(draw(),finally=dev.off())
 }
}
base_dates<-function(xlim, gap.axis=NA){
 yr<-as.integer(format(xlim,'%Y'));by<-if(diff(yr)>5)2 else 1
 ticks<-as.Date(paste0(seq(yr[1],yr[2]+1,by=by),'-01-01'))
 ticks<-ticks[ticks>=xlim[1]&ticks<=xlim[2]]
 axis.Date(1,at=ticks,format='%Y',tck=-.02,gap.axis=gap.axis)
}
base_band<-function(dates,pds,smp){
 good<-is.finite(pds)&is.finite(smp)
 if(sum(good)<2)return(invisible(NULL))
 groups<-split(which(good),cumsum(c(TRUE,diff(which(good))!=1)))
 for(g in groups)if(length(g)>1){
  # Draw each interval separately. This also handles crossings without
  # filling a spurious wedge between the pointwise minima and maxima.
  for(j in seq_len(length(g)-1)){
   ii<-g[j:(j+1)];polygon(c(dates[ii],rev(dates[ii])),100*c(pds[ii],rev(smp[ii])),
    col='grey90',border=NA)
  }
 }
}
plot_survey_fit_base<-function(out,z,surveys,models,labels,scores,hrr,suffix=''){
 z<-z[z$model%in%models,]
 dates<-sort(unique(as.Date(paste0(z$forecast_origin_month,'-01'))))
 ltys<-unname(c(single=2,double=1)[models]);stopifnot(!anyNA(ltys))
 for(kind in c('training','validation')){
  cuts<-if(kind=='training')c(1,3)else c(.5,3.5)
  draw<-function(){
   par(family='serif',cex=.93,las=1,mgp=c(2.5,.65,0),tck=-.02,
       oma=c(.3,.4,2.3,.3),lend='butt')
   layout(matrix(c(1,2,3,4,5,5),ncol=2,byrow=TRUE),heights=c(1,1,.26))
   par(cex=1)
   panel<-0
   for(k in cuts){
    hrr_tail<-hrr[hrr$tail==if(k<2)'low'else'high',]
    yall<-c(100*z$p_fit[z$cutoff_pct==k],100*surveys$p_pds[surveys$cutoff==k],100*surveys$p_smp[surveys$cutoff==k])
    shown_dates<-as.Date(paste0(z$forecast_origin_month[z$cutoff_pct==k],'-01'))
    yall<-c(yall,100*hrr_tail$probability[hrr_tail$date>=min(shown_dates)&hrr_tail$date<=max(shown_dates)])
    ymax<-max(yall,na.rm=TRUE)*1.18
    for(h in c('0y5y','5y5y')){
     panel<-panel+1;par(mar=c(2.6,4.4,2.6,1.1))
     d<-subset(surveys,horizon==h&cutoff==k);d$date<-as.Date(paste0(d$month,'-01'))
     x<-subset(z,horizon==h&cutoff_pct==k);x$date<-as.Date(paste0(x$forecast_origin_month,'-01'))
     available<-is.finite(d$p_pds)|is.finite(d$p_smp)
     xr<-range(c(x$date,d$date[available]));grid<-dates[dates>=xr[1]&dates<=xr[2]]
     j<-match(grid,d$date);pds<-d$p_pds[j];smp<-d$p_smp[j]
     plot(xr,c(0,ymax),type='n',axes=FALSE,xlab='',ylab='Probability (%)',ylim=c(-.025*ymax,ymax),xaxs='r',yaxs='i')
     base_band(grid,pds,smp)
     for(m in seq_along(models)){
      a<-x[x$model==models[m],];a<-a[order(a$date),]
      lines(a$date,100*a$p_fit,lty=ltys[m],lwd=1.5)
     }
     published<-hrr_tail[hrr_tail$horizon==h&hrr_tail$date>=xr[1]&hrr_tail$date<=xr[2],]
     published<-published[order(published$date),]
     lines(published$date,100*published$probability,lty=3,lwd=1.6)
     points(grid,100*pds,pch=1,cex=.65,lwd=.9)
     points(grid,100*smp,pch=2,cex=.65,lwd=.9)
     base_dates(xr);axis(2,at=pretty(c(0,ymax)),tck=-.02);box(bty='l')
     heading<-if(k<2)bquote(.(paste0('(',letters[panel],') '))*pi <= .(k)*'%'~' - '~.(if(h=='0y5y')'5 years'else'5y5y'))else
      bquote(.(paste0('(',letters[panel],') '))*pi > .(k)*'%'~' - '~.(if(h=='0y5y')'5 years'else'5y5y'))
     title(main=heading,font.main=1,cex.main=1.05,line=1)
     ss<-subset(scores,cutoff==k&horizon==h);rm<-ss$rmse[match(models,ss$model)]
     text(xr[1]+.02*diff(xr),ymax*.96,paste0('PDS RMSE: ',paste(sprintf('%.2f',rm),collapse=' / '),' pp'),adj=c(0,1),cex=.76)
    }
   }
   par(mar=c(0,0,0,0));plot.new();plot.window(xlim=c(0,1),ylim=c(0,1))
   legend(.5,.88,legend=c(labels,'HRR published: <0% / >4%'),lty=c(ltys,3),lwd=c(rep(1.5,length(models)),1.6),
    horiz=TRUE,bty='n',xjust=.5,yjust=1,cex=.85,seg.len=3)
   legend(.5,.36,legend=c('PDS','SMP','Range between PDS and SMP'),pch=c(1,2,22),
    pt.bg=c(NA,NA,'grey90'),col=c('black','black','grey90'),pt.cex=c(.8,.8,1.7),
    horiz=TRUE,bty='n',xjust=.5,yjust=.5,cex=.9)
   mtext(if(kind=='training')'Physical inflation probabilities: fitted thresholds'else'Physical inflation probabilities: diagnostic thresholds',
    outer=TRUE,side=3,line=.55,cex=1.12)
  }
  base_devices(file.path(out,'figures',paste0(kind,suffix)),10.5,7.1,draw)
 }
}
plot_hrr_thresholds_base<-function(out,comparison,models,labels,suffix=''){
 comparison<-comparison[comparison$model%in%models,]
 ltys<-unname(c(single=2,double=1)[models]);stopifnot(!anyNA(ltys))
 draw<-function(){
  par(family='serif',cex=1,las=1,mgp=c(2.5,.65,0),tck=-.02,
      oma=c(.3,.4,2.3,.3),lend='butt')
  layout(matrix(c(1,2,3,4,5,5),ncol=2,byrow=TRUE),heights=c(1,1,.18))
  par(cex=1);panel<-0
  for(t in c('low','high')){
   a<-comparison[comparison$tail==t,]
   ymax<-1.12*max(a$p_model,a$p_hrr)*100
   for(h in c('0y5y','5y5y')){
    panel<-panel+1;par(mar=c(2.6,4.4,2.6,1.1))
    a<-comparison[comparison$tail==t&comparison$horizon==h,]
    a$date<-as.Date(a$date);xr<-range(a$date)
    plot(xr,c(0,ymax),type='n',axes=FALSE,xlab='',ylab='Probability (%)',
         ylim=c(-.025*ymax,ymax),xaxs='r',yaxs='i')
    for(m in seq_along(models)){
     b<-a[a$model==models[m],];b<-b[order(b$date),]
     lines(b$date,100*b$p_model,lty=ltys[m],lwd=1.5)
    }
    b<-a[a$model==models[1],];b<-b[order(b$date),]
    lines(b$date,100*b$p_hrr,lty=3,lwd=1.6)
    base_dates(xr);axis(2,at=pretty(c(0,ymax)),tck=-.02);box(bty='l')
    heading<-if(t=='low')bquote(.(paste0('(',letters[panel],') '))*pi < 0*'%'~' - '~.(if(h=='0y5y')'5 years'else'5y5y'))else
     bquote(.(paste0('(',letters[panel],') '))*pi > 4*'%'~' - '~.(if(h=='0y5y')'5 years'else'5y5y'))
    title(main=heading,font.main=1,cex.main=1.05,line=1)
   }
  }
  par(mar=c(0,0,0,0));plot.new();plot.window(xlim=c(0,1),ylim=c(0,1))
  legend(.5,.65,legend=c(labels,'HRR published'),lty=c(ltys,3),lwd=c(rep(1.5,length(models)),1.6),
         horiz=TRUE,bty='n',xjust=.5,yjust=.5,cex=.9,seg.len=3)
  mtext('Physical inflation probabilities at HRR thresholds',outer=TRUE,side=3,line=.55,cex=1.12)
 }
 base_devices(file.path(out,'figures',paste0('hrr_thresholds',suffix)),10.5,6.8,draw)
}
plot_hrr_survey_bounds_base<-function(out,diagnostic){
 draw<-function(){
  par(family='serif',las=1,mgp=c(2.5,.65,0),tck=-.02,
      oma=c(.3,.4,2.3,.3),lend='butt')
  layout(matrix(c(1,2,3,4,5,5),ncol=2,byrow=TRUE),heights=c(1,1,.26))
  par(cex=1);panel<-0
  for(t in c('low','high')){
   a<-diagnostic[diagnostic$tail==t,]
   ymax<-1.12*100*max(a$p_hrr,a$p_pds,a$p_smp,na.rm=TRUE)
   for(h in c('0y5y','5y5y')){
    panel<-panel+1;par(mar=c(2.6,4.4,3.4,1.1))
    a<-diagnostic[diagnostic$tail==t&diagnostic$horizon==h,]
    a$date<-as.Date(paste0(a$month,'-01'));a<-a[order(a$date),];xr<-range(a$date)
    plot(xr,c(0,ymax),type='n',axes=FALSE,xlab='',ylab='Probability (%)',
         ylim=c(-.025*ymax,ymax),xaxs='r',yaxs='i')
    base_band(a$date,a$p_pds,a$p_smp)
    lines(a$date,100*a$p_hrr,lty=3,lwd=1.6)
    points(a$date,100*a$p_pds,pch=1,cex=.65,lwd=.9)
    points(a$date,100*a$p_smp,pch=2,cex=.65,lwd=.9)
    base_dates(xr);axis(2,at=pretty(c(0,ymax)),tck=-.02);box(bty='l')
    title(main=paste0('(',letters[panel],') ',if(t=='low')'Deflation'else'High inflation',
                     ' - ',if(h=='0y5y')'5 years'else'5y5y'),font.main=1,cex.main=1.05,line=1.9)
    sub<-if(t=='low')expression(pi < 0*'%'~'(HRR);'~~pi <= 0.5*'%'~'(surveys)')else
     expression(pi > 4*'%'~'(HRR);'~~pi > 3.5*'%'~'(surveys)')
    mtext(sub,side=3,line=.45,cex=.85)
   }
  }
  par(mar=c(0,0,0,0));plot.new();plot.window(xlim=c(0,1),ylim=c(0,1))
  legend(.5,.85,legend='HRR published: narrower tail event',lty=3,lwd=1.6,
         bty='n',xjust=.5,yjust=1,cex=.9,seg.len=3)
  legend(.5,.3,legend=c('PDS','SMP','Range between PDS and SMP'),pch=c(1,2,22),
         pt.bg=c(NA,NA,'grey90'),col=c('black','black','grey90'),pt.cex=c(.8,.8,1.7),
         horiz=TRUE,bty='n',xjust=.5,yjust=.5,cex=.9)
  mtext('Published HRR probabilities and survey bounds',outer=TRUE,side=3,line=.55,cex=1.12)
 }
 base_devices(file.path(out,'figures/hrr_survey_bounds'),10.5,7.1,draw)
}
plot_overlap_base<-function(out,loss,models,labels){
 draw<-function(){
  par(family='serif',las=1,mgp=c(2.8,.65,0),tck=-.02,oma=c(.2,.2,2.2,.2))
  layout(matrix(c(1,2,3,3),ncol=2,byrow=TRUE),heights=c(1,.18))
  par(cex=1)
  for(h in c('5y','5y5y')){
   par(mar=c(2.8,4.7,2.1,1));x<-subset(loss,horizon==h);x$date<-as.Date(x$date);xr<-range(x$date)
   plot(xr,c(0,100),type='n',axes=FALSE,xlab='',ylab='Conditional probability (%)',ylim=c(0,100),xaxs='r',yaxs='i')
   abline(h=35.6,col='grey80',lwd=.6)
   for(j in seq_along(models)){a<-x[x$model==models[j],];a<-a[order(a$date),];lines(a$date,100*a$alpha,lty=c(2,1)[j],lwd=1.5)}
   axis(2,at=seq(0,100,25));base_dates(xr);box(bty='l')
   title(main=if(h=='5y')'(a) Years 1-5'else'(b) Years 6-10',font.main=1,cex.main=1.05)
  }
  par(mar=c(0,0,0,0));plot.new();plot.window(xlim=c(0,1),ylim=c(0,1))
  legend(.5,.6,labels,lty=c(2,1),lwd=1.5,horiz=TRUE,bty='n',xjust=.5,yjust=.5,cex=.95)
  mtext('Consumption losses conditional on inflation above 4%',outer=TRUE,side=3,line=.4,cex=1.1)
 }
 base_devices(file.path(out,'figures/conditional_overlap'),10.5,4.2,draw)
}
