# Match the serif, monochrome, open-axis graphics used in Figures 2 and 3.
paper_pdf <- function(path,width,height,pointsize=11.5) {
 pdf(path,width=width,height=height,family='Times',pointsize=pointsize,
     useDingbats=FALSE)
}
paper_par <- function(mar=c(2.1,3.3,1.6,.5),mgp=c(2.2,.55,0)) {
 par(family='serif',cex=1,cex.axis=.9,cex.lab=.95,cex.main=.95,
     font.main=1,las=1,mar=mar,mgp=mgp,tck=-.02,lend='butt')
}
paper_dates <- function(xlim) {
 yr <- as.integer(format(xlim,'%Y'))
 step <- if(diff(yr)>5)2 else 1
 ticks <- as.Date(paste0(seq(yr[1],yr[2]+1,by=step),'-01-01'))
 ticks <- ticks[ticks>=xlim[1]&ticks<=xlim[2]]
 axis.Date(1,at=ticks,format='%Y',tck=-.02)
}
paper_axes <- function(xlim,ylim) {
 paper_dates(xlim)
 axis(2,at=pretty(ylim,n=4),las=1,tck=-.02)
 box(bty='l')
}
paper_plot <- function(xlim,ylim,ylab,heading) {
 plot(xlim,ylim,type='n',axes=FALSE,xlab='',ylab=ylab)
 paper_axes(xlim,ylim)
 title(main=heading,font.main=1,cex.main=.95,line=.45)
}
inflation_heading <- function(index,cut,horizon,upper) {
 label <- paste0('(',letters[index],') ')
 horizon <- if(horizon=='0y5y')'5 years'else'5y5y'
 if(upper)bquote(.(label)*pi > .(cut)*'%'~' - '~.(horizon))
 else bquote(.(label)*pi <= .(cut)*'%'~' - '~.(horizon))
}
