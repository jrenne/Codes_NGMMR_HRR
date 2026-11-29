script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))
out<-normalizePath(file.path(dirname(normalizePath(script)),'..'))
root<-normalizePath(file.path(out,'../..'))
for(d in c('results','output/figures','overleaf_staging/HRR_comment/Figures'))dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
historical<-file.path(out,'inputs')
reference<-file.path(out,'../paper')
source(file.path(reference,'code/paper_style.R'))
ratio<-function(p,z0,a)1/(1+p*(a*z0^3/(a-3)-1))
boot<-as.data.frame(readxl::read_excel(file.path(out,'../data/HRR/Boot.xls'),col_names=c('z0','shape')))
stopifnot(nrow(boot)==300,all(boot$shape>3))
conditional<-unname(quantile(ratio(.356,boot$z0,boot$shape),c(.025,.975),type=5))
center<-ratio(.356,1.03,5.45)

# Check the 90% transformation against HRR's actual archived figure data.
published<-haven::read_dta(file.path(out,'../data/HRR/dataSEs.dta'))
published<-subset(published,date_ym>=612 & !is.na(Pareto_US_probb))
q<-published$Pareto_US_probb/center
old90<-unname(quantile(ratio(.356,boot$z0,boot$shape),c(.05,.95),type=5))
reproduction_error<-max(abs(published$Pareto_US_lo-q*old90[1]),abs(published$Pareto_US_hi-q*old90[2]))
stopifnot(reproduction_error<1e-12)

# Reuse the fully documented 49,999 country draws underlying Appendix F.
saved<-read.csv(file.path(historical,'bootstrap_intervals.csv'))
saved<-saved[saved$scheme=='country',]
robust<-c(saved$ratio_lo_unknown_endpoint,saved$ratio_hi_unknown_endpoint)

# Independently check that range using sufficient statistics and a fresh seed.
e<-read.csv(file.path(historical,'historical_episodes.csv'))
e<-subset(e,high & barro_coverage);countries<-unique(e$country)
stopifnot(nrow(e)==92,sum(e$joint)==25,length(countries)==16,sum(e$duration)==329,sum(e$duration[e$joint])==117)
stats<-sapply(countries,function(c) {
 z<-e[e$country==c,]
 c(duration=sum(z$duration),joint_duration=sum(z$duration[z$joint]),n_joint=sum(z$joint),sum_log_z=sum(z$log_z[z$joint]))
})
set.seed(20261129)
country_draws<-999999L
w<-rmultinom(country_draws,16,rep(1/16,16));totals<-stats%*%w
p<-totals['joint_duration',]/totals['duration',]
meanlog<-totals['sum_log_z',]/totals['n_joint',]
logmin<-min(e$log_z[e$joint])
at_endpoint<-function(logendpoint) {
 r<-pmax(0,1-3*pmax(0,meanlog-logendpoint))
 z<-r/((1-p)*r+p*exp(3*logendpoint));z[p==0]<-1;z
}
fresh<-c(quantile(at_endpoint(0),.025,na.rm=TRUE),quantile(at_endpoint(logmin),.975,na.rm=TRUE))
stopifnot(max(abs(fresh-robust))<.025)
source_range<-robust
robust<-unname(fresh)

z<-read.csv(file.path(reference,'inputs/ratios.csv'))
z<-subset(z,kind=='ratio'&horizon=='5y'&cutoff_pct==4&tail=='high'&method=='NW12'&pricing_measure=='real')
z<-z[order(z$month),];stopifnot(nrow(z)==166,all(z$lower_95<=z$ratio),all(z$upper_95>=z$ratio))
write.csv(z,file.path(out,'results/model_ratio_with_intervals.csv'),row.names=FALSE)
intervals<-data.frame(method=c('HRR saved Pareto draws, p fixed','Country bootstrap plus endpoint projection'),
 center=c(center,read.csv(file.path(historical,'historical_point_estimates.csv'))$ratio),
 lower=c(conditional[1],robust[1]),upper=c(conditional[2],robust[2]),draws=c(300,country_draws))
write.csv(intervals,file.path(out,'results/HRR_ratio_intervals.csv'),row.names=FALSE)
write.csv(data.frame(published_90_band_error=reproduction_error,country_range_independent_check_lower=fresh[1],
 country_range_independent_check_upper=fresh[2],source_country_lower=source_range[1],source_country_upper=source_range[2]),
 file.path(out,'validation/figure_calculation_checks.csv'),row.names=FALSE)
saveRDS(list(saved_draws=boot,conditional_ratios=ratio(.356,boot$z0,boot$shape),
 country_source=saved,independent_country_check=fresh,model=z),file.path(out,'results/figure_inputs.rds'))

nber<-read.csv(file.path(reference,'inputs/nber.csv'))
draw<-function() {
 layout(matrix(1:2,2,1),heights=c(3.5,1.1))
 paper_par(mar=c(2.3,3.7,.5,.5),mgp=c(2.1,.55,0))
 x<-as.numeric(as.Date(z$month));xr<-range(x);yr<-c(0,1)
 plot(xr,yr,type='n',axes=FALSE,xlab='',ylab=expression(P/Q^{(r)}),xaxs='i',yaxs='i')
 rect(xr[1],robust[1],xr[2],robust[2],col='#F3E9D6',border=NA)
 rect(xr[1],conditional[1],xr[2],conditional[2],col='#DADADA',border=NA)
 for(j in seq_len(nrow(nber)))rect(as.numeric(as.Date(nber$start[j])),0,as.numeric(as.Date(nber$end_exclusive[j])),1,col=adjustcolor('grey60',.17),border=NA)
 abline(h=seq(0,1,.2),col='white',lwd=.6)
 polygon(c(x,rev(x)),c(z$lower_95,rev(z$upper_95)),col='#C7DCEC',border=NA)
 lines(x,z$ratio,col='#215A80',lwd=1.6)
 abline(h=center,col='black',lty=2,lwd=1.4)
 abline(h=robust,col='#AC8A50',lty=3,lwd=.8)
 paper_dates(as.Date(xr,origin='1970-01-01'));axis(2,at=seq(0,1,.2),las=1);box(bty='l')
 par(mar=c(0,3.7,0,.5),xpd=NA);plot.new()
 legend(x=0,y=.96,xjust=0,yjust=1,bty='n',cex=.91,y.intersp=1.05,
   legend=c('Our 5y ratio, inflation >4%: pointwise 95% interval',
            sprintf('HRR 66.3%% (dashed): Pareto-only 95%% interval [%.1f%%, %.1f%%]',100*conditional[1],100*conditional[2]),
            sprintf('HRR: countries + endpoint sensitivity, 95%% range [%.1f%%, %.1f%%]',100*robust[1],100*robust[2])),
   fill=c('#C7DCEC','#DADADA','#F3E9D6'),border=NA)
}
dest<-file.path(reference,'results/Figures/Replies_R2_HRR_bootstrap_ratio.pdf')
paper_pdf(dest,7.3,4.6,11.5);draw();dev.off()
ragg::agg_png(file.path(out,'output/figures/HRR_ratio_inference_comparison.png'),width=1600,height=1010,res=180);draw();dev.off()
print(intervals);cat('Reproduced HRR published 90% bands, max error:',reproduction_error,'\n')
