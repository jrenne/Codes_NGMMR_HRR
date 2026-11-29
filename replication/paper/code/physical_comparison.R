script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))
out<-normalizePath(file.path(dirname(script),'..'));work<-normalizePath(file.path(out,'../..'))
dest<-file.path(out,'results/Figures')
source(file.path(out,'code/paper_style.R'))
cH<-1/(1+.356*(5.45*1.03^3/(5.45-3)-1))
rat<-read.csv(file.path(out,'inputs/ratios.csv'))
rat<-rat[rat$tail=='high'&rat$cutoff_pct==4&rat$pricing_measure=='real',]
old<-read.csv(file.path(out,'../diagnostics/inputs/threshold_4_comparison.csv'))
old<-old[old$country=='US',];old$horizon<-ifelse(old$horizon=='5','5y',ifelse(old$horizon=='10','10y',old$horizon))
idx<-match(paste(rat$month,rat$horizon),paste(old$date,old$horizon));stopifnot(!anyNA(idx))
rat$hrr_aligned<-old$gt_pct[idx]/100
rat$hrr_published<-ifelse(rat$horizon=='5y5y',old$gt_pct[idx],old$ge_pct[idx])/100
rat$hrr_q<-rat$hrr_aligned/cH
spot<-read.csv(file.path(out,'../model/inputs/spot_tail_observations.csv'))
spot<-spot[spot$measure=='real'&spot$tail=='high'&spot$cutoff_pct==4,]
idx<-match(paste(rat$month,rat$horizon),paste(spot$month,spot$horizon));ii<-which(!is.na(idx))
stopifnot(max(abs(rat$hrr_q[ii]-spot$observed[idx[ii]]))<1e-8)
rat$total_pp<-100*(rat$p-rat$hrr_aligned)
rat$adjustment_pp<-100*(rat$p-cH*rat$q)
rat$pricing_pp<-100*cH*(rat$q-rat$hrr_q)
stopifnot(max(abs(rat$total_pp-rat$adjustment_pp-rat$pricing_pp))<1e-12)
rat<-rat[order(rat$horizon,rat$month),]
write.csv(rat,file.path(out,'inputs/physical_HRR_comparison.csv'),row.names=FALSE)

nber<-read.csv(file.path(out,'inputs/nber.csv'))
makefig<-function(path,device='pdf') {
 if(device=='pdf')paper_pdf(path,6.8,7.1)else ragg::agg_png(path,width=1500,height=1550,res=180,pointsize=13)
 layout(rbind(1,2,3,4),heights=c(3,3,3,.8))
 for(j in 1:3) {
  h<-c('5y','10y','5y5y')[j];z<-rat[rat$horizon==h,];z<-z[order(z$month),]
  yr<-c(0,100*max(z$p_upper,z$hrr_aligned)*1.08)
  xx<-as.numeric(as.Date(z$month));paper_par(mar=c(2.1,3.6,1.6,.5))
  plot(range(xx),yr,type='n',axes=FALSE,xlab='',ylab='Probability P (%)',xaxs='i',yaxs='i')
  for(k in seq_len(nrow(nber)))rect(as.numeric(as.Date(nber$start[k])),0,
    as.numeric(as.Date(nber$end_exclusive[k])),yr[2],col='grey91',border=NA)
  abline(h=pretty(yr,n=4),col='grey92',lwd=.5)
  polygon(c(xx,rev(xx)),100*c(z$p_lower,rev(z$p_upper)),col='#D0DEE8',border=NA)
  lines(xx,100*z$hrr_aligned,col='grey45',lty=2,lwd=1.2)
  lines(xx,100*z$p,col='black',lwd=1.3)
  paper_dates(range(as.Date(z$month)));axis(2,at=pretty(yr,n=4));box(bty='l')
  title(main=paste0('(',letters[j],') ',c('Spot 5 years','Spot 10 years','5y5y')[j],': inflation > 4%'),
    line=.45,font.main=1,cex.main=.95)
 }
 par(mar=rep(0,4));plot.new()
 legend('center',legend=c('Integrated monthly model','HRR, cutoff aligned at 4%','Model 95%: parameters + filtering'),
  col=c('black','grey45','#D0DEE8'),lty=c(1,2,NA),pch=c(NA,NA,15),pt.cex=1.2,lwd=1.2,ncol=2,bty='n',cex=.83)
 dev.off()
}
makefig(file.path(dest,'PG_monthly_physical_HRR.pdf'))
makefig(file.path(out,'previews/physical_HRR_comparison.png'),'png')

rows<-list();i<-0
for(date in c('Average','2011-09-01','2021-02-01','2022-06-01','2024-10-01'))for(h in c('5y','10y','5y5y')) {
 z<-rat[rat$horizon==h,];if(date!='Average')z<-z[z$month==date,]
 i<-i+1;rows[[i]]<-data.frame(date=date,horizon=h,model_P=100*mean(z$p),HRR_P=100*mean(z$hrr_aligned),
  total_pp=mean(z$total_pp),adjustment_pp=mean(z$adjustment_pp),pricing_pp=mean(z$pricing_pp))
}
tab<-do.call(rbind,rows);write.csv(tab,file.path(out,'inputs/physical_decomposition_summary.csv'),row.names=FALSE)
tex<-c('\\begin{table}[ht]\\centering\\small',
 '\\caption{Physical high-inflation probabilities: a decomposition at a common 4\\% cutoff}\\label{tab:pg_physical_decomposition}',
 '\\begin{tabular}{llrrrrr}\\toprule',
 'Date & Horizon & Model P & HRR P & Difference & Adjustment & Pricing fit\\\\\\midrule')
for(i in seq_len(nrow(tab))) {
 z<-tab[i,];tex<-c(tex,sprintf('%s & %s & %.2f & %.2f & %+.2f & %+.2f & %+.2f\\\\',
  if(z$date=='Average')'2011--2024 mean'else substr(z$date,1,7),z$horizon,z$model_P,z$HRR_P,z$total_pp,z$adjustment_pp,z$pricing_pp))
 if(i%%3==0&&i<nrow(tab))tex<-c(tex,'\\addlinespace')
}
tex<-c(tex,'\\bottomrule\\end{tabular}',
 '\\par\\smallskip\\begin{minipage}{.98\\textwidth}\\footnotesize All entries are probability points. HRR spot tails exclude the fine-grid cell $(3.5\\%,4\\%]$; their strict 4\\% forward tail is unchanged. The columns satisfy $P^*-cQ^d=(P^*-cQ^*)+c(Q^*-Q^d)$ using unrounded values, with $c=.6625366$. The adjustment column uses our own real Q; the pricing-fit column uses HRR\\textquotesingle s option-derived spot Q or fitted forward Q. The latter comparison inherits the payment-measure qualifications in Section~\\ref{sec:hrr_payment_measures}. The identity is an accounting decomposition, not a controlled experiment on preferences or dynamics. No model is re-estimated.\\end{minipage}',
 '\\end{table}')
writeLines(tex,file.path(dest,'PG_monthly_physical_decomposition.tex'))
print(tab,digits=5)
