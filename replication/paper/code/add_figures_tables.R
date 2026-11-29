# Sourced after the established paper figures, sharing their style functions.
workspace<-normalizePath(file.path(out,'../..'))
raw<-file.path(out,'../model')
score<-read.csv(file.path(inp,'fit_comparison.csv'))
value<-function(object,measure,model='nominal')score$rmse_pp[score$object==object&score$measure==measure&score$model==model]
hr<-read.csv(file.path(inp,'fit_scores.csv'));hrv<-function(h)hr$rmse_pp[hr$source==paste0('market_',h)&hr$model=='HRR']
fw<-read.csv(file.path(inp,'forward_scores.csv'))
table<-c('\\begin{table}[ht]\\centering\\small',
 '\\caption{Distribution fit: unweighted RMSE in probability points}\\label{tab:pg_monthly_fit}',
 '\\begin{tabular}{lrr}\\toprule Distribution & Nominal-target model & HRR\\\\\\midrule',
 sprintf('Nominal spot 5 years (target) & %.2f & ---\\\\',value('spot_5y','nominal')),
 sprintf('Nominal spot 10 years (target) & %.2f & ---\\\\',value('spot_10y','nominal')),
 sprintf('Real spot 5 years (diagnostic) & %.2f & %.2f\\\\',value('spot_5y','real'),hrv('5y')),
 sprintf('Real spot 10 years (diagnostic) & %.2f & %.2f\\\\',value('spot_10y','real'),hrv('10y')),
 sprintf('Annual forwards, nominal (excluded) & %.2f & ---\\\\',value('annual_forward_heldout','nominal')),
 sprintf('Annual forwards, HRR adjustment (excluded) & %.2f & %.2f\\\\',value('annual_forward_heldout','HRR_adjusted'),fw$rmse_pp[fw$model=='hrr']),
 '\\bottomrule\\end{tabular}',
 '\\par\\smallskip\\begin{minipage}{.98\\textwidth}\\footnotesize Each RMSE uses eight bins and all 166 months. Annual forwards are the mean of marginal distributions for years 6--10, not the distribution of the five-year average. Dashes indicate that no corresponding saved HRR nominal fitted distribution is used. The real spot diagnostics use transformations of the same underlying option data, so they are not independent validation. HRR target the real spot and adjusted annual inputs. Our model targets nominal spots; both annual objects are excluded.\\end{minipage}','\\end{table}')
writeLines(table,file.path(dest,'PG_monthly_fit_table.tex'))

p<-ref$fit$parameters
rows<-c(sprintf('Gaussian level $\\mu_\\pi$ & %.5f & ---\\\\',p['mean']),
 sprintf('Gaussian persistence $\\rho$ & %.6f & ---\\\\',p['rho']),
 sprintf('Gaussian innovation SD $\\sigma_\\pi$ & %.6f & ---\\\\',p['sigma']))
for(key in c('rate','phi','eta','mu')) {
 label<-switch(key,rate='Mean intensity $\\bar\\lambda_s$',phi='Intensity persistence $\\phi_s$',eta='ARG scale $\\eta_s$',mu='Mean event amplitude $m_s$')
 rows<-c(rows,sprintf('%s & %.7g & %.7g\\\\',label,p[paste0(key,'_h')],p[paste0(key,'_l')]))
}
rows<-c(rows,sprintf('Loss allocation $\\omega$ & %.6f & ---\\\\',ref$fit$variance_share),
 sprintf('Risk aversion $\\gamma$ & %.6f & ---\\\\',p['gamma']),sprintf('Measurement scale $\\tau$ & %.7g & ---\\\\',ref$fit$tau),'\\midrule',
 sprintf('Derived consumption loading $\\beta_s$ & %.7g & %.7g\\\\',p['beta_h'],p['beta_l']),
 sprintf('Derived monthly Gaussian consumption SD & %.7g & ---\\\\',ref$fit$gaussian_monthly_sd),
 sprintf('Derived monthly consumption drift $g$ & %.7g & ---\\\\',ref$fit$drift_month))
writeLines(c('\\begin{table}[ht]\\centering\\small',
 '\\caption{Common parameters and quantities implied by historical moments}\\label{tab:pg_monthly_parameters}',
 '\\begin{tabular}{lrr}\\toprule Parameter & Gaussian / high type & Low type\\\\\\midrule',rows,'\\bottomrule\\end{tabular}',
 '\\par\\smallskip\\begin{minipage}{.98\\textwidth}\\footnotesize The 14 coordinates use nominal spot pricing targets and physical survey targets. Quantities below the rule are recovered from fixed JST moments. Inflation quantities are annualized log percentage points; intensities are monthly. Unit IES, $\\delta=.95^{1/60}$ and $\\theta_c=.01$ are fixed. The risk-aversion 12-lag HAC SD is .640, conditional on JST targets. The scale $\\tau$ is not a uniform bin SD.\\end{minipage}','\\end{table}'),file.path(dest,'PG_monthly_parameters_table.tex'))

# Apples-to-apples target comparison, with each row evaluated on the same data.
tab<-c('\\begin{table}[ht]\\centering\\small',
 '\\caption{Nominal versus real spot targets: common-data RMSE}\\label{tab:pg_target_comparison}',
 '\\begin{tabular}{lrr}\\toprule Evaluation object & Real-target estimate & Nominal-target estimate\\\\\\midrule')
for(z in list(c('spot_5y','nominal','Nominal spot 5 years'),c('spot_10y','nominal','Nominal spot 10 years'),
 c('spot_5y','real','Real spot 5 years'),c('spot_10y','real','Real spot 10 years'),
 c('annual_forward_heldout','nominal','Excluded nominal annual forwards'),c('annual_forward_heldout','HRR_adjusted','Excluded adjusted annual forwards')))
 tab<-c(tab,sprintf('%s & %.3f & %.3f\\\\',z[3],value(z[1],z[2],'current'),value(z[1],z[2])))
tab<-c(tab,'\\bottomrule\\end{tabular}',
 '\\par\\smallskip\\begin{minipage}{.98\\textwidth}\\footnotesize Probability points; eight bins and 166 months per object. Both estimates use the same 14-parameter joint mark family, JST moment targets, surveys, CPI information and relative source precisions. The covariance-reference rule is unchanged, but market reference probabilities follow the chosen target measure. Neither annual object is estimated. Real and nominal rows use their own payment-specific normalizers; adjusted annual rows use the operator in Equation~\\eqref{eq:pg_hrr_annual_measure}.\\end{minipage}','\\end{table}')
writeLines(tab,file.path(dest,'PG_monthly_targets_comparison_table.tex'))

comparison<-do.call(rbind,lapply(c('current','nominal'),function(m)subset(readRDS(file.path(raw,'results',paste0(m,'_uncertainty.rds')))$table,kind=='ratio'&method=='NW12')))
compare_targets<-function(side,cuts,name,measure='real') {
 begin(name,6.8,if(length(cuts)==3)7.8 else 5.6)
 np<-length(cuts)*2;layout(rbind(matrix(seq_len(np),ncol=2,byrow=TRUE),c(np+1,np+1)),heights=c(rep(3,length(cuts)),.85));counter<-0
 for(cut in cuts)for(h in c('5y','5y5y')) {
  counter<-counter+1;z<-subset(comparison,tail==side&horizon==h&cutoff_pct==cut&pricing_measure==measure&as.Date(month)>=start)
  reference<-if(side=='high')hrr_high else hrr_low
  yr<-c(0,max(z$upper,if(measure=='real')reference else 0)*1.06)
  frame(yr,paste0('(',letters[counter],') ',h,': inflation ',if(side=='high')'> 'else'<= ',cut,'%'),
   if(measure=='real')expression(P/Q^{(r)})else expression(P/Q^{(n)}))
  for(m in c('current','nominal')) {
   a<-subset(z,model==m);a<-a[order(a$month),];xx<-as.numeric(as.Date(a$month))
   polygon(c(xx,rev(xx)),c(a$lower,rev(a$upper)),col=if(m=='nominal')'#9DB6C250'else'#AAAAAA50',border=NA)
  }
  for(m in c('current','nominal')){a<-subset(z,model==m);a<-a[order(a$month),]
   lines(as.numeric(as.Date(a$month)),a$value,col=if(m=='nominal')'black'else'grey45',lty=if(m=='nominal')1 else 2,lwd=1.2)}
  if(measure=='real')abline(h=reference,col='grey45',lty=3,lwd=1)
 }
 if(measure=='real')legend_box(c('Retained: nominal spot targets','Earlier: real spot targets','95%: HAC parameters + filtering','HRR real scalar benchmark'),
  col=c('black','grey45','#9DB6C2','grey45'),lty=c(1,2,NA,3),pch=c(NA,NA,15,NA),lwd=1.2,ncol=2,cex=.81)
 else legend_box(c('Retained: nominal spot targets','Earlier: real spot targets','95%: HAC parameters + filtering'),
  col=c('black','grey45','#9DB6C2'),lty=c(1,2,NA),pch=c(NA,NA,15),lwd=1.2,ncol=2,cex=.81)
 dev.off()
}
for(side in c('high','low')) {
 compare_targets(side,if(side=='high')c(3,3.5,4)else c(1,.5,0),paste0('PG_monthly_targets_comparison_',side,'.pdf'))
 compare_targets(side,if(side=='high')c(4,5)else c(0,-1),paste0('PG_monthly_severe_',side,'.pdf'))
}
compare_targets('high',c(3.5,5),'PG_monthly_nominal_ratios.pdf','nominal')

# Nominal target distributions: retained estimate versus earlier real-target
# parameters and states, both evaluated under nominal payment measures.
nomfit<-read.csv(file.path(raw,'results/spot_fit.csv'));nomfit<-subset(nomfit,measure=='nominal')
fn<-read.csv(file.path(inp,'fit_nominal.csv'))
begin('PG_monthly_nominal_spot_comparison.pdf',6.8,8)
layout(rbind(matrix(1:8,ncol=2,byrow=TRUE),c(9,9)),heights=c(3,3,3,3,.75));counter<-0
for(date in dates)for(h in c('5y','10y')) {
 counter<-counter+1;z<-nomfit[nomfit$month==date&nomfit$horizon==h,]
 a<-z[z$model=='nominal',];b<-z[z$model=='current',];a<-a[order(a$bin),];b<-b[order(b$bin),]
 band<-fn[fn$month==date&fn$source==paste0('market_',h),];band<-band[order(band$bin),]
 yr<-c(0,100*max(a$observed,a$fitted,b$fitted,band$upper)*1.1)
 paper_par(mar=c(2.5,3.1,1.55,.5));plot(1:8,rep(0,8),type='n',ylim=yr,xlim=c(1,8),axes=FALSE,xlab='',ylab='Nominal probability (%)',yaxs='i')
 abline(h=pretty(yr,n=4),col='grey92',lwd=.5);axis(1,at=1:8,labels=binlabels,cex.axis=.64);axis(2,at=pretty(yr,n=4));box(bty='l')
 segments(1:8,100*band$lower,1:8,100*band$upper,col='#86A5B9')
 lines(1:8,100*b$fitted,col='grey50',lty=2,lwd=1.1);lines(1:8,100*a$fitted,lwd=1.2);points(1:8,100*a$observed,pch=1,cex=.65)
 title(main=paste0('(',letters[counter],') ',substr(date,1,7),' - ',h),line=.45,font.main=1,cex.main=.95)
}
legend_box(c('Nominal data','Nominal-target estimate','Real-target estimate'),col=c('black','black','grey50'),pch=c(1,NA,NA),lty=c(NA,1,2),lwd=1.2,ncol=3,cex=.79);dev.off()
cat('All nominal-reference figures and tables updated.\n')
