script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE));out<-normalizePath(file.path(dirname(script),'..'))
workspace<-normalizePath(file.path(out,'../..'));inp<-file.path(out,'inputs')
raw<-file.path(out,'../model')
r<-readRDS(file.path(inp,'hamilton_reference.rds'));f<-readRDS(file.path(raw,'results/fit.rds'))
stopifnot(identical(r$fit$parameters,f$parameters),identical(r$filter$states,f$filter$states),
 identical(readRDS(file.path(inp,'panel.rds')),readRDS(file.path(raw,'inputs/panel_heteroscedastic.rds'))),
 identical(readRDS(file.path(inp,'JST_moments.rds')),readRDS(file.path(raw,'inputs/JST_moments.rds'))))
truth<-subset(read.csv(file.path(raw,'results/spot_fit.csv')),model=='nominal')
err<-numeric()
for(measure in c('real','nominal')) {
 a<-read.csv(file.path(inp,if(measure=='real')'fit.csv'else'fit_nominal.csv'));a<-subset(a,grepl('^market_',source))
 b<-truth[truth$measure==measure,];j<-match(paste(a$month,a$source,a$bin),paste(b$month,paste0('market_',b$horizon),b$bin))
 err[measure]<-max(abs(a$fitted-b$fitted[j]),abs(a$observed-b$observed[j]))
 stopifnot(all(is.finite(a$lower)),all(is.finite(a$upper)),all(a$lower<=a$fitted),all(a$upper>=a$fitted))
}
stopifnot(max(err)<1e-10)
mom<-r$fit$moments;targets<-readRDS(file.path(inp,'JST_moments.rds'))
stopifnot(abs(mom[1]-targets$annual_mean_log_growth)<1e-12,abs(mom[2]-targets$target_five_year_sd)<1e-12,
 abs(mom[3]-targets$annual_sd_log_growth)<1e-12)
write.csv(data.frame(real_bin_error=err['real'],nominal_bin_error=err['nominal'],
 parameters_unchanged=TRUE,filtered_states_unchanged=TRUE,JST_targets_exact=TRUE),file.path(out,'validation/input_checks.csv'),row.names=FALSE)
cat('Inputs match the retained nominal fit; real-bin intervals recalculated and valid; JST moments exact.\n')
