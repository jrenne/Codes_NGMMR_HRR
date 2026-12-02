local_file<-tryCatch(sys.frame(1)$ofile,error=function(e)NULL)
if(is.null(local_file)) {
    arg<-grep('^--file=',commandArgs(),value=TRUE)[1]
    local_file<-gsub('~+~',' ',sub('^--file=','',arg),fixed=TRUE)
}
root<-normalizePath(dirname(local_file),mustWork=TRUE)
args<-commandArgs(trailingOnly=TRUE)
mode<-if(length(args))args[1]else'--all'
stopifnot(mode%in%c('--all','--figures','--validate','--prepare','--inference','--estimate','--bounds','--historical','--supplementary'))
for(d in c('validation','model/validation','model/results','model/rcpp_cache',
           'paper/results/Figures','paper/validation','paper/previews',
           'diagnostics/results','diagnostics/validation','diagnostics/figures','diagnostics/output/figures'))
    dir.create(file.path(root,d),recursive=TRUE,showWarnings=FALSE)
needed<-c('Rcpp','RcppEigen','haven','readxl','ragg')
missing<-needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing))stop('Install the documented dependencies first: ',paste(missing,collapse=', '))
run<-function(path,arguments=character()) {
    message('Replication: ',path)
    # Relative script paths avoid Rscript encoding spaces in --file.
    previous<-setwd(root)
    on.exit(setwd(previous))
    status<-system2(file.path(R.home('bin'),'Rscript'),c(shQuote(path),shQuote(arguments)))
    if(status!=0)stop('Replication step failed: ',path)
}
if(mode=='--prepare')run('model/code/prepare.R')
if(mode=='--estimate') {
    run('model/code/run.R');run('model/code/check_convergence.R')
    message('Run --inference next, then --figures, after reviewing the new local solution.')
}
if(mode=='--inference') {
    run('model/code/intervals.R','nominal');run('model/code/intervals.R','current')
    run('model/code/compare.R');run('paper/code/prepare_inputs.R')
    run('paper/code/consumption_checks.R');run('paper/code/update_diagnostics.R')
}
if(mode=='--bounds')run('diagnostics/lp_bounds/check_mixed_paths.R')
if(mode=='--historical')run('diagnostics/code/historical_inference.R')
if(mode=='--supplementary') {
    if(!requireNamespace('R.matlab',quietly=TRUE))stop('Install R.matlab for the optional saved-MAT comparison.')
    run('diagnostics/supplementary_fit/code/audit_fit.R',
        c(file.path(root,'data/HRR'),file.path(root,'diagnostics/supplementary_fit')))
}
if(mode%in%c('--all','--validate'))run('model/code/release_validate.R')
if(mode%in%c('--all','--figures')) {
    run('paper/code/validate_inputs.R')
    run('paper/code/paper_figures.R')
    run('paper/code/figure3.R')
    run('paper/code/physical_comparison.R')
    run('paper/code/full_width_tables.R')
    run('diagnostics/code/grid_figures.R')
    for(scenario in c('one_loss','free','fixed')) {
        name<-switch(scenario,one_loss='monthly_risk_adjustment_bounds_one_loss.pdf',
                    free='monthly_risk_adjustment_bounds_free_ten_year.pdf',fixed='monthly_risk_adjustment_bounds.pdf')
        run('diagnostics/code/monthly_bounds.R',c(file.path(root,'paper/results/Figures',name),scenario))
    }
    run('diagnostics/code/ratio_inference_figure.R')
    run('diagnostics/code/forward_identification.R')
    python<-Sys.which('python3')
    if(!nzchar(python))stop('Python 3 is needed for the elementary iid example.')
    status<-system2(python,shQuote(file.path(root,'diagnostics/code/iid_example.py')))
    if(status!=0)stop('iid example failed')
    run('paper/code/check_artifacts.R')
}
writeLines(sub("[ \\t]+$","",capture.output(sessionInfo())),file.path(root,'validation/sessionInfo.txt'))
message('Replication completed: ',mode)
