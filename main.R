# Replication entry point for the integrated inflation-disaster model.
local_file<-tryCatch(sys.frame(1)$ofile,error=function(e)NULL)
if(is.null(local_file)) {
    arg<-grep('^--file=',commandArgs(),value=TRUE)
    local_file<-if(length(arg))gsub('~+~',' ',sub('^--file=','',arg[1]),fixed=TRUE)else'main.R'
}
repo<-dirname(normalizePath(local_file,mustWork=TRUE))
status<-system2(file.path(R.home('bin'),'Rscript'),
               c(shQuote(file.path(repo,'replication/run.R')),shQuote(commandArgs(trailingOnly=TRUE))))
if(status!=0)stop('Replication did not complete; inspect the reported failing step.')
