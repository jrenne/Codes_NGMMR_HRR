script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))
out<-normalizePath(file.path(dirname(script),'..'))
for(f in list.files(file.path(out,'results/Figures'),pattern='\\.tex$',full.names=TRUE)) {
    s<-paste(readLines(f,warn=FALSE),collapse='\n')
    repeat {
        loc<-regexpr('\\\\begin\\{tabular\\}\\{[^{}]+\\}',s)
        if(loc[1]<0)break
        b<-regmatches(s,loc)
        spec<-substr(b,nchar('\\begin{tabular}{')+1,nchar(b)-1)
        replacement<-paste0('\\begin{tabular*}{\\textwidth}{@{\\extracolsep{\\fill}}',spec,'@{}}')
        s<-paste0(substr(s,1,loc[1]-1),replacement,
                  substr(s,loc[1]+attr(loc,'match.length'),nchar(s)))
    }
    s<-paste(strsplit(s,'\\end{tabular}',fixed=TRUE)[[1]],collapse='\\end{tabular*}')
    s<-paste(strsplit(s,'\\begin{table}[ht]',fixed=TRUE)[[1]],collapse='\\begin{table}[htbp]')
    writeLines(s,f)
}
