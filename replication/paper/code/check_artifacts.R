script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE))
out<-normalizePath(file.path(dirname(script),'..'))
root<-normalizePath(file.path(out,'..'))
expected<-list.files(file.path(root,'reference/manuscript/HRR_comment/Figures'),pattern='\\.pdf$')
got<-file.path(out,'results/Figures',expected)
stopifnot(length(expected)==23,all(file.exists(got)),all(file.info(got)$size>1000))
# The threshold audit uses the published labels and common strict cutoff separately.
d<-read.csv(file.path(root,'diagnostics/inputs/threshold_4_comparison.csv'))
counts<-do.call(rbind,lapply(c('US','EZ'),function(country) {
    z<-d[d$country==country,]
    one<-z[z$horizon=='5',];two<-z[z$horizon=='10',];forward<-z[z$horizon=='5y5y',]
    two<-two[match(one$date,two$date),];forward<-forward[match(one$date,forward$date),]
    stopifnot(nrow(one)==166,all(one$date==two$date),all(one$date==forward$date))
    published<-two$ge_pct-one$ge_pct-forward$gt_pct
    aligned<-two$gt_pct-one$gt_pct-forward$gt_pct
    data.frame(country=country,months=166,published=sum(published>1e-8),aligned=sum(aligned>1e-8),
               largest_published_pp=max(published),largest_aligned_pp=max(aligned))
}))
stopifnot(identical(counts$published,c(61L,2L)),identical(counts$aligned,c(16L,0L)))
write.csv(counts,file.path(out,'validation/threshold_counts.csv'),row.names=FALSE)
print(counts)
tables<-list.files(file.path(out,'results/Figures'),pattern='\\.tex$',full.names=TRUE)
for(f in tables)stopifnot(!any(grepl('\\begin{tabular}',readLines(f),fixed=TRUE)))
write.csv(data.frame(file=expected,bytes=file.info(got)$size),file.path(out,'validation/artifacts.csv'),row.names=FALSE)
message('All 23 figure PDFs referenced by the accompanying documents were regenerated.')
