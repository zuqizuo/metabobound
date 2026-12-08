# Preserve the ancillary slow-mixing diagnostics found at interim review.
make_extended_trace<-function(s,base) {
  n<-nrow(base)
  stopifnot(n==5000L,s$sid==n,nrow(s$para_samples$z)==n)
  p<-s$para_samples
  stopifnot(identical(as.numeric(base$n_selected),as.numeric(rowSums(p$z))),
    isTRUE(all.equal(base$eta0,p$eta_0,tolerance=1e-12)),
    isTRUE(all.equal(base$sigma2,p$sigma_sq,tolerance=1e-12)))
  base$gamma0<-p$gamma_0
  base$native_logscore<-s$loglik_list
  base$mean_eta1<-rowMeans(p$eta_1)
  stopifnot(all(is.finite(as.matrix(base))))
  base
}

main<-function() {
  runtime<-normalizePath(if(dir.exists('.runtime'))'.runtime' else '../../work')
  .libPaths(c(file.path(runtime,'Rlib'),.libPaths()))
  for(tag in c('covid','hippocampus','thalamus'))for(seed in c(42,2026)) {
    folder<-file.path('results/baselines/BAUM',tag,paste0('seed',seed,'_n5000'))
    stopifnot(file.exists(file.path(folder,'run.csv')),file.exists(file.path(folder,'session.txt')))
    s<-readRDS(file.path(runtime,'baum_checkpoints',tag,paste0('seed',seed,'_n5000.rds')))
    trace<-make_extended_trace(s,read.csv(file.path(folder,'trace.csv')))
    write.csv(trace,file.path(folder,'extended_trace.csv'),row.names=FALSE)
    cat('Validated extended terminal trace:',tag,seed,'\n')
    rm(s,trace);gc()
  }
}
if(sys.nframe()==0L)main()
