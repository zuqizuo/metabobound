# Instrument official BAUM only at iteration boundaries. No transition changed.
checkpointed_baum <- function(path, signature, interval=50L, stop_after=NULL) {
  original<-BAUM::BAUM
  f<-original
  expr<-as.list(body(f))
  is_sampler<-function(x)is.call(x)&&identical(x[[1]],as.name('for'))&&identical(x[[2]],as.name('sid'))&&
    any(grepl('setTxtProgressBar',deparse(x),fixed=TRUE))
  hit<-which(vapply(expr,is_sampler,logical(1)))
  stopifnot(length(hit)==1L)
  loop<-expr[[hit]]
  stopifnot(identical(loop[[3]],quote(1:num_samples)))
  loop[[3]]<-quote(seq.int(mb_resume_sid+1L,num_samples))
  steps<-as.list(loop[[4]])
  steps[[length(steps)+1L]]<-quote({
    if(sid==1L || sid%%mb_interval==0L || sid==num_samples) {
      mb_save(list(sid=sid,current_para=current_para,para_samples=para_samples,
        loglik_list=loglik_list,rng_seed=get('.Random.seed',.GlobalEnv),rng_kind=RNGkind(),
        signature=mb_signature))
    }
    if(!is.null(mb_stop_after) && sid>=mb_stop_after)stop('METABOBOUND_TEST_INTERRUPT')
  })
  loop[[4]]<-as.call(steps)
  restore<-quote({
    mb_resume_sid<-0L
    mb_restored<-mb_load()
    if(!is.null(mb_restored)) {
      stopifnot(identical(mb_restored$signature,mb_signature),mb_restored$sid<=num_samples)
      current_para<-mb_restored$current_para
      para_samples<-mb_restored$para_samples
      loglik_list<-mb_restored$loglik_list
      mb_resume_sid<-mb_restored$sid
      do.call(RNGkind,as.list(mb_restored$rng_kind))
      assign('.Random.seed',mb_restored$rng_seed,envir=.GlobalEnv)
      setTxtProgressBar(pb,mb_resume_sid)
      cat('\nRESTORED CHECKPOINT iteration',mb_resume_sid,'\n')
    }
  })
  expr[[hit]]<-bquote({.(restore);if(mb_resume_sid<num_samples) {.(loop)}})
  body(f)<-as.call(expr)
  env<-new.env(parent=environment(original))
  env$mb_interval<-as.integer(interval);env$mb_stop_after<-stop_after;env$mb_signature<-signature
  env$mb_elapsed_base<-0
  env$mb_run_start<-proc.time()[3]
  env$mb_elapsed<-function()env$mb_elapsed_base+proc.time()[3]-env$mb_run_start
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  env$mb_load<-function(){
    for(p in c(path,paste0(path,'.previous'))) {
      if(file.exists(p)) {
        value<-tryCatch(readRDS(p),error=function(e)NULL)
        if(!is.null(value)) {
          env$mb_elapsed_base<-if(is.null(value$elapsed))0 else value$elapsed
          return(value)
        }
      }
    }
    NULL
  }
  env$mb_save<-function(value){
    value$elapsed<-env$mb_elapsed()
    tmp<-paste0(path,'.tmp')
    saveRDS(value,tmp,compress=TRUE)
    if(file.exists(path)) {
      stopifnot(file.copy(path,paste0(path,'.previous'),overwrite=TRUE))
      unlink(path)
    }
    stopifnot(file.rename(tmp,path))
    # Sidecar is informational; only validated RDS state is used for recovery.
    writeLines(c(paste0('iteration=',value$sid),paste0('updated_utc=',format(Sys.time(),tz='UTC',usetz=TRUE))),paste0(path,'.status'))
  }
  environment(f)<-env
  f
}
