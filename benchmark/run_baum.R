args<-commandArgs(trailingOnly=TRUE)
tag<-if(length(args))args[1] else 'covid'
niter<-if(length(args)>1)as.integer(args[2]) else 5000
seed<-if(length(args)>2)as.integer(args[3]) else 42
project<-normalizePath(getwd())
runtime<-normalizePath(if(dir.exists('.runtime'))'.runtime' else '../../work')
.libPaths(c(file.path(runtime,'Rlib'),.libPaths()))
suppressPackageStartupMessages(library(BAUM))
suppressPackageStartupMessages(library(igraph))
source('benchmark/baum_checkpoint.R')
validation<-readRDS('results/summary/checkpoint_validation_meta.rds')
stopifnot(identical(validation$helper_md5,unname(tools::md5sum('benchmark/baum_checkpoint.R'))),
 identical(validation$kernel,paste(deparse(body(BAUM::BAUM)),collapse='\n')),
 identical(validation$r_version,R.version.string))
sourcefile<-switch(tag,covid='covid-data-human-meta-v3-d0.Rdata',
 hippocampus='mice_data_Hippocampus_3_16.rdata',thalamus='mice_data_Thalamus_3_16.rdata')
load(file.path(runtime,'vendor/BAUM/preprocessed_data',sourcefile))
if(tag=='covid'){Q<-feature_meta/rowSums(feature_meta);r<-test_stats_dcorT}else{
 Q<-feature_to_meta_sub_rec/rowSums(feature_to_meta_sub_rec);g<-g_meta_sub_rec;r<-r_transformed
}
g<-upgrade_graph(g)
good<-is.finite(r)
Q<-Q[good,,drop=FALSE];r<-r[good]
stopifnot(all(is.finite(Q)),all(abs(rowSums(Q)-1)<1e-10),all(Q>=0),ncol(Q)==vcount(g))
out<-file.path('results','baselines','BAUM',tag,paste0('seed',seed,'_n',niter))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(file.exists(file.path(out,'run.csv')))stop('Completed result already exists; refusing overwrite')
write.csv(data.frame(feature=rownames(Q),native_statistic=r),file.path(out,'input_statistics.csv'),row.names=FALSE)
writeLines(c(paste('Started UTC:',format(Sys.time(),tz='UTC')),paste('Features:',nrow(Q),'metabolites:',ncol(Q)),
 'Official BAUM native author inputs; default transition kernel and hyperparameters; first half discarded.'),file.path(out,'started.txt'))
set.seed(seed);started<-proc.time()[3]
checkpoint_path<-file.path(runtime,'baum_checkpoints',tag,paste0('seed',seed,'_n',niter,'.rds'))
signature<-list(schema=1L,dataset=tag,seed=seed,niter=niter,
 source_md5=unname(tools::md5sum(file.path(runtime,'vendor/BAUM/preprocessed_data',sourcefile))),
 kernel=paste(deparse(body(BAUM::BAUM)),collapse='\n'),
 checkpoint_helper_md5=unname(tools::md5sum('benchmark/baum_checkpoint.R')),
 r_version=R.version.string,BAUM=as.character(packageVersion('BAUM')),
 igraph=as.character(packageVersion('igraph')),Matrix=as.character(packageVersion('Matrix')))
sampler<-checkpointed_baum(checkpoint_path,signature,interval=50L)
samples<-sampler(r,Q,g,num_samples=niter)
elapsed<-environment(sampler)$mb_elapsed()
saveRDS(samples$z,file.path(out,'z_samples.rds'))
saveRDS(samples[c('hyperpara','m_1','beta','eta_0','sigma_sq','sigma_sq_K','gamma_0','gamma_1','N_g')],file.path(out,'parameter_samples.rds'))
keep<-seq.int(floor(niter/2)+1,niter)
z<-samples$z[keep,,drop=FALSE]
pip<-colMeans(z)
fdr<-p2fdr(z)
write.csv(data.frame(metabolite=colnames(Q),pip=pip,bayes_fdr=fdr),file.path(out,'metabolites.csv'),row.names=FALSE)
trace<-data.frame(iteration=seq_len(niter),n_selected=rowSums(samples$z),eta0=samples$eta_0,sigma2=samples$sigma_sq)
write.csv(trace,file.path(out,'trace.csv'),row.names=FALSE)
lambda<-Reduce('+',samples$Lambda[keep])/length(keep)
ij<-which(Q>0,arr.ind=TRUE)
write.csv(data.frame(group=rownames(Q)[ij[,1]],metabolite=colnames(Q)[ij[,2]],
 posterior=as.matrix(lambda)[ij]),file.path(out,'matching.csv'),row.names=FALSE)
saveRDS(list(seed=seed,niter=niter,seconds=elapsed,source='official BAUM transition kernel with validated boundary checkpoint I/O',
 n_features=nrow(Q),n_metabolites=ncol(Q)),file.path(out,'run.rds'))
write.csv(data.frame(method='BAUM native full table',dataset=tag,niter=niter,seed=seed,seconds=elapsed,
 n_features=nrow(Q),n_metabolites=ncol(Q)),file.path(out,'run.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'session.txt'))
cat('\nFINISHED',tag,niter,'iterations',elapsed,'seconds\n')
