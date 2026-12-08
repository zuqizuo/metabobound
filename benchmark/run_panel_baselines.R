args<-commandArgs(trailingOnly=TRUE)
tag<-if(length(args))args[1] else 'standards_pos'
method<-if(length(args)>1)args[2] else 'BAUM'
niter<-if(length(args)>2)as.integer(args[3]) else 2000
seed<-if(length(args)>3)as.integer(args[4]) else 42
runtime<-normalizePath(if(dir.exists('.runtime'))'.runtime' else '../../work')
.libPaths(c(file.path(runtime,'Rlib'),.libPaths()))
if(length(args)>4 && args[5]=='latest') .libPaths(c(file.path(runtime,'Rlib_latest'),.libPaths()))
suppressPackageStartupMessages(library(igraph))
suppressPackageStartupMessages(library(BAUM))
suppressPackageStartupMessages(library(metapone))
folder<-if(tag %in% c('covid','hippocampus','thalamus'))file.path('data','author',tag) else file.path('data',tag)
stats<-read.csv(file.path(folder,'feature_statistics.csv'),check.names=FALSE)
edges<-read.csv(file.path(folder,'candidates.csv'),check.names=FALSE)
edges<-edges[edges$group %in% stats$feature,,drop=FALSE]
pathways<-read.csv('data/reference/pathways.csv',check.names=FALSE)
metabolites<-sort(unique(edges$metabolite))
Q<-matrix(0,nrow=nrow(stats),ncol=length(metabolites),dimnames=list(stats$feature,metabolites))
Q[cbind(match(edges$group,stats$feature),match(edges$metabolite,metabolites))]<-1
Q<-Q/rowSums(Q)
network<-read.csv('data/author/covid/network.csv',check.names=FALSE)
network<-network[network[,1]%in%metabolites & network[,2]%in%metabolites,1:2]
g<-graph_from_data_frame(network,directed=FALSE,vertices=data.frame(name=metabolites))
set.seed(seed);start<-proc.time()[3]
out<-file.path('results/baselines',method,tag,paste0('seed',seed,'_n',niter));dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(method=='metapone' && as.character(packageVersion('metapone'))!='1.3.3'){
 out<-file.path('results/baselines',paste0('metapone_',packageVersion('metapone')),tag,paste0('seed',seed,'_n',niter))
 dir.create(out,recursive=TRUE,showWarnings=FALSE)
}
if(method=='BAUM'){
 r<-qnorm(pmin(1-1e-10,pmax(1e-10,1-stats$p.value)))
 samples<-BAUM(r,Q,g,num_samples=niter)
 keep<-seq.int(floor(niter/2)+1,niter)
 z<-samples$z[keep,,drop=FALSE]
 write.csv(data.frame(metabolite=metabolites,pip=colMeans(z),bayes_fdr=p2fdr(z)),file.path(out,'metabolites.csv'),row.names=FALSE)
 trace<-data.frame(iteration=seq_len(niter),n_selected=rowSums(samples$z),eta0=samples$eta_0,sigma2=samples$sigma_sq)
 write.csv(trace,file.path(out,'trace.csv'),row.names=FALSE)
 lambda<-Reduce('+',samples$Lambda[keep])/length(keep)
 ij<-which(Q>0,arr.ind=TRUE)
 write.csv(data.frame(group=rownames(Q)[ij[,1]],metabolite=colnames(Q)[ij[,2]],posterior=as.matrix(lambda)[ij]),file.path(out,'matching.csv'),row.names=FALSE)
 saveRDS(samples$z,file.path(out,'z_samples.rds'))
}else if(method=='metapone'){
 # Shared-map adapter: replace only the native mass-matching for-loop.
 # All weighting, feature permutations, scoring and postprocessing below it
 # are the unmodified official metapone implementation.
 dat<-as.matrix(stats[,c('mz','rt','p.value','statistic')]);storage.mode(dat)<-'double'
 ii<-match(edges$group,stats$feature)
 graph_matched<-matrix(vector('list',nrow(edges)*7),nrow=nrow(edges),ncol=7)
 for(j in 1:4)graph_matched[,j]<-as.list(dat[ii,j])
 graph_matched[,5]<-as.list(edges$metabolite)
 graph_matched[,6]<-as.list(stats$mz[ii])
 graph_matched[,7]<-as.list(rep('provided_candidate_graph',nrow(edges)))
 f<-metapone::metapone
 expr<-as.list(body(f));hits<-which(vapply(expr,function(x)is.call(x)&&identical(x[[1]],as.name('for'))&&identical(x[[2]],as.name('n')),logical(1)))
 stopifnot(length(hits)==1)
 expr[[hits]]<-quote(matched<-graph_matched)
 body(f)<-as.call(expr)
 env<-new.env(parent=environment(metapone::metapone));env$graph_matched<-graph_matched;environment(f)<-env
 commonpa<-data.frame(database='shared_mfn',pathway.name=pathways$pathway,HMDB.ID=pathways$metabolite,KEGG.ID=pathways$metabolite,category='Metabolic')
 commonmass<-data.frame(HMDB_ID=metabolites,m.z=seq_along(metabolites),ion.type='M+H')
 BiocParallel::register(BiocParallel::SerialParam(RNGseed=seed))
 result<-f(dat=list(dat),type=list('pos'),pa=commonpa,hmdbCompMZ=commonmass,
     pos.adductlist='M+H',n.permu=niter,p.threshold=.05)
 write.csv(ptable(result),file.path(out,'pathways.csv'))
 saveRDS(result,file.path(out,'result.rds'))
 writeLines(c('Adapter replaces only official matcher with supplied candidate edges.',
  'Chemical m/z values are unaltered; third database identifier column uses shared KEGG IDs.',
  paste('Official source commit: a854cf41e0743894176d0f698bbe0979eb827565')),
  file.path(out,'adapter.txt'))
}
elapsed<-proc.time()[3]-start
write.csv(data.frame(method=method,dataset=tag,niter=niter,seed=seed,seconds=elapsed),file.path(out,'run.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'session.txt'))
cat('\nFINISHED',method,tag,niter,elapsed,'seconds\n')
