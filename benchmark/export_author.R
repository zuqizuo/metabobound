runtime<-if(dir.exists('.runtime'))'.runtime' else '../../work'
.libPaths(c(normalizePath(file.path(runtime,'Rlib')),.libPaths()))
library(igraph)
library(metapone)
root<-'data/author'
dir.create(root,recursive=TRUE,showWarnings=FALSE)
for(tag in c('covid','hippocampus','thalamus')){
 file<-switch(tag,covid='covid-data-human-meta-v3-d0.Rdata',hippocampus='mice_data_Hippocampus_3_16.rdata',thalamus='mice_data_Thalamus_3_16.rdata')
 e<-new.env();load(file.path(runtime,'vendor/BAUM/preprocessed_data',file),e)
 mat<-e$feature_matrix
 fm<-if(tag=='covid')e$feature_meta else e$feature_to_meta_sub_rec
 g<-if(tag=='covid')e$g else e$g_meta_sub_rec
 g<-upgrade_graph(g)
 out<-file.path(root,tag);dir.create(out,showWarnings=FALSE)
 offset<-if(tag=='covid')2 else 4
 write.csv(t(mat[,-seq_len(offset)]),file.path(out,'matrix.csv'))
 write.csv(data.frame(feature=rownames(mat),mz=mat[,1],rt=mat[,2],mode=ifelse(grepl('^pos',rownames(mat)),'pos','neg')),file.path(out,'features.csv'),row.names=FALSE)
 ij<-which(fm>0,arr.ind=TRUE)
 write.csv(data.frame(group=rownames(mat)[ij[,1]],metabolite=colnames(fm)[ij[,2]]),file.path(out,'candidates.csv'),row.names=FALSE)
 write.csv(as_data_frame(g,what='edges'),file.path(out,'network.csv'),row.names=FALSE)
 samples<-colnames(mat)[-seq_len(offset)]
 if(tag=='covid'){
   md<-data.frame(sample_id=samples,condition=e$y)
 }else{
   md<-data.frame(sample_id=samples,condition=as.integer(grepl('_EA_',samples)),sex=ifelse(grepl('_F',samples),'F','M'))
 }
 write.csv(md,file.path(out,'metadata.csv'),row.names=FALSE)
 cat(tag,nrow(mat),length(samples),'metabolites',ncol(fm),'\n')
}
data(pa);data(hmdbCompMZ)
write.csv(pa,file.path(root,'metapone_pathways.csv'),row.names=FALSE)
# Full HMDB adduct database is not exported: the harmonized benchmark supplies
# explicit edges and does not need a 200MB derived mass table.
writeLines(capture.output(sessionInfo()),file.path(root,'R_session.txt'))
