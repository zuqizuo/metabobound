root<-'data'
for(mode in c('Pos','Neg')){
 load(file.path(root,'public',paste0('Spike',mode,'.RData')))
 spike<-get(paste0('Spike',mode));markers<-get(paste0(tolower(mode),'.markers'))
 out<-file.path(root,paste0('spike_',tolower(mode)));dir.create(out,showWarnings=FALSE)
 print(dim(spike$data));print(head(spike$annotation,2));print(table(spike$classes));print(markers)
 write.csv(spike$data,file.path(out,'matrix.csv'))
 write.csv(spike$annotation,file.path(out,'features.csv'))
 write.csv(data.frame(sample_id=rownames(spike$data),class=spike$classes),file.path(out,'metadata.csv'),row.names=FALSE)
 write.csv(markers,file.path(out,'markers.csv'),row.names=FALSE)
}
