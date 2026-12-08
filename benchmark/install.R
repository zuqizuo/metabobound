runtime<-'.runtime'
dir.create(file.path(runtime,'Rlib'),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(runtime,'Rlib_latest'),showWarnings=FALSE)
.libPaths(c(normalizePath(file.path(runtime,'Rlib')),.libPaths()))
options(repos=c(CRAN='https://cloud.r-project.org'),timeout=180)
needed<-c('igraph','mvtnorm','truncnorm','TruncatedNormal','fields','fdrtool','markdown','ggplot2','ggrepel','BiocManager')
missing<-needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing))install.packages(missing,lib=file.path(runtime,'Rlib'))
BiocManager::install(c('fgsea','BiocParallel'),lib=file.path(runtime,'Rlib'),ask=FALSE,update=FALSE)
install.packages(file.path(runtime,'vendor/BAUM'),repos=NULL,type='source',lib=file.path(runtime,'Rlib'))
install.packages(file.path(runtime,'vendor/metapone'),repos=NULL,type='source',lib=file.path(runtime,'Rlib'))
url<-if(.Platform$OS.type=='windows')'https://bioconductor.org/packages/3.24/bioc/bin/windows/contrib/4.6/metapone_1.20.0.zip' else 'https://bioconductor.org/packages/3.24/bioc/src/contrib/metapone_1.20.0.tar.gz'
install.packages(url,repos=NULL,type=if(.Platform$OS.type=='windows')'win.binary' else 'source',lib=file.path(runtime,'Rlib_latest'))
