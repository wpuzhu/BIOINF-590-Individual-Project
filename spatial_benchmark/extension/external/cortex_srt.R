# Rscript cortex_srt.R path/to/SRTsim/R ; requires extension's inputs/dlpfc_* panels
root=commandArgs(TRUE)[1]
source(file.path(root,"SRTmodels.R"))
source(file.path(root,"SRTcount.R"))
ds=sort(Sys.glob("inputs/dlpfc_*"))
stopifnot(length(ds)==6)
for(i in seq_along(ds)){
 d=ds[i]
 y=as.matrix(read.csv(file.path(d,"counts.csv"),row.names=1))
 nm=paste0("G",seq_len(nrow(y)))
 rownames(y)=nm
 stopifnot(all(dim(y)==c(256,500)),all(rowSums(y)>0))
 fit=t(apply(y,1,fit_nb_optim))
 stopifnot(all(is.finite(fit)),all(fit[,1:2]>0))
 stopifnot(all(fit[,4]==1))
 write.csv(fit,file.path(d,"nbfit.csv"))
 param=list(gene_sel1=setNames(seq_len(nrow(y)),nm),gene_sel2=integer(),
     marginal_param1=data.frame(pi=0,size=fit[,1],mu=fit[,2]))
 for(j in 1:10){
  set.seed(590000+100*i+j)
  new=srtsim_count_single(param,realdata=y)
  stopifnot(identical(dim(new),dim(y)),all(is.finite(new)),all(new>=0))
  write.csv(new,file.path(d,paste0("srt",j,".csv")))
 }
}
