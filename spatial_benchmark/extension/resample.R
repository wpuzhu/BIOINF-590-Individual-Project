# SRTsim 0.99.7 source directory; use its marginal fit & same-location rank generator.
root=commandArgs(TRUE)[1]
source(file.path(root,'R/SRTmodels.R'))
source(file.path(root,'R/SRTcount.R'))
for(i in 0:5){
 set.seed(3000+i)
 input=file.path("inputs",paste0("sim",i))
 y=as.matrix(read.csv(file.path(input,"counts.csv"),row.names=1))
 nm=paste0('G',seq_len(nrow(y)))
 rownames(y)=nm
 fit=t(apply(y,1,fit_nb_optim))
 stopifnot(all(is.finite(fit)),all(fit[,1:2]>0))
 print(table(fit[,4]))
 param=list(gene_sel1=setNames(seq_len(nrow(y)),nm),gene_sel2=integer(),marginal_param1=data.frame(pi=0,size=fit[,1],mu=fit[,2]))
 new=srtsim_count_single(param,realdata=y)
 stopifnot(identical(dim(y),dim(new)),all(is.finite(new)))
 write.csv(new,file.path(input,'resampled.csv'))
}
