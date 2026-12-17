set.seed(42)
for(d in list.dirs("inputs",recursive=FALSE)){
 y=t(as.matrix(read.csv(file.path(d,"counts.csv"),row.names=1)))
 z=as.matrix(read.csv(file.path(d,"coords.csv")))
 e=read.csv(file.path(d,"exposure.csv"))$exposure
 stopifnot(nrow(y)==length(e),all(e>0))
 path=file.path(d,"spark.csv")
 if(!file.exists(path)){
  sx=function(X) -log10(pmax(SPARK::sparkx(t(y),z,X_in=X,option="mixture",numCores=1,verbose=FALSE)$res_mtest$combinedPval,.Machine$double.xmin))
  v=data.frame(SPARK=sx(NULL),SPARKadj=sx(cbind(1,e/mean(e))))
  stopifnot(all(is.finite(as.matrix(v))))
  write.csv(v,path,row.names=FALSE)
 }
}
# Use official nnSVG 1.10.0, changing only system.time's optional pre-timing GC.
fit_gene_panel=nnSVG::nnSVG
env=new.env(parent=environment(fit_gene_panel))
env$system.time=function(expr,...)base::system.time(expr,gcFirst=FALSE,...)
environment(fit_gene_panel)=env
for(d in rev(list.dirs("inputs",recursive=FALSE))){
 path=file.path(d,"nn.csv")
 if(file.exists(path))next
 y=t(as.matrix(read.csv(file.path(d,"counts.csv"),row.names=1)))
 z=as.matrix(read.csv(file.path(d,"coords.csv")))
 e=read.csv(file.path(d,"exposure.csv"))$exposure
 set.seed(42)
 fit=fit_gene_panel(t(log2(1+y/(e/mean(e)))),spatial_coords=z,n_threads=1,n_neighbors=10,BPPARAM=BiocParallel::SerialParam())
 stopifnot(length(fit[,"LR_stat"])==ncol(y),all(is.finite(fit[,"LR_stat"])))
 write.csv(data.frame(nnSVG=fit[,"LR_stat"]),path,row.names=FALSE)
 print(d)
}
