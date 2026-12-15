# Optional integration check; requires official packages in R_LIBS_USER/base library.
# Rscript spatial_benchmark/tests/R/validate_official_batching.R
suppressPackageStartupMessages({library(SPARK);library(nnSVG)})
set.seed(590)
coords <- as.matrix(expand.grid(x=seq(0,1,length.out=10),y=seq(0,1,length.out=10)))
e <- exp(2*coords[,1])
y <- matrix(rnbinom(20*100,mu=rep(4*e,each=20),size=5),20,100)
rownames(y) <- paste0('g',1:20)
x <- cbind(1,e/mean(e))
full <- sparkx(y,coords,X_in=x,numCores=1,verbose=FALSE)$res_mtest$combinedPval
pieces <- lapply(list(1:10,11:20),function(ix) {
  fit <- sparkx(rbind(y[ix,,drop=FALSE],guard=colSums(y)),coords,X_in=x,numCores=1,verbose=FALSE)
  fit$res_mtest$combinedPval[1:10]
})
stopifnot(max(abs(full-unlist(pieces)))<1e-10)
z <- log2(1+sweep(y,2,e/mean(e),'/'))
set.seed(82000);full <- nnSVG(z,spatial_coords=coords,n_threads=1)
pieces <- lapply(list(1:10,11:20),function(ix) {
  set.seed(82000);nnSVG(z[ix,,drop=FALSE],spatial_coords=coords,n_threads=1)
})
stopifnot(max(abs(full[,'LR_stat']-do.call(rbind,pieces)[,'LR_stat']))<1e-8)
cat('Official SPARK-X and nnSVG batching checks passed.\n')
