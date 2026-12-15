# Official package adapters. Input counts are genes x spots; no Python surrogate.
args <- commandArgs(trailingOnly=TRUE)
input <- args[1]; output <- args[2]; method <- args[3]
seed <- as.integer(args[4]); threads <- as.integer(args[5])
set.seed(seed)
counts <- as.matrix(read.csv(file.path(input, "counts.csv"), row.names=1, check.names=FALSE))
coords <- as.matrix(read.csv(file.path(input, "coords.csv")))
exposure <- read.csv(file.path(input, "exposure.csv"))$exposure
stopifnot(ncol(counts)==nrow(coords), length(exposure)==ncol(counts), all(exposure>0), all(counts>=0), all(counts==floor(counts)))
keep <- rowSums(counts)>0
result <- data.frame(gene=rownames(counts), score=0, pvalue=1)
t0 <- proc.time()[3]
if (startsWith(method, "SPARK-X")) {
  covariates <- if (grepl("covariate", method)) cbind(1, exposure/mean(exposure)) else NULL
  option <- if (grepl("single", method)) "single" else "mixture"
  ix <- which(keep)
  # Gene tests are independent computations. Batching avoids densifying the
  # entire real-data matrix in SPARK-X's covariate implementation.
  chunks <- if (is.null(covariates)) list(ix) else split(ix, ceiling(seq_along(ix)/200))
  p <- numeric(length(ix)); offset <- 0L
  for (chunk in chunks) {
    values <- counts[chunk,,drop=FALSE]
    # Guard preserves the full set of positive-library spots in every batch.
    # SPARK-X computes tests gene by gene; the extra gene is discarded.
    if (length(chunks)>1) values <- rbind(values, .batch_guard=colSums(counts))
    fit <- SPARK::sparkx(count_in=values, locus_in=coords,
                        X_in=covariates, numCores=threads, option=option, verbose=FALSE)
    p[offset+seq_along(chunk)] <- fit$res_mtest$combinedPval[seq_along(chunk)]
    offset <- offset+length(chunk)
    cat("Completed SPARK-X genes:", offset, "\n"); flush.console()
    gc()
  }
  result$pvalue[keep] <- p
  result$score[keep] <- -log10(pmax(p, .Machine$double.xmin))
} else if (startsWith(method, "nnSVG")) {
  # Library-size factors normalized to mean 1; log2(1 + normalized counts).
  # Exposure may be a known simulation factor or full-library real-data total.
  logcounts <- log2(1 + sweep(counts[keep,,drop=FALSE], 2, exposure/mean(exposure), "/"))
  neighbors <- if (grepl("k20", method)) 20 else 10
  ix <- which(keep)
  chunks <- split(seq_along(ix), ceiling(seq_along(ix)/40))
  diagnostics <- list()
  for (chunk in chunks) {
    # Restore the seed so each batch uses the same spatial ordering. Tests
    # estimate each gene separately; package-adjusted p-values are not used.
    set.seed(seed)
    fit <- nnSVG::nnSVG(logcounts[chunk,,drop=FALSE], spatial_coords=coords,
                        n_threads=threads, n_neighbors=neighbors)
    diagnostics[[length(diagnostics)+1L]] <- data.frame(gene=rownames(counts)[ix[chunk]], fit, check.names=FALSE)
    result$pvalue[ix[chunk]] <- fit[, "pval"]
    result$score[ix[chunk]] <- fit[, "LR_stat"]
    cat("Completed nnSVG genes:", max(chunk), "\n"); flush.console()
    rm(fit);gc()
  }
  write.csv(do.call(rbind, diagnostics), paste0(output,".diagnostics.csv"),row.names=FALSE)
} else stop("Unknown method")
stopifnot(all(is.finite(result$pvalue)), all(result$pvalue>=0 & result$pvalue<=1), all(is.finite(result$score)))
write.csv(result, output, row.names=FALSE)
writeLines(as.character(proc.time()[3]-t0), paste0(output, ".seconds"))

writeLines(capture.output(sessionInfo()), paste0(output, ".sessionInfo.txt"))
