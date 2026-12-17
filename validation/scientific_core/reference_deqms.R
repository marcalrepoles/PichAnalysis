# Independent design and direct official DEqMS calls for the selected method.
args <- commandArgs(trailingOnly=FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value=TRUE)[1])
root <- normalizePath(file.path(dirname(script), "..", ".."), winslash="/", mustWork=TRUE)
if (!requireNamespace("DEqMS",quietly=TRUE)) {
  cat("NOT RUN: install DEqMS from Bioconductor to execute this reference test.\n")
  quit(status=0)
}
source(file.path(root,"r_scripts/lib/differential_analysis.R"))
samples <- data.frame(sample_id=paste0("S",1:6),condition=rep(c("A","B"),each=3))
matrix <- t(vapply(1:60,function(i) {
  base <- 8+i/10
  c(base,base+0.2+i%%3/10,base+0.5,base+(i%%7-3)/2,
    base+(i%%7-3)/2+0.3,base+(i%%7-3)/2+0.6)
},numeric(6)))
rownames(matrix) <- paste0("F",1:nrow(matrix));colnames(matrix) <- samples$sample_id
counts <- rep(1:12,length.out=nrow(matrix))
features <- data.frame(feature_id=rownames(matrix),source_row=seq_len(nrow(matrix)),
  display_identifier=rownames(matrix),original_identifier=rownames(matrix))
imputation <- data.frame(feature_id=rownames(matrix),imputed_cells=rep(0L,nrow(matrix)))

# Reference uses separate group columns and an explicit contrast; the application
# uses an intercept and its A-minus-B coefficient.
ref_design <- model.matrix(~0+factor(samples$condition,levels=c("A","B")))
colnames(ref_design) <- c("A","B")
ref_fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(matrix,ref_design),
  limma::makeContrasts(A-B,levels=ref_design)))
ref_fit$count <- counts
official <- DEqMS::spectraCounteBayes(ref_fit,fit.method="loess")
app_fit <- da_fit(matrix,da_design(samples,"A","B"))
selected <- da_deqms_fit(app_fit,counts,"loess")
result <- da_results(matrix,features,samples,app_fit,"A","B","log2",.05,.5,
  imputation,"deqms",selected,"fdr")
reference_t <- if(is.matrix(official$sca.t))as.numeric(official$sca.t[,1]) else as.numeric(official$sca.t)
reference_p <- if(is.matrix(official$sca.p))as.numeric(official$sca.p[,1]) else as.numeric(official$sca.p)
reference_effect <- as.numeric(ref_fit$coefficients[,1])
reference_tested <- is.finite(reference_t) & is.finite(reference_p) & is.finite(reference_effect) &
  is.finite(ref_fit$df.residual) & ref_fit$df.residual>0
reference_fdr <- rep(NA_real_,nrow(matrix))
reference_fdr[reference_tested] <- p.adjust(reference_p[reference_tested],method="BH")
near <- function(actual,expected) {
  stopifnot(identical(is.na(actual),is.na(expected)))
  good <- !is.na(expected)
  stopifnot(all(abs(actual[good]-expected[good]) <= 1e-10+1e-8*abs(expected[good])))
}
near(result$effect,reference_effect)
near(result$moderated_t,reference_t)
near(result$P.Value,reference_p)
near(result$adj.P.Val,reference_fdr)
stopifnot(identical(as.logical(result$tested),as.logical(reference_tested)))
reference_significant <- reference_tested & reference_fdr<=.05 & abs(reference_effect)>=.5
reference_significant[is.na(reference_significant)] <- FALSE
stopifnot(identical(as.logical(result$combined_significant),as.logical(reference_significant)))
stopifnot(identical(as.integer(result$evidence_count),as.integer(counts)))
stopifnot(all(is.finite(result$limma_P.Value)))
cat("PASS: independent official DEqMS contrast, effects, t, p-values, BH-FDR, tested family and classification\n")
cat("DEqMS",as.character(packageVersion("DEqMS")),"limma",as.character(packageVersion("limma")),"\n")
