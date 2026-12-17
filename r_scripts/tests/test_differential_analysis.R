args <- commandArgs(trailingOnly=FALSE)
script <- sub("^--file=","",grep("^--file=",args,value=TRUE)[1])
source(file.path(dirname(dirname(normalizePath(script))),"lib","differential_analysis.R"))
direction_values <- matrix(rep(c(9,10,11,9,10,11),8),nrow=8,byrow=TRUE)
direction_effects <- c(0,3e-15,-3e-15,1e-5,-1e-5,NA,Inf,-Inf)
direction_fixture <- da_direction(direction_effects,direction_values)
stopifnot(identical(direction_fixture,c("no_difference","no_difference","no_difference",
  "higher_in_condition_A","higher_in_condition_B","not_available","not_available","not_available")))
for (factor in c(1e-12,1,1e12))
  stopifnot(identical(da_direction(direction_effects*factor,direction_values*factor),direction_fixture))
small_values <- matrix(rep(c(9,10,11,9,10,11)*1e-12,2),nrow=2,byrow=TRUE)
stopifnot(identical(da_direction(c(1e-13,-1e-13),small_values),
  c("higher_in_condition_A","higher_in_condition_B")))
cancel_values <- matrix(c(1e6,-1e6,1e6,-1e6),nrow=1)
stopifnot(da_direction(3e-9,cancel_values)=="no_difference",
  da_direction(1e-5,cancel_values)=="higher_in_condition_A")
stopifnot(requireNamespace("limma",quietly=TRUE),requireNamespace("statmod",quietly=TRUE))
samples <- data.frame(sample_id=sprintf("S%03d",1:6),condition=rep(c("A","B"),each=3))
design <- da_design(samples,"A","B")
stopifnot(qr(design)$rank==2L,identical(as.numeric(design[,2]),c(.5,.5,.5,-.5,-.5,-.5)))
stopifnot(!grepl("contrasts.fit",paste(deparse(body(da_fit)),collapse=" "),fixed=TRUE))
matrix <- t(vapply(1:25,function(i) {
  baseline <- 10+i
  c(baseline,baseline+1,baseline+3,baseline+(i%%5)-3,
    baseline+(i%%5)-1,baseline+(i%%5)+2)
},numeric(6)))
rownames(matrix) <- paste0("F",1:25);colnames(matrix) <- samples$sample_id
matrix[1,] <- c(10,12,14,7,8,9)
matrix[2,] <- c(10,12,NA,7,8,9)
matrix[3,] <- c(5,5,5,5,5,5)
matrix[4,] <- c(10,12,14,9,11,13)
matrix[5,] <- c(9,11,13,10,12,14)
features <- data.frame(feature_id=rownames(matrix),source_row=1:nrow(matrix),
  display_identifier=paste0("P",1:nrow(matrix)),original_identifier=paste0("P",1:nrow(matrix)))
imputation <- data.frame(feature_id=rownames(matrix),imputed_cells=rep(0L,nrow(matrix)))
fit <- da_fit(matrix,design,FALSE,FALSE)
results <- da_results(matrix,features,samples,fit,"A","B","log2",.05,0,imputation)
nominal <- da_results(matrix,features,samples,fit,"A","B","log2",.05,0,imputation,
  significance_metric="nominal_p")
stopifnot(identical(nominal$P.Value,results$P.Value),
  identical(nominal$adj.P.Val,results$adj.P.Val),
  identical(nominal$selected_significant,nominal$nominal_significant),
  all(nominal$combined_significant <= nominal$nominal_significant))
nominal_ranked <- da_rank(nominal,"nominal_p")
stopifnot(all(diff(nominal_ranked$P.Value[nominal_ranked$tested])>=0))
roundoff_fit <- fit
roundoff_fit$coefficients[4,"A_minus_B"] <- 3e-15
roundoff_fit$p.value[4,"A_minus_B"] <- 1e-10
roundoff_fit$t[4,"A_minus_B"] <- 5
roundoff <- da_results(matrix,features,samples,roundoff_fit,"A","B","log2",.05,0,imputation)
stopifnot(roundoff$effect[4]==3e-15,roundoff$P.Value[4]==1e-10,
  roundoff$fdr_significant[4],roundoff$effect_size_pass[4],
  roundoff$effect_direction[4]=="no_difference",!roundoff$combined_significant[4],
  roundoff$result_class[4]=="Not significant")
stopifnot(abs(results$effect[1]-4)<1e-10,abs(results$effect[2]-3)<1e-10)
stopifnot(results$df_residual[1]==4,results$df_residual[2]==3)
stopifnot(abs(results$log2FC[4]-1)<1e-10,abs(results$fold_change[4]-2)<1e-10,
  abs(results$percent_change[4]-100)<1e-9)
stopifnot(abs(results$log2FC[5]+1)<1e-10,abs(results$fold_change[5]-.5)<1e-10,
  abs(results$percent_change[5]+50)<1e-9)
stopifnot(results$effect_direction[1]=="higher_in_condition_A",
  results$effect_direction[5]=="higher_in_condition_B")
stopifnot(isTRUE(all.equal(results$adj.P.Val[results$tested],
  stats::p.adjust(results$P.Value[results$tested],method="BH"),tolerance=1e-14)))
critical <- stats::qt(.975,fit$df.total[1])
expected_low <- fit$coefficients[1,"A_minus_B"]-
  critical*fit$stdev.unscaled[1,"A_minus_B"]*sqrt(fit$s2.post[1])
stopifnot(abs(results$CI_95_low[1]-expected_low)<1e-10)
stopifnot(all(results$combined_significant==results$fdr_significant))
strict <- da_results(matrix,features,samples,fit,"A","B","log2",.05,10,imputation)
stopifnot(identical(results$adj.P.Val,strict$adj.P.Val),
  !any(strict$combined_significant & !strict$fdr_significant))
continuous <- da_results(matrix,features,samples,fit,"A","B","continuous",.05,0,imputation)
stopifnot(all(is.na(continuous$log2FC)),all(is.na(continuous$fold_change)),
  all(is.na(continuous$percent_change)),abs(continuous$difference_A_minus_B[1]-4)<1e-10)
ranked <- da_rank(results)
stopifnot(nrow(ranked)==nrow(matrix),all(diff(ranked$adj.P.Val[ranked$tested])>=0))
trend <- da_fit(matrix,design,TRUE,FALSE)
robust <- da_fit(matrix,design,FALSE,TRUE)
stopifnot(length(trend$p.value[,2])==nrow(matrix),length(robust$p.value[,2])==nrow(matrix))
# Untested features are retained, excluded from the BH family and assigned no adjusted p-value.
with_untested <- matrix
with_untested[3,] <- c(5,NA,NA,5,NA,NA)
fit_untested <- da_fit(with_untested,design,FALSE,FALSE)
results_untested <- da_results(with_untested,features,samples,fit_untested,
  "A","B","log2",.05,0,imputation)
stopifnot(!results_untested$tested[3],is.na(results_untested$adj.P.Val[3]),
  results_untested$result_class[3]=="Not tested",
  isTRUE(all.equal(results_untested$adj.P.Val[results_untested$tested],
    stats::p.adjust(results_untested$P.Value[results_untested$tested],method="BH"),tolerance=1e-14)))
all_one <- fit
all_one$p.value[,"A_minus_B"] <- 1
all_one$t[,"A_minus_B"] <- 0
one_results <- da_results(matrix,features,samples,all_one,"A","B","log2",.05,0,imputation)
stopifnot(all(one_results$adj.P.Val[one_results$tested]==1),!any(one_results$fdr_significant))
unestimable <- fit
unestimable$coefficients[,"A_minus_B"] <- NA_real_
unestimable$t[,"A_minus_B"] <- NA_real_
unestimable$p.value[,"A_minus_B"] <- NA_real_
stopifnot(inherits(try(da_results(matrix,features,samples,unestimable,
  "A","B","log2",.05,0,imputation),silent=TRUE),"try-error"))
cat("R Differential Statistics tests passed\n")
