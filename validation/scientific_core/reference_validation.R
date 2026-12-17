# Controlled, independently calculated oracles for the four scientific modules.
args <- commandArgs(trailingOnly=FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value=TRUE)[1])
root <- normalizePath(file.path(dirname(script), "..", ".."), winslash="/", mustWork=TRUE)
source(file.path(root, "r_scripts/lib/presence_absence.R"))
source(file.path(root, "r_scripts/lib/proteomics_qc.R"))
source(file.path(root, "r_scripts/lib/differential_preparation.R"))
source(file.path(root, "r_scripts/lib/differential_analysis.R"))

eq <- function(actual, expected, absolute=1e-10, relative=1e-8) {
  actual <- as.vector(actual); expected <- as.vector(expected)
  stopifnot(length(actual)==length(expected), identical(is.na(actual), is.na(expected)))
  good <- !is.na(expected)
  stopifnot(all(abs(actual[good]-expected[good]) <= absolute+relative*abs(expected[good])))
}
cat("R", as.character(getRversion()), "\n")
for (pkg in c("limma", "MsCoreUtils", "imputeLCMD", "impute", "statmod"))
  cat(pkg, if (requireNamespace(pkg, quietly=TRUE)) as.character(packageVersion(pkg)) else "unavailable", "\n")

# Presence: hand-computed binary and reproducibility truth tables, including
# a group identifier which must remain one source row rather than be split.
input <- data.frame(ID=c("P1", "P2;P3", "P4", "P5"), A1=c(10,0,5,NA),
  A2=c(12,NA,6,NA), B1=c(20,8,NA,NA), B2=c(22,9,0,NA), check.names=FALSE)
map <- list(list(column="A1",condition="A"),list(column="A2",condition="A"),
  list(column="B1",condition="B"),list(column="B2",condition="B"))
presence <- analyze_presence(input,"ID",map,0,TRUE,"count",2,TRUE)
stopifnot(identical(as.character(presence$classification$classification),
  c("Shared","B-specific","A-specific","Not reproducibly detected")))
stopifnot(identical(as.logical(presence$identity$protein_group),c(FALSE,TRUE,FALSE,FALSE)))
stopifnot(identical(as.integer(presence$presence$A1),c(1L,0L,1L,0L)))
stopifnot(identical(as.integer(presence$presence$B2),c(1L,1L,0L,0L)))
stopifnot(identical(as.integer(presence_from_values(c(0,NA,1,2),1,TRUE)),c(0L,0L,0L,1L)))
stopifnot(identical(as.integer(presence_from_values(c(0,NA,1),0,FALSE)),c(1L,0L,1L)))
fraction <- analyze_presence(input,"ID",map,0,TRUE,"fraction",.5,TRUE)
stopifnot(nrow(fraction$detection)==8L)
third <- c(map,list(list(column="C1",condition="C")))
three <- analyze_presence(transform(input,C1=c(1,0,0,NA)),"ID",third,0,TRUE,"count",1,TRUE)
stopifnot(identical(as.character(three$classification$detection_pattern[1]),"A=1;B=1;C=1"))
cat("PASS Presence/Absence\n")

# QC: independent formulas; PCA is invariant to arbitrary component signs.
raw <- matrix(c(1,2,3,4, 2,4,6,8, 4,3,2,1, 0,NA,4,5),nrow=4,
  dimnames=list(paste0("F",1:4),paste0("S",1:4)))
samples <- data.frame(sample_id=colnames(raw),condition=c("A","A","B","B"),replicate=c("1","2","1","2"))
features <- data.frame(feature_id=rownames(raw),display_identifier=rownames(raw))
det <- qc_detect(raw,TRUE)
stopifnot(identical(as.integer(colSums(det)),c(4L,4L,4L,2L)))
q <- qc_pairwise(raw,det,samples)
eq(q$pearson[1,2],cor(raw[,1],raw[,2]),1e-12,0)
eq(q$spearman[1,3],cor(raw[,1],raw[,3],method="spearman"),1e-12,0)
eq(q$jaccard[1,4],2/4,1e-12,0)
cv <- qc_cv(raw,det,features,samples)
eq(cv$feature$cv_percent[cv$feature$feature_id=="F1" & cv$feature$condition=="A"],
   100*sd(c(1,2))/mean(c(1,2)),1e-12,0)
pca <- qc_pca(raw,features,samples)
complete <- raw[apply(raw,1,function(x)all(is.finite(x))),,drop=FALSE]
reference_pca <- prcomp(t(complete),center=TRUE,scale.=FALSE)
stopifnot(pca$summary$complete_case_features_used==3L)
eq(pca$variance$variance_explained,reference_pca$sdev^2/sum(reference_pca$sdev^2))
eq(as.vector(as.matrix(dist(as.matrix(pca$scores[,grep("^PC",names(pca$scores)),drop=FALSE])))),
   as.vector(as.matrix(dist(reference_pca$x))),1e-10,1e-8)
cat("PASS Proteomics QC\n")

# Preparation: manual eligibility and median shifts; compare stochastic methods
# to direct MsCoreUtils calls with the same seed and complete argument list.
prep_samples <- data.frame(sample_id=paste0("S",1:6),condition=rep(c("A","B"),each=3))
prep_features <- data.frame(feature_id=paste0("F",1:7),source_row=1:7,
  display_identifier=c("P1","P2;P3","P4","P5","P6","P7","P8"))
mat <- rbind(c(8,16,32,4,8,16),c(4,8,NA,16,32,NA),
  c(10,11,12,NA,NA,NA),c(NA,NA,NA,10,11,12),
  c(1,NA,NA,2,NA,NA),rep(NA_real_,6),c(0,2,4,8,16,32))
rownames(mat) <- prep_features$feature_id;colnames(mat) <- prep_samples$sample_id
observed <- dp_detect(mat,TRUE)
elig <- dp_eligibility(observed,prep_features,prep_samples,"A","B",2)
stopifnot(identical(as.logical(elig$eligibility$continuous_eligible),
  c(TRUE,TRUE,FALSE,FALSE,FALSE,FALSE,TRUE)))
stopifnot(identical(as.logical(elig$eligibility$qualitative_candidate),
  c(FALSE,FALSE,TRUE,TRUE,FALSE,FALSE,FALSE)))
stopifnot(identical(as.character(elig$eligibility$eligibility_reason),
  c("eligible","eligible","condition_B_absent","condition_A_absent",
    "insufficient_total_observations","all_missing","eligible")))
trans <- dp_transform(mat,observed,"log2_positive")
eq(trans[1,],log2(c(8,16,32,4,8,16)),1e-12,0)
stopifnot(is.na(trans[7,1]))
norm <- dp_normalize(trans,prep_samples,"median_center")
med <- apply(trans,2,function(x)median(x[is.finite(x)]))
shift <- median(med)-med
eq(norm$audit$applied_shift,shift,1e-12,0)
eq(norm$matrix[1,],trans[1,]+shift,1e-12,0)
none <- dp_impute(norm$matrix,elig$eligibility$continuous_eligible,prep_samples,"none",12345,
  list(q=.01,sigma=1,MARGIN=2,knn_k=3))
stopifnot(identical(rownames(none$prepared),c("F1","F2","F7")),anyNA(none$prepared))
if (all(vapply(c("MsCoreUtils","imputeLCMD","impute"),requireNamespace,logical(1),quietly=TRUE))) {
  wide <- matrix(log2(10:129),nrow=20,ncol=6)
  rownames(wide) <- paste0("W",1:20);colnames(wide) <- prep_samples$sample_id
  wide[1,3] <- NA;wide[2,6] <- NA;wide[3,1] <- NA
  opts <- list(q=.01,sigma=1,MARGIN=2,knn_k=3)
  for (method in c("MinProb","QRILC","KNN")) {
    set.seed(12345)
    direct <- switch(method,MinProb=MsCoreUtils::impute_matrix(wide,method="MinProb",q=.01,sigma=1,MARGIN=2L),
      QRILC=MsCoreUtils::impute_matrix(wide,method="QRILC",sigma=1,MARGIN=2L),
      KNN=MsCoreUtils::impute_matrix(wide,method="knn",MARGIN=1L,k=3L))
    actual <- dp_impute(wide,rep(TRUE,nrow(wide)),prep_samples,method,12345,opts)
    eq(as.vector(actual$prepared),as.vector(direct),1e-10,1e-8)
    stopifnot(identical(as.logical(is.finite(actual$prepared) & is.na(wide)),
                        as.logical(is.finite(direct) & is.na(wide))))
  }
  cat("PASS Differential Preparation imputation MinProb/QRILC/KNN\n")
} else cat("NOT RUN Differential Preparation imputation: required packages unavailable\n")
cat("PASS Differential Preparation deterministic rules\n")

# Independent limma design: two group indicators followed by explicit A-B
# contrast, rather than the application's intercept and +/-0.5 coefficient.
if (!requireNamespace("limma",quietly=TRUE)) {
  cat("NOT RUN Differential Analysis: limma unavailable\n")
} else {
  dm <- t(vapply(seq_len(30),function(i) {
    baseline <- 8+i/3
    c(baseline,baseline+1,baseline+2,baseline+(i%%6)-2,
      baseline+(i%%6)-1,baseline+(i%%6)+1)
  },numeric(6)))
  rownames(dm) <- paste0("D",1:30);colnames(dm) <- prep_samples$sample_id
  dm[1,] <- c(10,12,14,7,8,9)
  dm[2,] <- c(10,12,NA,7,8,9)
  dm[3,] <- c(5,NA,NA,5,NA,NA)
  dm[4,] <- c(9,10,11,9,10,11)
  direct_design <- model.matrix(~0+factor(prep_samples$condition,levels=c("A","B")))
  colnames(direct_design) <- c("A","B")
  direct_fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(dm,direct_design),
    limma::makeContrasts(A-B,levels=direct_design)),trend=FALSE,robust=FALSE)
  app_fit <- da_fit(dm,da_design(prep_samples,"A","B"),FALSE,FALSE)
  meta <- data.frame(feature_id=rownames(dm),source_row=seq_len(nrow(dm)),
    display_identifier=rownames(dm),original_identifier=rownames(dm))
  imp <- data.frame(feature_id=rownames(dm),imputed_cells=rep(0L,nrow(dm)))
  actual <- da_results(dm,meta,prep_samples,app_fit,"A","B","log2",.05,1,imp)
  coefficient <- as.vector(direct_fit$coefficients[,1])
  stat <- as.vector(direct_fit$t[,1]);p <- as.vector(direct_fit$p.value[,1])
  tested <- is.finite(coefficient) & is.finite(direct_fit$df.residual) &
    direct_fit$df.residual>0 & is.finite(stat) & is.finite(p)
  adjusted <- rep(NA_real_,length(p));adjusted[tested] <- p.adjust(p[tested],method="BH")
  eq(actual$effect,coefficient);eq(actual$moderated_t,stat)
  eq(actual$P.Value,p);eq(actual$adj.P.Val,adjusted)
  stopifnot(identical(as.logical(actual$tested),as.logical(tested)))
  significant <- tested & adjusted<=.05 & abs(coefficient)>=1
  significant[is.na(significant)] <- FALSE
  # Independent numerical-error bound at the maximum observed feature magnitude.
  ref_scale <- apply(dm,1,function(values) {
    finite <- abs(values[is.finite(values)])
    if(length(finite))max(finite) else 0
  })
  ref_zero <- is.finite(coefficient) & abs(coefficient)<=16*.Machine$double.eps*ref_scale
  expected_direction <- ifelse(!is.finite(coefficient),"not_available",
    ifelse(ref_zero,"no_difference",ifelse(coefficient>0,
      "higher_in_condition_A","higher_in_condition_B")))
  stopifnot(ref_zero[4], actual$effect[4]!=0, coefficient[4]==0)
  significant <- significant & expected_direction %in%
    c("higher_in_condition_A","higher_in_condition_B")
  expected_class <- ifelse(!tested,"Not tested",ifelse(significant & expected_direction=="higher_in_condition_A",
    "Significant — higher in A",ifelse(significant & expected_direction=="higher_in_condition_B",
      "Significant — higher in B","Not significant")))
  stopifnot(identical(as.character(actual$result_class),expected_class))
  stopifnot(identical(as.character(actual$effect_direction),expected_direction))
  stopifnot(actual$test_exclusion_reason[3] != "", !actual$tested[3])
  # Explicit classification boundary: equality passes; adjacent values do not.
  boundary <- da_results(dm,meta,prep_samples,app_fit,"A","B","log2",1,
    abs(actual$effect[1]),imp)
  stopifnot(boundary$effect_size_pass[1])
  above <- da_results(dm,meta,prep_samples,app_fit,"A","B","log2",1,
    abs(actual$effect[1])+1e-6,imp)
  stopifnot(!above$effect_size_pass[1])
  q_boundary <- actual$adj.P.Val[1]
  at_fdr <- da_results(dm,meta,prep_samples,app_fit,"A","B","log2",q_boundary,0,imp)
  stopifnot(at_fdr$fdr_significant[1])
  if (q_boundary > 1e-6) {
    below_fdr <- da_results(dm,meta,prep_samples,app_fit,"A","B","log2",q_boundary-1e-6,0,imp)
    stopifnot(!below_fdr$fdr_significant[1])
  }
  cat("PASS Differential Analysis independent limma, BH, classes, exclusions, boundaries\n")
}
