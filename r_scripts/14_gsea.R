args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 7L) stop("Expected ranking, gene sets, output, minimum size, maximum size, weight, seed.")
if (!requireNamespace("fgsea", quietly=TRUE)) stop("fgsea is unavailable. Install it with BiocManager::install('fgsea').")
ranking <- read.csv(args[[1]], colClasses=c(gene_id="character"), check.names=FALSE)
sets <- read.csv(args[[2]], colClasses=c(set_id="character", gene_id="character"), check.names=FALSE)
min_size <- as.integer(args[[4]]); max_size <- as.integer(args[[5]])
weight <- as.numeric(args[[6]]); seed <- as.integer(args[[7]])
if (anyDuplicated(ranking$gene_id) || any(!is.finite(ranking$statistic))) stop("Ranking must contain unique genes and finite statistics.")
stats <- setNames(ranking$statistic, ranking$gene_id)
stats <- stats[order(-stats, names(stats))]
rows <- list()
for (collection in unique(sets$collection)) {
  part <- sets[sets$collection == collection, , drop=FALSE]
  pathways <- split(part$gene_id, part$set_id)
  pathways <- lapply(pathways, unique)
  eligible <- vapply(pathways, function(x) {
    n <- length(intersect(x, names(stats)))
    n >= min_size && n <= max_size
  }, logical(1))
  if (!any(eligible)) next
  set.seed(seed)
  result <- suppressWarnings(fgsea::fgseaMultilevel(
    pathways=pathways[eligible], stats=stats, minSize=min_size,
    maxSize=max_size, gseaParam=weight, scoreType="std", nproc=1))
  result <- as.data.frame(result)
  if (!nrow(result)) next
  result$collection <- collection
  result$leadingEdge <- vapply(result$leadingEdge, paste, collapse=";", FUN.VALUE=character(1))
  rows[[length(rows)+1L]] <- result
}
columns <- c("collection","pathway","pval","padj","log2err","ES","NES","size","leadingEdge")
output <- if (length(rows)) do.call(rbind, rows)[, columns, drop=FALSE] else
  as.data.frame(setNames(replicate(length(columns), character(), simplify=FALSE), columns))
write.csv(output, args[[3]], row.names=FALSE, na="")
writeLines(c(paste0("R=", as.character(getRversion())),
             paste0("fgsea=", as.character(packageVersion("fgsea"))),
             paste0("BiocParallel=", as.character(packageVersion("BiocParallel")))),
           paste0(args[[3]], ".versions"))
