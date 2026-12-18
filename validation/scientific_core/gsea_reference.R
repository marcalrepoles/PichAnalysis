args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3L) stop("Expected rank CSV, gene set CSV and output CSV.")
if (!requireNamespace("fgsea", quietly=TRUE)) stop("fgsea unavailable")
ranks <- read.csv(args[[1]], colClasses=c(gene_id="character"))
members <- read.csv(args[[2]], colClasses=c(gene_id="character", set_id="character"))
stat <- setNames(ranks$statistic, ranks$gene_id)
stat <- stat[order(-stat, names(stat))]
pathways <- split(members$gene_id, members$set_id)
set.seed(12345)
reference <- fgsea::fgseaMultilevel(pathways, stat, minSize=3L, maxSize=20L,
                                    gseaParam=1, scoreType="std", nproc=1)
reference <- as.data.frame(reference)
reference$leadingEdge <- vapply(reference$leadingEdge, paste, collapse=";", FUN.VALUE=character(1))
write.csv(reference, args[[3]], row.names=FALSE)
