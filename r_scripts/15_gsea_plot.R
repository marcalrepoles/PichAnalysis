args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5L) stop("Expected ranking CSV, gene sets CSV, collection, set ID, output prefix.")
if (!requireNamespace("fgsea", quietly=TRUE) || !requireNamespace("ggplot2", quietly=TRUE))
  stop("fgsea and ggplot2 are required for enrichment plots.")
ranks <- read.csv(args[[1]], colClasses=c(gene_id="character"))
sets <- read.csv(args[[2]], colClasses=c(gene_id="character", set_id="character"))
selection <- sets[sets$collection == args[[3]] & sets$set_id == args[[4]], , drop=FALSE]
if (!nrow(selection)) stop("Selected gene set is unavailable in this frozen run.")
stats <- setNames(ranks$statistic, ranks$gene_id)
stats <- stats[order(-stats, names(stats))]
curve <- fgsea::plotEnrichment(unique(selection$gene_id), stats) +
  ggplot2::labs(title=paste(args[[3]], args[[4]]), x="Rank", y="Enrichment score")
for (extension in c("png", "pdf", "svg"))
  ggplot2::ggsave(paste0(args[[5]], ".", extension), curve, width=8, height=5)
data <- ggplot2::ggplot_build(curve)$data[[1]]
write.csv(data, paste0(args[[5]], ".csv"), row.names=FALSE)
