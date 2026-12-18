args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) stop("Expected results CSV and output directory.")
if (!requireNamespace("ggplot2", quietly=TRUE)) stop("ggplot2 is required for GSEA summary plots.")
results <- read.csv(args[[1]], check.names=FALSE)
results <- results[is.finite(results$NES), , drop=FALSE]
if (!nrow(results)) stop("No tested gene sets are available for plotting.")
results <- results[order(results$NES), , drop=FALSE]
selected <- unique(rbind(utils::head(results, 15L), utils::tail(results, 15L)))
selected$label <- paste(selected$collection, substr(selected$set_name, 1L, 65L), sep=": ")
selected$label <- factor(selected$label, levels=unique(selected$label))
dir.create(args[[2]], recursive=TRUE, showWarnings=FALSE)
write.csv(results, file.path(args[[2]], "plot_data.csv"), row.names=FALSE)
bar <- ggplot2::ggplot(selected, ggplot2::aes(x=NES, y=label, fill=NES > 0)) +
  ggplot2::geom_col() + ggplot2::labs(x="Normalized enrichment score (NES)", y=NULL) +
  ggplot2::scale_fill_manual(values=c("#3066a0", "#b24736"), guide="none") +
  ggplot2::theme_minimal()
dot <- ggplot2::ggplot(selected, ggplot2::aes(x=NES, y=label, size=effective_size,
                                               color=-log10(pmax(fdr, 1e-300)))) +
  ggplot2::geom_point() + ggplot2::labs(x="NES", y=NULL, color="-log10(FDR)",
                                         size="Effective size") + ggplot2::theme_minimal()
for (kind in c("png", "pdf", "svg")) {
  ggplot2::ggsave(file.path(args[[2]], paste0("nes_bar.", kind)), bar, width=11,
                  height=max(5, nrow(selected) * .32))
  ggplot2::ggsave(file.path(args[[2]], paste0("dot_plot.", kind)), dot, width=11,
                  height=max(5, nrow(selected) * .32))
}
