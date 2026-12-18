args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3L) stop("Expected comparison CSV, output prefix and B orientation.")
if (!requireNamespace("ggplot2", quietly=TRUE)) stop("ggplot2 is required for GSEA comparison plots.")
data <- read.csv(args[[1]], check.names=FALSE)
data <- data[is.finite(data$NES_A) & is.finite(data$NES_B), , drop=FALSE]
if (!nrow(data)) stop("No comparable tested gene sets are available for NES plotting.")
data$NES_B_aligned <- if (args[[3]] == "reverse") -data$NES_B else data$NES_B
write.csv(data, paste0(args[[2]], ".csv"), row.names=FALSE)
plot <- ggplot2::ggplot(data, ggplot2::aes(x=NES_A, y=NES_B_aligned, color=comparison_class)) +
  ggplot2::geom_point() + ggplot2::geom_hline(yintercept=0, color="grey70") +
  ggplot2::geom_vline(xintercept=0, color="grey70") +
  ggplot2::labs(x="NES in A", y="NES in B (aligned orientation)",
                title="Descriptive GSEA comparison") + ggplot2::theme_minimal()
for (extension in c("png", "pdf", "svg"))
  ggplot2::ggsave(paste0(args[[2]], ".", extension), plot, width=8, height=6)
