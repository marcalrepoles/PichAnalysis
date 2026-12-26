args <- commandArgs(trailingOnly=FALSE)
root <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args, value=TRUE))))
source(file.path(root, "lib", "common.R"))
settings <- jsonlite::read_json(commandArgs(trailingOnly=TRUE)[[1]], simplifyVector=TRUE)
all <- readr::read_csv(settings$all, show_col_types=FALSE)
significant <- readr::read_csv(settings$significant, show_col_types=FALSE)
for (pair in list(c("target_gene_total","background_gene_total"),c("Target_size","Background_size"),
                  c("Target_MitoCarta_size","Background_MitoCarta_size"))) {
  if (nrow(all) && all(pair %in% names(all)) &&
      isTRUE(all(all[[pair[[1]]]] == all[[pair[[2]]]]))) {
    stop("The frozen target and background have the same size. No informative enrichment figure is available.")
  }
}
frame <- head(if (nrow(significant)) significant else all, settings$top_n)
if (!nrow(frame)) stop("No tested results are available to plot.")
frame$label <- frame[[settings$label]]
frame$fdr <- frame[[settings$fdr]]
frame$count <- frame[[settings$count]]
frame$ratio <- if (nzchar(settings$total)) frame$count / frame[[settings$total]] else frame$GeneRatio
frame <- frame[is.finite(frame$fdr) & is.finite(frame$ratio), , drop=FALSE]
if (!nrow(frame)) stop("No finite enrichment values are available to plot.")
title <- if (nrow(significant)) settings$title else paste0(settings$title, " — exploratory display without significance cutoff")
dot <- ggplot2::ggplot(frame, ggplot2::aes(ratio, stats::reorder(label, ratio), color=fdr, size=count)) +
  ggplot2::geom_point() + ggplot2::scale_color_continuous(limits=c(0,1), guide=ggplot2::guide_legend(order=1)) +
  ggplot2::labs(title=title, x="GeneRatio", y=settings$label_title, size="Target count", color="FDR (BH)") +
  ggplot2::theme_minimal()
plots <- list(enrichment_dot=dot)
if (isTRUE(settings$bar)) {
  frame$score <- -log10(pmax(frame$fdr, .Machine$double.xmin))
  plots$enrichment_bar <- ggplot2::ggplot(frame, ggplot2::aes(stats::reorder(label, score), score)) +
    ggplot2::geom_col(fill="#7C3AED") + ggplot2::coord_flip() +
    ggplot2::labs(title=title, x=settings$label_title, y="-log10(FDR)") + ggplot2::theme_minimal()
}
failures <- list()
for (name in names(plots)) for (format in c("png","pdf")) {
  destination <- file.path(settings$output, paste0(name,".",format))
  tryCatch(save_plot_artifact(destination, plots[[name]], width=10,height=7,dpi=160),
           error=function(error) {
             failures[[basename(destination)]] <<- conditionMessage(error)
             message(basename(destination), ": ", conditionMessage(error))
           })
}
write_json(list(failures=failures, package_versions=list(R=R.version.string,
  ggplot2=as.character(packageVersion("ggplot2")),
  S7=if (requireNamespace("S7",quietly=TRUE)) as.character(packageVersion("S7")) else NULL)),
  file.path(settings$output, "render_status.json"))
if (length(failures)) quit(status=1L)
