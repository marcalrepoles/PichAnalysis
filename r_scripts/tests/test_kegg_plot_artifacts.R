args <- commandArgs(trailingOnly=FALSE)
scripts <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", args, value=TRUE))), ".."))
fixture <- tempfile("kegg-plot-")
dir.create(fixture)
run_fixture <- function() {
  on.exit(unlink(fixture, recursive=TRUE))
  write_fixture <- function(name, lines) {
    path <- file.path(fixture, name)
    writeLines(lines, path)
    path
  }
  header <- "source_row,original_id,ncbi_gene_id,uniprot_accession,gene_symbol"
  first <- "1,1,1,P00001,G1"
  target <- write_fixture("target.csv", c(header, first))
  background <- write_fixture("background.csv", c(header, first, "2,2,2,P00002,G2"))
  values <- c(catalog=background, "target-file"=target, "background-file"=background,
    output=file.path(fixture, "output"), project=fixture,
    pathways=write_fixture("pathways.tsv", c("pathway_id\tname", "hsa00010\tTest pathway")),
    genes=background,
    "ncbi-map"=write_fixture("ncbi.tsv", c("kegg_gene_id\tncbi_gene_id", "g1\t1", "g2\t2")),
    "uniprot-map"=write_fixture("uniprot.tsv", "kegg_gene_id\tuniprot_accession"),
    "gene-pathway"=write_fixture("links.tsv", c("gene_id\tpathway_id", "g1\thsa00010", "g2\thsa00010")),
    "pathway-gene"=background, "kgml-dir"=fixture, "mapping-policy"="unique-only",
    "fdr-cutoff"="0.05", "p-cutoff"="1", "min-count"="1", "top-n"="20", "run-id"="offline",
    "snapshot-id"="fixture", "snapshot-manifest"=write_fixture("manifest.json", "{}"),
    "snapshot-sha256"="fixture", "database-schema-version"="1", organism="Homo sapiens",
    "organism-code"="hsa", "tax-id"="9606", "target-name"="Subset", "background-name"="All",
    "allow-target-adjustment"="false")
  dir.create(file.path(values[["output"]], "graphs"), recursive=TRUE)
  writeLines("old artifact", file.path(values[["output"]], "graphs", "stale.pdf"))
  execute <- function(arguments) {
    result <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(file.path(scripts, "04_kegg_analysis.R")),
      as.vector(rbind(paste0("--", names(arguments)), shQuote(unname(arguments))))), stdout=TRUE, stderr=TRUE)
    if (!is.null(attr(result, "status"))) stop(paste(result, collapse="\n"))
    result
  }
  result <- execute(values)
  run <- file.path(values[["output"]], "runs", "offline")
  metadata <- jsonlite::read_json(file.path(run, "metadata.json"))
  if (metadata$completion_status != "Complete") stop(paste(result, collapse="\n"))
  stopifnot(!file.exists(file.path(run, "graphs", "stale.pdf")))
  prefix <- file.path(run, "graphs", "kegg_pathway_enrichment_dot")
  stopifnot(identical(readBin(paste0(prefix, ".pdf"), "raw", n=5), charToRaw("%PDF-")))
  stopifnot(identical(readBin(paste0(prefix, ".png"), "raw", n=8), as.raw(c(137,80,78,71,13,10,26,10))))
  enrichment <- read.csv(file.path(run, "enrichment", "kegg_pathway_all.csv"))
  stopifnot(enrichment$p_adjust == 1, enrichment$target_gene_count == 1)
  values[["run-id"]] <- "identical"
  values[["target-file"]] <- background
  result <- execute(values)
  run <- file.path(values[["output"]], "runs", "identical")
  metadata <- jsonlite::read_json(file.path(run, "metadata.json"))
  stopifnot(metadata$enrichment_status == "Not applicable", metadata$completion_status == "Complete")
  stopifnot(nrow(read.csv(file.path(run, "frequency", "kegg_pathway_frequency.csv"))) == 1)
  enrichment <- read.csv(file.path(run, "enrichment", "kegg_pathway_all.csv"))
  stopifnot(enrichment$p_value == 1, enrichment$p_adjust == 1, !enrichment$significant)
  stopifnot(metadata$enrichment_note == "Enrichment is not informative because the target and background are identical.")
  stopifnot(length(list.files(file.path(run, "graphs"), pattern="enrichment")) == 0)
}
run_fixture()
