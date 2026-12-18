# Controlled independent references for the eight functional modules.
# Run from the repository root with R_LIBS_USER set to the existing R library.
root <- normalizePath(".", winslash="/", mustWork=TRUE)
for (module in c("go","kegg","reactome","mitocarta","interpro_pfam","string","complex","mtdna"))
  source(file.path(root,"r_scripts","lib",paste0(module,"_analysis.R")),local=TRUE)
results <- list()
values <- list()
current_module <- ""
check <- function(label, expression) {
  current_module <<- label
  error <- tryCatch({force(expression); NULL}, error=function(e)conditionMessage(e))
  results[[label]] <<- if(is.null(error)) "PASS" else paste("FAIL:",error)
}
expect <- function(actual, reference, label) {
  values[[length(values)+1L]] <<- data.frame(module=current_module,check=label,
    expected=paste(reference,collapse=";"),observed=paste(actual,collapse=";"))
  if (!isTRUE(all.equal(actual, reference, tolerance=1e-12, check.attributes=FALSE)))
    stop(label,": expected ",paste(reference,collapse=","),"; observed ",paste(actual,collapse=","))
}
descending <- function(values, label) {
  if (length(values)>1L && any(diff(as.numeric(values))>0))stop(label," is not descending")
}
hyper <- function(k, K, n, N) {
  sum(vapply(k:min(K,n),function(i)choose(K,i)*choose(N-K,n-i)/choose(N,n),numeric(1)))
}
check("GO", {
  ann <- data.frame(entity_id=c("g1","g1","g2","g3","g1","g3"),
    GO_ID=c("GO:1","GO:1","GO:1","GO:2","GO:2","GO:3"),
    GO_term=c("one","one","one","two","two","three"),ontology=c("BP","BP","BP","MF","MF","CC"),
    evidence_code=c("EXP","EXP","IEA","IDA","EXP","TAS"))
  expect(nrow(filter_evidence(ann,"experimental")),4,"experimental evidence filter")
  filtered <- deduplicate_annotations(ann)
  expect(nrow(filtered),5,"annotation duplicate")
  frequency <- go_frequency(filtered,3)
  descending(frequency$Protein_count,"GO frequency")
  expect(frequency$Protein_count[frequency$GO_ID=="GO:1"],2,"GO unique gene count")
  target <- c("g1","g2"); background <- c("g1","g2","g3","g4")
  enrichment <- go_enrichment(filtered,filtered,target,background)
  expected <- hyper(2,2,2,4)
  expect(enrichment$pvalue[enrichment$GO_ID=="GO:1"],expected,"GO hypergeometric")
  expect(enrichment$p.adjust[match(c("GO:1","GO:2","GO:3"),enrichment$GO_ID)],
    stats::p.adjust(enrichment$pvalue[match(c("GO:1","GO:2","GO:3"),enrichment$GO_ID)],"BH"),"GO BH family")
  if(!setequal(frequency$Ontology,c("BP","MF","CC")))stop("GO ontology distinction")
  for (ontology in c("BP","MF","CC")) {
    subset <- filtered[filtered$ontology==ontology,,drop=FALSE]
    per_ontology <- go_enrichment(subset,subset,target,background)
    expect(per_ontology$p.adjust,stats::p.adjust(per_ontology$pvalue,"BH"),
      paste("GO",ontology,"BH family"))
  }
})
check("KEGG", {
  links <- data.frame(pathway_id=c("hsa:2","hsa:1","hsa:1","hsa:1","hsa:2"),
    gene_id=c("g1","g1","g2","g2","g3"))
  pathways <- data.frame(pathway_id=c("hsa:1","hsa:2"),pathway_name=c("one","two"))
  frequency <- kegg_frequency(c("g1","g2"),links,pathways)
  descending(frequency$gene_count,"KEGG frequency")
  expect(frequency$gene_count[frequency$pathway_id=="hsa:1"],2,"KEGG unique genes")
  enrichment <- kegg_enrichment(c("g1","g2"),c("g1","g2","g3","g4"),links,pathways)
  reference <- c("hsa:1"=hyper(2,2,2,4),"hsa:2"=hyper(1,2,2,4))
  expect(enrichment$p_value[match(names(reference),enrichment$pathway_id)],unname(reference),"KEGG hypergeometric")
  expect(enrichment$p_adjust[match(names(reference),enrichment$pathway_id)],
    stats::p.adjust(unname(reference),"BH"),"KEGG BH alignment")
  if(any(diff(enrichment$p_adjust)<0))stop("KEGG adjusted p ordering")
  if(nrow(kegg_frequency(character(),links,pathways))!=0L)stop("KEGG empty target frequency")
  if(nrow(kegg_enrichment(character(),character(),links[0,],pathways))!=0L)
    stop("KEGG empty annotation enrichment")
})
check("Reactome", {
  membership <- data.frame(reactome_entity_key=c("UP:A","UP:A","UP:B","UP:C"),
    Reactome_ID=c("R-HSA-1","R-HSA-1","R-HSA-1","R-HSA-2"),
    Pathway=c("one","one","one","two"))
  target <- c("UP:A","UP:B"); background <- c(target,"UP:C","UP:D")
  frequency <- reactome_frequency(membership,target)
  descending(frequency$Protein_count,"Reactome frequency")
  expect(frequency$Protein_count[frequency$Reactome_ID=="R-HSA-1"],2,"Reactome unique entities")
  enrichment <- reactome_enrichment(membership,target,background,1)
  expect(enrichment$tested$p_value[enrichment$tested$Reactome_ID=="R-HSA-1"],
    hyper(2,2,2,4),"Reactome hypergeometric")
  if(!"R-HSA-2" %in% enrichment$excluded$Reactome_ID)stop("Reactome exclusion")
  hierarchy <- hierarchy_ancestry(data.frame(parent_pathway_id=c("R-HSA-1","R-HSA-2"),
    child_pathway_id=c("R-HSA-3","R-HSA-3")))
  if(hierarchy$top_level_ancestors[hierarchy$pathway_id=="R-HSA-3"]!="R-HSA-1;R-HSA-2")
    stop("Reactome multi-parent hierarchy")
})
check("MitoCarta", {
  membership <- data.frame(canonical_gene_key=c("g1","g2","g3","g4"),
    is_mitocarta=c(TRUE,TRUE,FALSE,FALSE))
  target <- c("g1","g2"); background <- c("g1","g2","g3","g4")
  coverage <- mitocarta_coverage(membership,target,background)
  expect(as.numeric(coverage$value[coverage$metric=="Target MitoCarta genes"]),2,"MitoCarta gene count")
  overall <- overall_mitocarta_enrichment(membership,target,background)
  expect(overall$p_value,stats::fisher.test(matrix(c(2,0,0,2),nrow=2),alternative="greater")$p.value,
    "MitoCarta Fisher")
  annotation <- data.frame(gene_symbol=c("g1","g1","g2","g3"),Subcompartment=c("Matrix","Matrix","Matrix","IMS"))
  mito <- data.frame(gene_symbol=c("g1","g2"))
  frequency <- annotation_frequency(annotation,mito,"Subcompartment")
  descending(frequency$Gene_count,"MitoCarta frequency")
  expect(frequency$Gene_count[frequency$Subcompartment=="Matrix"],2,"MitoCarta subcompartment count")
  wider <- data.frame(gene_symbol=c("g1","g2","g5","g6"))
  annotated <- rbind(annotation,data.frame(gene_symbol="g5",Subcompartment="IMS"))
  enriched <- annotation_enrichment(annotated,mito,wider,"Subcompartment",1)
  expect(enriched$tested$p_value[enriched$tested$Subcompartment=="Matrix"],
    hyper(2,2,2,4),"MitoCarta subcompartment hypergeometric")
  pathways <- data.frame(gene_symbol=c("g1","g2","g5"),MitoPathway=c("ATP","ATP","TCA"))
  path_enrichment <- annotation_enrichment(pathways,mito,wider,"MitoPathway",1)
  expect(path_enrichment$tested$p_value[path_enrichment$tested$MitoPathway=="ATP"],
    hyper(2,2,2,4),"MitoCarta pathway hypergeometric")
})
check("InterPro/Pfam", {
  membership <- data.frame(uniprot_accession=c("P1","P1","P2","P3"),
    feature=c("IPR1","IPR1","IPR1","IPR2"),name=c("one","one","one","two"),type="domain")
  frequency <- feature_frequency(membership,c("P1","P2"),"feature","name","type")
  descending(frequency$Protein_count,"InterPro frequency")
  expect(frequency$Protein_count[frequency$feature=="IPR1"],2,"InterPro unique protein count")
  enrichment <- feature_enrichment(membership,c("P1","P2"),c("P1","P2","P3","P4"),
    "feature","name","type",1)
  expect(enrichment$tested$p_value[enrichment$tested$feature=="IPR1"],
    stats::fisher.test(matrix(c(2,0,0,2),nrow=2),alternative="greater")$p.value,
    "InterPro Fisher")
  locations <- data.frame(uniprot_accession=c("P1","P1","P1"),feature=c("IPR1","IPR2","IPR1"),
    start=c(1,30,60),end=c(20,50,80),location_index=1:3,fragment_index=1,
    entry_type="domain")
  architecture <- architecture_table("P1",locations,"feature")
  if(architecture$Architecture!="IPR1 > IPR2 > IPR1" || !architecture$Has_repeated_feature)
    stop("InterPro architecture")
})
check("STRING", {
  if(!requireNamespace("igraph",quietly=TRUE))stop("NOT EXECUTED: igraph unavailable")
  nodes <- data.frame(string_protein_id=c("A","B","C","D"),
    preferred_name=c("A","B","C","D"),gene_symbol=c("A","B","C","D"),
    hop_level=0L,seed_support_count=0L)
  edges <- data.frame(protein_a=c("A","B","C","A"),protein_b=c("B","C","A","D"),
    combined_score=c(900,900,900,900),experiments=900,experiments_transferred=0)
  metrics <- string_node_metrics(nodes,edges)
  graph <- igraph::graph_from_data_frame(edges[,c("protein_a","protein_b")],directed=FALSE,
    vertices=data.frame(name=nodes$string_protein_id))
  expect(metrics$network_degree[match(igraph::V(graph)$name,metrics$string_protein_id)],
    as.integer(igraph::degree(graph)),"STRING degree")
  expect(sort(unique(metrics$component_size)),4,"STRING connected component")
})
check("Complex Portal", {
  complexes <- data.frame(complex_id="CPX-1",recommended_name="test",
    confidence_accession="ECO:0000353",confidence_name="manual",source="Complex Portal")
  expanded <- data.frame(complex_id=rep("CPX-1",3),uniprot_accession=c("P1","","P4"),
    participant_accession_raw=c("P1","[P2,P3]","P4"),
    participant_type=c("protein","protein_set","protein"),stoichiometry_raw=c("2","0","1"),
    stoichiometry_known=c("1","0","1"),occurrence_index=1:3)
  groups <- complex_groups(expanded,complexes,c("P1","P3"))
  if(!any(groups$option_count==2))stop("Complex alternative components")
  nonprotein <- data.frame(complex_id=character(),participant_type=character())
  nested <- data.frame(parent_complex_id="CPX-1",child_complex_id="CPX-child")
  direct <- data.frame(complex_id="CPX-1",stoichiometry_known=0)
  coverage <- complex_coverage(complexes,groups,c("P1","P3"),nonprotein,nested,direct)
  expect(coverage$covered_component_groups,2,"Complex covered groups")
  expect(coverage$protein_component_coverage,2/3,"Complex group coverage")
  if(!coverage$has_unknown_stoichiometry)stop("Complex unknown stoichiometry")
  if(!coverage$has_nested_complexes || coverage$nested_complex_count!=1L)
    stop("Complex nested composition flag")
  enriched <- complex_enrichment(coverage,c("P1","P3"),c("P1","P2","P3","P4","P5"),1)
  expect(enriched$all$p_value,stats::fisher.test(matrix(c(2,0,2,1),nrow=2,byrow=TRUE),
    alternative="greater")$p.value,"Complex Fisher enrichment")
})
check("mtDNA Evidence", {
  categories <- data.frame(category=c("C1","C2"),display_name=c("one","two"),
    evidence_class=c("direct","indirect"))
  membership <- data.frame(entity_key=c("g1","g1","g2","g3"),category=c("C1","C1","C1","C2"))
  frequency <- mtdna_frequency(categories,membership,c("g1","g2"),c("g1","g2","g3","g4"))
  descending(frequency$target_entity_count,"mtDNA category frequency")
  expect(frequency$target_entity_count[frequency$category=="C1"],2,"mtDNA unique entity count")
  enrichment <- mtdna_enrichment(categories,membership,c("g1","g2"),c("g1","g2","g3","g4"),1)
  expect(enrichment$all$p_value[enrichment$all$category=="C1"],
    stats::fisher.test(matrix(c(2,0,0,2),nrow=2,byrow=TRUE),alternative="greater")$p.value,
    "mtDNA Fisher")
  evidence <- data.frame(entity_key=c("g1","g1","g2","g2"),
    source=c("MitoCarta","Gene Ontology","Gene Ontology","NCBI mtDNA genome"),
    evidence_category=c("C1","C1","C2","C2"))
  sources <- mtdna_sources(evidence,c("g1","g2"))
  expect(sources$agreement$source_count[sources$agreement$entity_key=="g1"],2,"mtDNA provenance sources")
  if(any(diff(sources$frequency$target_entity_count)>0))stop("mtDNA source frequency order")
  empty_sources <- mtdna_sources(evidence,character())
  if(!is.data.frame(empty_sources$agreement) || nrow(empty_sources$agreement)!=0)
    stop("mtDNA empty agreement schema")
})
observed <- data.frame(module=names(results),status=unlist(results),stringsAsFactors=FALSE)
utils::write.csv(observed,file.path(root,"validation/scientific_core/functional_observed.csv"),row.names=FALSE)
utils::write.csv(do.call(rbind,values),file.path(root,"validation/scientific_core/functional_values.csv"),row.names=FALSE)
print(observed,row.names=FALSE)
if(any(startsWith(observed$status,"FAIL")))quit(status=1)
