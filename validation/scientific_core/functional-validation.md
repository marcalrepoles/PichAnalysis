# Functional-module scientific validation

## Reproduce

From the repository root, using the existing R 4.6 library:

```powershell
$env:R_LIBS_USER = 'C:/Users/Bruno/AppData/Local/R/win-library/4.6'
& 'C:\Program Files\R\R-4.6.0\bin\Rscript.exe' validation/scientific_core/reference_functional.R
```

The script writes `functional_observed.csv` and `functional_values.csv`. Its
reference values come from enumerating the hypergeometric probability with
binomial coefficients, from official `stats::fisher.test` and `stats::p.adjust`,
from direct counts of controlled membership sets, and from an independently
constructed `igraph` graph. It does not call a PichAnalysis function to compute
the expected result of that same function. Numerical comparisons use absolute
and relative tolerance `1e-12`; identities, counts, classes and ordering use
exact assertions.

## Results and scientific units

| Module | Controlled independent result | Statistical unit and family | Status |
| --- | --- | --- | --- |
| GO | BP/MF/CC distinction, evidence filter, duplicate annotation removal, 2 unique genes in GO:1, hypergeometric p = 1/6, BH per ontology | Unique annotated entity per term; ontology-specific tested terms | PASS |
| KEGG | Two unique genes in hsa:1, p = 1/6; second pathway p = 5/6; BH = 1/3 and 5/6; empty target and empty links | Unique KEGG gene per pathway; linked pathways in the selected background | PASS |
| Reactome | Two canonical entities in R-HSA-1, p = 1/6, multi-parent ancestry and below-overlap exclusion | Canonical Reactome entity per stable pathway ID; eligible pathways | PASS |
| MitoCarta | Two unique genes, Fisher p = 1/6; subcompartment and MitoPathway p = 1/6 | Canonical gene; eligible annotations within MitoCarta background | PASS |
| InterPro/Pfam | Repeated location counts once per protein, Fisher p = 1/6, ordered repeated-domain architecture | Canonical protein or isoform, kept distinct; eligible domain families | PASS |
| STRING | Triangle with a tail has degrees 3,2,2,1 and one four-node component, equal to independent `igraph` calls | STRING protein node and undirected interaction edge | PASS |
| Complex Portal | Two of three component groups covered, including the last alternative; group coverage = 2/3; Fisher p = 0.6 | Curated component group for coverage; unique member proteins for enrichment | PASS |
| mtDNA Evidence | Repeated evidence record counts once per entity; Fisher p = 1/6; two independent sources for g1; empty target schema | Gene-level evidence entity; eligible categories | PASS |

The exact expected and observed values for each numerical check are in
`functional_values.csv`. `functional_observed.csv` records the run status.
The eight existing R module suites passed. Focused Python tests for historical
provenance, cross-project functional comparison, derived-set handoff, KEGG and
Complex Portal passed after setting `R_LIBS_USER` for the R-backed test.

## Corrections supported by failing controlled cases

1. KEGG enrichment was sorted after `merge` using the pre-merge row indices.
   With pathway links in a different order from pathway metadata, adjusted
   p-values appeared in descending order. The merged result is now sorted by
   its own BH value, raw p-value and pathway ID. Empty target frequency and
   empty link enrichment now return typed empty tables.
2. Complex Portal's alternative component parser removed the opening bracket
   but left the closing bracket on the final accession. A target matching only
   that alternative was counted as uncovered. Both brackets are now removed.
3. mtDNA Evidence source-frequency bars followed a fixed source list rather
   than descending counts. Source rows now sort by count and source name;
   an empty target returns a typed empty agreement table.

## Cross-cutting checks and limits

- The controlled fixtures include duplicate annotations and domain locations,
  group alternatives, missing target annotations, empty sets, and pathway IDs
  presented out of order. Existing module suites additionally cover ambiguous
  and unmapped identifiers, isoforms, nested complexes, stoichiometry flags,
  STRING physical/functional networks, thresholds and one- and two-hop
  expansion. Those latter cases are software tests with specified fixtures;
  they are not independent biological reference comparisons.
- GO, KEGG, Reactome, MitoCarta, InterPro/Pfam, Complex Portal and mtDNA
  reference cases explicitly fix the target and background. BH is checked on
  the actual tested family, including GO's separate BP/MF/CC families and
  minimum-overlap exclusions where applicable.
- Frequency tables used for top-N plots are checked for nonincreasing counts.
  Equal counts are allowed and resolved by stable identifiers where provided.
  The current functional modules have top-N charts, but no paginated frequency
  charts; page-to-page ordering therefore was not executable.
- Historical snapshot and provenance checks use existing offline tests and
  cross-project fixtures. No full official database or public biological
  dataset was downloaded or run in this stage. Real-data scientific validation
  remains **NOT EXECUTED** for all eight modules.
- Frequency is descriptive membership, not abundance or activity. Enrichment
  is overrepresentation against the chosen universe, not a measure of pathway
  activation. STRING association and physical interactions remain separate;
  Complex Portal coverage does not establish intact complex abundance. The
  existing Complex Portal method records known and unknown stoichiometry, but
  its coverage denominator is component groups rather than molecular copy
  numbers; copy-weighted coverage was not validated or introduced.
