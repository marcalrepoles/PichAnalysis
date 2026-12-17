# Runtime dependencies

This inventory reflects the source tree at the Prompt 18 hardening review. The
application never installs Python or R packages during an analysis.

## Python

`pyproject.toml` declares PySide6, pandas, openpyxl, xlrd, and platformdirs for
runtime. Pytest is development-only. Standard-library `urllib` provides the
database download clients; no additional Python HTTP package is required.

## R

An independently installed `Rscript` is required for scientific scripts, not
for opening the application or browsing persisted results. The release
preflight reports package name, required-by module, installation state, and
version without installing anything.

| Package | Required by |
| --- | --- |
| jsonlite, readr, openxlsx | Mapping and multiple scientific modules |
| httr2, DBI, RSQLite | Identifier mapping and cache |
| ggplot2 | Scientific plots |
| AnnotationDbi, GO.db | GO core |
| org.Hs.eg.db, org.Mm.eg.db | GO, conditional on the project organism |
| xml2 | KEGG KGML |
| igraph | STRING |
| limma | Differential Statistics |
| DEqMS | Opt-in peptide/PSM count adjusted Differential Statistics; not used as a fallback |
| MsCoreUtils | Opt-in Differential Preparation imputation |
| imputeLCMD | Opt-in MinProb/QRILC |
| impute | Opt-in KNN |
| statmod | Opt-in robust limma moderation |

## Differential method scope

Differential Statistics defaults to limma with BH adjusted p-values. The optional
nominal p-value criterion compares unadjusted p-values to the selected threshold;
it does not control the false discovery rate. The result still records BH values
for the tested family. A non-significant result is not evidence of biological
equivalence. Classification also requires the configured effect magnitude and a
computationally nonzero direction.

DEqMS is optional and uses the official R package's `spectraCounteBayes` with
the limma fit. It requires a frozen, feature-aligned, positive integer peptide
or PSM count used for quantification. The user must identify the count type and
confirm that the value is the minimum across the selected samples. Sequence
coverage is not accepted as a substitute. When the count or package is missing,
the analysis stops without switching methods. The run records both limma and
DEqMS statistics, package versions, count provenance, exclusions and the
selected significance criterion. The current model supports one explicit
contrast between two independent conditions; it does not model pairing, batches
or multiple factors. Imputed values enter the model without propagating
imputation uncertainty.

The independent DEqMS comparison script is
`validation/scientific_core/reference_deqms.R`. It requires the official DEqMS
package; its result must be reported as not run when that package is absent.

R base/recommended packages (`stats`, `utils`, `graphics`, `grDevices`) are not
separate installer downloads. The local R test suites have additional test
requirements but are not application runtime dependencies.

## Network and local data

Identifier mapping uses NCBI/UniProt-backed R helpers when configured to query
online. Database acquisition uses official GO, KEGG, Reactome, MitoCarta,
STRING, Complex Portal, and NCBI sources. Selective InterPro retrieval uses
the InterPro API. Scientific analyses with already installed local snapshots,
Cross-module Explorer, and Consolidated Reports use persisted local data. The
installer must not silently download scientific databases or R packages.

Database licensing and redistribution terms must be verified before bundling
third-party datasets; this document does not grant redistribution rights.
