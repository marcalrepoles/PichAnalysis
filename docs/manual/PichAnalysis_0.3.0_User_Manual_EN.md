# PichAnalysis 0.3.0 User Manual

**Audience** Molecular biology and proteomics researchers using the desktop application.

**Version covered** Published release `v0.3.0`, source commit `d637432c329534069cf782a8c06337b9599be331`. Control names in bold match the English interface. A run is a saved execution with its own inputs, settings, and outputs. The examples in this manual are synthetic and were not executed as part of writing it.

## Contents

1. [Introduction](#1-introduction)
2. [Installation and first launch](#2-installation-and-first-launch)
3. [Understanding the interface](#3-understanding-the-interface)
4. [Creating and managing projects](#4-creating-and-managing-projects)
5. [Preparing and importing proteomics data](#5-preparing-and-importing-proteomics-data)
6. [Quality control and data preparation](#6-quality-control-and-data-preparation)
7. [Protein presence and absence](#7-protein-presence-and-absence)
8. [Differential abundance](#8-differential-abundance)
9. [Comparison of independent experiments](#9-comparison-of-independent-experiments)
10. [Functional annotation and enrichment](#10-functional-annotation-and-enrichment)
11. [Interactive biological exploration](#11-interactive-biological-exploration)
12. [Results, figures and reproducibility](#12-results-figures-and-reproducibility)
13. [Worked PICh example](#13-worked-pich-example)
14. [Troubleshooting and FAQ](#14-troubleshooting-and-faq)
15. [Scientific references and glossary](#15-scientific-references-and-glossary)

## 1. Introduction

PichAnalysis accepts protein-level tables from quantitative proteomics experiments. In proteomics of isolated chromatin segments (PICh), a probe captures a chosen genomic region and associated material for mass-spectrometry identification. The application starts after protein identification and quantification. It can help answer which proteins were reproducibly recovered, which changed in abundance, whether differences recur across experiments, and which known annotations, pathways, compartments, complexes or associations provide useful context. The original method is described by Déjardin and Kingston. [PICh paper](https://pubmed.ncbi.nlm.nih.gov/19135898/)

| Question | Workflow | Evidence produced |
| --- | --- | --- |
| What was recovered, and is the experiment technically coherent? | **Proteomics QC**, **Presence / absence** | Distributions, missingness, replicate agreement and detection classes |
| Which features differ in quantitative abundance? | **Differential Analysis** | An effect and a test for eligible features under one two-condition contrast |
| Which functions are represented or over-represented? | Functional modules and **Preranked GSEA** | Annotation counts, over-representation tests, or ranked-set enrichment |
| Where is a protein annotated and how may it relate to other entities? | Explorers | Database and experiment evidence with source identifiers and provenance |

PICh recovery depends on the assay, sample preparation, background binding and detectability. A recovered protein is a candidate association. Direct locus binding, changes in pathway activity and causality require independent evidence. This version does not perform peptide identification from raw spectra, automatically infer a paired or multi-factor model, or turn every database into an enrichment analysis.

## 2. Installation and first launch

### Windows x86-64

1. From the 0.3.0 release, download **PichAnalysis-0.3.0-Windows-x86_64-Setup.exe**. Compare its SHA-256 with the checksum supplied with the release, using PowerShell `Get-FileHash -Algorithm SHA256` on the downloaded file.
2. Run the installer. The default per-user location is `%LOCALAPPDATA%\Programs\PichAnalysis`. Select **Create a desktop shortcut** if desired. Open **PichAnalysis** from the Start Menu or the optional desktop shortcut.
3. For the portable build, download **PichAnalysis-0.3.0-Windows-x86_64-portable.zip**, verify the ZIP, extract it into a writable folder, and launch `PichAnalysis.exe`. Keep `_internal` alongside it. The ZIP is a standalone application folder. Projects, databases and user preferences still have their own locations.
4. The Windows binaries are unsigned, so Windows may show an unknown-publisher warning. Use the official release and follow your institution's software policy. The Windows release process verified startup, shortcuts and a controlled upgrade from 0.2.0 with disposable external data. [Release](https://github.com/marcalrepoles/PichAnalysis/releases/tag/v0.3.0) · [Windows installation](../installation-windows.md)

### macOS

1. Open the Apple menu and choose **About This Mac**. An Apple chip such as M1, M2 or a later M-series model uses `arm64`. An Intel processor uses `x86_64`.
2. Obtain `PichAnalysis-0.3.0-macOS-arm64.dmg` or `PichAnalysis-0.3.0-macOS-x86_64.dmg` for your processor, and verify its checksum against the release checksums. Open the DMG, drag **PichAnalysis.app** to **Applications**, eject the disk image, then launch the app from Applications.
3. The existing pipeline does not provide Developer ID signing or notarization. Gatekeeper may display a warning or block launch. Check the transfer and architecture, then consult your institution's IT policy about opening the verified application. This manual confirms the build configuration and installation instructions from the release source. Independent installation, Gatekeeper behavior and in-app R execution on physical Apple Silicon and Intel computers were not confirmed. [macOS installation](../installation-macos.md)

### R, local databases and upgrades

1. Python and Qt are bundled in the desktop distributions. Install a compatible R separately if you will run R-dependent analyses. Install R packages in the library visible to **Rscript** under your own login. You can open the app and inspect frozen results without R. In **Scripts / Logs**, click **Test R** and keep the reported executable/version and any error text.
2. For orientation, common packages include `readr`, `jsonlite`, `openxlsx` and `ggplot2`. Mapping adds HTTP/cache packages. GO needs `AnnotationDbi`, `GO.db` and the correct organism database. KEGG uses `xml2` for KGML, STRING uses `igraph`, differential statistics uses `limma` or `DEqMS`, and preranked GSEA uses `fgsea`. Imputation packages and `statmod` are conditional. A package being present in RStudio is insufficient if the app finds a different Rscript. The dependency inventory predates some modules, so use the selected script and actual readiness diagnostics for the module you intend to run. [R Project](https://www.r-project.org/) · [Runtime inventory](../runtime-dependencies.md)
3. Open **Database Manager**. Read the status, organism, version and source for the card you need. Use the card's download action explicitly and wait for a ready snapshot. Core pathway tables support testing, while separate PNG or structure components support diagrams. Install optional resources only when needed. Keep the snapshot IDs used in prior reports; verifying, updating or removing a shared database is a different operation from managing a project.
4. To upgrade, first close PichAnalysis. Use **Updates → Check for updates** or obtain the matching installer from the official release. The updater selects a stable release and an installer for your OS and architecture, and checks size and SHA-256. For a portable install, extract the new ZIP into its own folder. On Mac, replace the app in Applications after closing it. Keep projects, databases and results outside the installed application directory, and retain an independent project backup. [Update distribution](../update-distribution.md)

To install a missing R dependency, open the R console supplied with the R installation that PichAnalysis detects. At the R prompt, type `R.version.string` to confirm the version and `.libPaths()` to see where packages will be loaded. For a CRAN package, for example `readr`, use `install.packages("readr")`. For a Bioconductor package such as `limma`, install `BiocManager` from CRAN if it is missing, then use `BiocManager::install("limma")` and follow the prompts for your R version. Install only packages required for the intended workflows. Reopen PichAnalysis and verify the same R executable and the module's readiness. These commands go in R, not in the PichAnalysis script editor. [CRAN](https://cran.r-project.org/) · [Bioconductor installation](https://bioconductor.org/install/)

## 3. Understanding the interface

| Main navigation | What to do there |
| --- | --- |
| **Project** | Create, open, locate, copy, back up and review recent projects |
| **Data** | Import a file, inspect the preview, configure its columns, samples and metadata |
| **Analyses** | Use the analysis tabs, beginning with **Identification and Annotation** when a mapping catalog is needed. Module tabs separate configuration, results, figures and history where applicable. |
| **Database Manager** | Inspect and manage local shared resources |
| **Protein Explorer**, **Pathway Explorer**, **Network Explorer** | Browse evidence and experimental overlays |
| **Scientific Results** | Browse **Scientific Figures** and **Integrated Results** for the current project |
| **Reports** | Assemble a **Consolidated Report** from selected saved runs and artifacts |
| **Scripts / Logs** | Inspect R status, script versions and result/session messages |

Use **Appearance** to choose **Light**, **Dark** or **System**. Use **Configuration** or the module's preparation controls for a new run, and **History** or the module's historical selector for saved results. Availability depends on the active project and the relevant inputs. Read the status around the run button before troubleshooting a disabled action.

## 4. Creating and managing projects

1. In **Project**, click **New Project**, choose a parent folder and name the project. Use **Open Existing Project** to reopen the *project folder*, rather than an input file or the folder above it. A recent project can be opened by double-clicking its row.
2. Check **Active Project** for the project name, experiment, dataset, location and imported file. Search **Recent Projects** by name, dataset or location. Pin frequently used projects. **More Actions** contains the available operations for that row. Rename or move a project from its active context. Removing a recent entry removes only its reference. **Locate Moved Project…** updates the reference.
3. On **Data → Column configuration**, give the **Experiment** and **Dataset** meaningful names. An experiment identifies the laboratory comparison; a dataset identifies a specific imported measurement table. Keep sample names stable and label biological replicates explicitly. Independent experiments can occupy separate projects.
4. Use **Create Backup** through the project's row menu and **Restore Backup** on the Project page. Use **Check Project Integrity** to inspect missing internal files or invalid references. For transfers, preserve the complete directory structure. Shared database snapshots and a compatible R environment may need to be available separately.
5. To revisit results, select a persisted run in the module's history. To change data, parameters or the active script, execute a new run and retain its own run ID. Keep old inputs and their metadata when you reimport. Some pages also expose latest outputs as convenience files; use an explicitly identified historical run for citations and comparisons.

A project is recognized by `project.json` and its directory structure. Imported data and mapping, analysis outputs, logs and script provenance are stored within the project. Files such as `mapping/tables/protein_catalog.csv` and `logs/pichanalysis.log` are useful when those operations have been performed. Module subdirectories and filenames differ; prefer the module's open-folder action and run metadata over assuming every output follows one naming convention.

## 5. Preparing and importing proteomics data

A usable table has headers, one feature per row and a separate numeric column for each measured sample. A feature may be a protein or a protein group as reported by the search software. Preserve the original upstream output separately. Avoid merged cells, summary rows, mixed number formats, and duplicated header names. Use a spreadsheet or text export with a period as the decimal separator and do not insert explanatory text into intensity cells.

| Column role in **Column configuration** | What to enter or verify |
| --- | --- |
| **Identifier** | Choose one primary identifier. Supported types include **UniProt accession**, **Gene symbol**, **NCBI Gene ID / Entrez**, **Ensembl Gene ID**, **Ensembl Protein ID** and **RefSeq Protein**. Automatic detection is a suggestion; gene symbols can be ambiguous and taxon-dependent. |
| **Quantification** | Assign **Raw intensity**, **LFQ intensity**, **Spectral count** or **Other quantitative** to each relevant sample. Keep raw intensities, LFQ values and spectral counts in separate analysis selections. |
| **Proteomics evidence** | Use for peptide/PSM evidence columns, when present. A sample intensity, coverage percentage or summed peptide total is not a valid DEqMS count merely because it is numeric. |
| **Annotation**, **Ignore**, **Other** | Use **Annotation** for descriptive metadata as appropriate. Unused export columns can remain separate from quantification. |

### Import and review

1. In **Data**, click **Import XLSX, CSV, or TSV** and choose the file. For a workbook, select the intended worksheet if prompted. A MaxQuant tab-delimited `proteinGroups.txt` can be saved or copied as a TSV with unchanged headers and values when needed for the import dialog.
2. In **Table and columns**, compare the preview and detected columns with the source. Check that zeros, blanks, decimals and identifiers are represented as intended.
3. Open **Column configuration**. Use **Apply automatic suggestions** for a starting point or **Reuse previous dataset configuration** if there is a corresponding saved configuration. Check **Role**, **Primary**, **Identifier type**, **Condition**, **Replicate**, **Quantification type**, **Sample**, **Replicate type**, **Biological replicate**, **Value scale**, **Previously normalized**, **Zero policy**, and **Missing values**. Retain the **Stable sample ID** associated with the intended sample.
4. Use the *same* condition string for all replicates in a biological condition. Give independent biological specimens distinct replicate identities. Technical replicates of one specimen do not become independent biological observations by using different column names. For inference, use an appropriately consolidated table or select one defensible measurement per specimen. Unequal biological replicate counts are possible; check that the minimum observed requirement is meaningful for both groups.
5. Record whether numeric values are linear or already log2 transformed and whether normalization was applied upstream. A blank or a missing-value marker should remain missing. Treat zero as missing only if the source uses zero for nondetection or another documented missing-value convention. A genuine zero on a transformed scale may be informative.
6. Click **Save and validate configuration** and resolve reported issues. Under **Analyses → Identification and Annotation**, select **Organism**. For **Other...**, supply its scientific **Custom name** and **Taxonomy ID**. Click **Save organism**, then **Map and annotate proteins**. **Refresh online annotations** requests refreshed annotations; leave it unchecked to use the cache where possible. Review **Catalog** and **Row details**. Preserve unmapped and ambiguous rows for audit. If one source group contains several accessions, a group-level quantity cannot be assigned to every member as independent evidence.

### Illustrative input table

Save the following as a CSV for inspection. Identifiers are example strings; the measurements are invented and carry no biological claims. This small table illustrates layout and detection classes; the worked example explains how to use a realistically sized table for inference and enrichment.

```csv
Protein ID,Induced_1,Induced_2,Induced_3,Uninduced_1,Uninduced_2,Uninduced_3,Example evidence count
P04637,800,820,780,200,210,195,4
P12345,104,97,100,103,100,94,3
P02768,310,305,290,,,,2
P62937,,,,450,470,440,3
P60709,220,,195,210,205,,4
P31946;P62258,160,158,165,175,181,170,2
```

Assign the first six numeric columns to **Quantification** as one consistent family, the first column as the primary **Identifier**, and the last as **Proteomics evidence** if appropriate. The final column is illustrative, with no verified peptide/PSM definition, and must not be used for DEqMS. For MaxQuant, review columns such as `Protein IDs`, `Majority protein IDs`, `LFQ intensity <sample>` and evidence/count columns individually. Review contaminant, reverse and site-only flags upstream and document any exclusions. Import compatibility does not imply automatic upstream filtering or protein-group disaggregation. [MaxQuant workflow and protein-group output](https://training.galaxyproject.org/training-material/topics/proteomics/tutorials/maxquant-label-free/tutorial.html)

## 6. Quality control and data preparation

### Proteomics QC

1. Open **Analyses → Proteomics QC → Configuration**. Review the selected samples, ensuring at least two and one compatible quantitative family. Inspect metadata before proceeding.
2. Choose the transformation and zero rule. Use **Log2 positive values** for positive linear intensities when log-scale visualization is appropriate; nonpositive values cannot be log2 transformed. **Log2(x + 1)** permits a numerical zero if it is retained by the missing-value rule, but compresses differences at small signals and changes the meaning of a fold change. **No transformation** retains input units and is appropriate for already transformed values.
3. Click **Run QC**. In **Results**, check **Samples**, **Detection**, **Missingness** and **Distributions** before interpreting relationships between samples. In **Graphs**, compare boxplots before and after transformation, look for markedly low recovery, and check whether differences are uniform or sample-specific.
4. Interpret correlations together with the number of overlapping features. Pearson measures linear association; Spearman uses ranks. **Detection overlap** uses Jaccard similarity of detected sets. A high correlation from very few overlapping features is weak evidence of comparable profiles. **PCA** uses features available across all selected samples and can lose many rows under sparse detection. Review variance explained and the number of eligible features. **Variability** uses observed linear-scale values for CV; avoid interpreting CV on log values as if they were linear. QC is descriptive and does not impute or automatically discard samples. A separation in PCA may reflect biology, processing or batch.

### Differential data preparation

1. Open **Analyses → Differential Analysis → Prepare data**. Select the two conditions in the intended order and review included samples and the quantification family. Spectral counts are not supported by this continuous differential workflow. For **Other quantitative**, confirm continuity only if justified.
2. Review **Transformation**, **Treat zero as missing**, **Normalization**, and **Minimum observed replicates per condition**. The default observed minimum is 2. Positive linear intensity families ordinarily start with **Log2 positive values**; **Other quantitative** starts with **No transformation**. Check saved scale and prior normalization before accepting either. The initial normalization is **No additional normalization**.
3. If considering additional normalization, **Median centering** uses observed sample values after transformation and before imputation. It reduces between-sample location shifts. It is defensible only when the medians should be comparable; a broad biological shift or highly different detected populations can be distorted. Review the recorded offsets and compare them with the QC distributions.
4. In **Optional imputation**, start from **No imputation** and choose another option only if its assumptions are defensible. Eligibility is determined before imputation. Only partial missingness within already eligible features can be filled. A condition with no observed value for a feature is never imputed. Installed packages determine which choices are enabled.
5. Click **Prepare differential data**. Inspect the preparation audit and history, especially sample inclusion, excluded features, observed counts, normalization and imputed cells. Keep the original frozen preparation if trying an alternative. Imputed values enter the subsequent model without propagating their uncertainty.

| **Imputation method** | What it assumes and when to check it | Interpretation risk |
| --- | --- | --- |
| **No imputation** | Use observed values and the eligibility rules | Coverage can vary between features; missing measurements remain evident |
| **MinProb** | Draw low values under a left-censoring assumption, using a low quantile and spread control | Can amplify apparent effects if nondetection was not a low-intensity process |
| **QRILC** | Uses a distribution-based procedure for left-censored values | Sparse data or the wrong censoring model can give unstable replacements |
| **KNN** | Uses nearby profiles as information for missing values; requires sufficient comparable patterns | Can shrink condition differences or import similarity from technically related samples |

The initial visible settings when relevant are **Random seed** 12345, **q** 0.01, **sigma** 1, **MARGIN** **Columns**, and **k** 10. Each method uses only its applicable controls. Distinguish a method's starting values from recommendations, record the values actually applied and assess sensitivity, especially when the result depends on heavily imputed rows. [MsCoreUtils](https://bioconductor.org/packages/MsCoreUtils) · [impute](https://bioconductor.org/packages/impute)

## 7. Protein presence and absence

1. Open **Analyses → Presence / absence → Configuration**. Choose **Quantification used** and select the relevant **Conditions**. For strict two-condition labels, select exactly two.
2. Review **Zero as absence**, **Detection threshold**, **Criterion** and **Minimum value**. The default threshold is 0 and **Yes — zero means absence** is enabled. The default criterion is **Minimum number of replicates**; the suggested number is half the smallest configured condition's replicate count, rounded up and at least one. For 3 + 3 this is 2. **Minimum fraction of replicates** compares detected/available configured sample columns within each condition. For 2 versus 4 samples, 0.5 means at least 1 and 2 detected measurements respectively. This equalizes a proportion, not sampling precision.
3. The usual script rule is a nonmissing numeric measurement strictly above the threshold. When the threshold is zero and the zero checkbox is cleared, the condition is greater than or equal to zero. This boundary is more specific than the interface's generic threshold wording. Choose a threshold appropriate to the input scale and detection convention.
4. Click **Run analysis**. In **Results**, filter by class and inspect detection counts, fractions, and individual conditions. In **Graphs**, inspect the pattern and condition summaries before selecting downstream sets. **Calculate predominant exploratory category** produces a separate label based on comparative detection fractions.

| Class | Meaning in a two-condition run |
| --- | --- |
| `Induced-specific` or `Uninduced-specific` | Meets the reproducibility criterion in that condition and has zero detections in the opposite condition |
| `Shared` | Meets reproducibility in both |
| `Sporadic` | At least one detection, with neither condition reproducible |
| `Reproducible in … (not specific)` | Reproducible in one condition and detected at least once, below reproducibility, in the other |
| `Not reproducibly detected` | No qualifying reproducibility; inspect the measured pattern |
| `Predominantly …` | Exploratory unequal detection fractions with some detection in the opposite condition |

With other numbers of conditions, the general reproducibility labels and detection patterns apply. A detection category does not change ambiguous protein identities. Use **Export current table...** or **Export workbook...** and inspect the two-condition set files in the run tables when needed. The corresponding project-derived sets become available in compatible functional modules. Verify which Presence / absence result the target uses when multiple runs exist, and retain the run ID or an explicit saved set. Nondetection is conditional on recovery and measurement and cannot demonstrate biological absence.

## 8. Differential abundance

1. Create a ready preparation as in Section 6. In **Run differential statistics**, select the **Ready Preparation run**. Check the fixed condition orientation, included samples, preparation settings and whether any values were imputed.
2. Confirm the analysis scale. Use **Log2** for log2 quantities, or **Continuous** for suitable non-log continuous quantities. **Continuous** reports a difference in prepared units. It does not produce a log2 ratio merely because the graph looks like a volcano plot.
3. Choose **limma** (initial method) or **DEqMS (peptide/PSM count adjusted)**. limma fits an explicit two-group linear contrast, with empirical Bayes variance moderation. Review residual degrees of freedom and exclusions. **Use intensity trend in empirical Bayes moderation** can be appropriate for intensity-dependent variance and **Use robust empirical Bayes moderation** for unusual variances, provided its dependency is available. Both options start off.
4. For DEqMS, in **Frozen evidence column** select an actual count column, then choose **Peptides used for quantification** or **PSMs used for quantification** under **Count type**. Provide the minimum count across the selected samples as required by the app, aligned to each feature and expressed as a positive integer. Use an explicit, documented quantification count, rather than sequence coverage or an arbitrary total. Confirm the count definition only after checking it. **DEqMS variance fit** starts at **loess**, with **nls** and **spline** also available. The method uses an evidence-dependent variance model on top of the limma fit. An unavailable package or unsuitable count stops the run.
5. Review **BH-adjusted FDR (default)** or **Unadjusted nominal p-value**, the probability cutoff (initially 0.05), and the effect threshold (initially 0). On the **Log2** scale the latter is **Minimum absolute log2 fold change**. Top result and volcano label settings initially use 20 and control display, not eligibility. Select a probability and effect threshold according to the analysis plan and assay precision.
6. Click **Run differential statistics**. Open the results and inspect the summary, full feature table, significance subsets, exclusions, figures and history. Export the selected table or workbook and document the preparation and statistics run IDs together.

For the contrast **Induced − Uninduced**, an Induced log2 mean of 9 and an Uninduced log2 mean of 7 yield log2FC +2, corresponding to a fourfold difference on the fitted log scale. A difference of −1 corresponds to half as much in Induced. Reversing the contrast reverses the sign. An adjusted value is not a direction or an effect size.

| Output | Interpretation |
| --- | --- |
| Effect / Log2FC | Estimated condition contrast in the selected scale; sign depends on the orientation |
| Nominal p-value | Evidence against the corresponding null under the model; it does not account for the number of features |
| BH-adjusted value / FDR criterion | Multiple-testing adjustment over the tested family; record which method's statistics were used |
| Significant and effect-qualified groups | The combined criterion depends on the selected statistic, cutoff, effect threshold and nonzero direction |
| Not significant | The analysis did not meet the selected significance criterion; equivalence requires another design and test |
| Not tested | A reason such as eligibility, finite values, insufficient observations or model fit prevented a valid test; read the reason rather than replacing it with a negative call |

Use a volcano plot to inspect effect against statistical evidence, an MA plot to inspect intensity-associated behavior, and diagnostics to understand exclusions or sensitivity to preparation. A feature present only in one condition may belong to a strict detection set and still be ineligible for a continuous effect estimate. This model is for two independent groups and does not fit a pairing, batch or interaction term. [limma guide](https://www.bioconductor.org/packages/release/bioc/vignettes/limma/inst/doc/intro.html) · [DEqMS documentation](https://www.bioconductor.org/packages/release/bioc/manuals/DEqMS/man/DEqMS.pdf)

## 9. Comparison of independent experiments

1. Open **Analyses → Experiment Comparison → Setup**. In Dataset A and Dataset B, use **Use open project** or **Locate another PichAnalysis project...** as appropriate. Choose **Use current project dataset**, **Select source project dataset...**, **Select frozen run table...** or **Select file...** according to the comparison.
2. Verify the identifier column and type on each side and confirm the configuration. Set the comparison identity and, for compatible cross-type comparison, use **Select persisted Mapping catalog...** when needed. Distinguish protein, isoform and gene granularity; keep unresolved rows visible. A name match alone is insufficient where taxon or identity is ambiguous.
3. If comparing detection, select the relevant Presence run on each side and explicitly match the first and second conditions. If comparing differential results, select the two persisted statistics runs and the contrast orientation. Use **Same biological direction** for matching orientations and **Reversed biological direction** only when B's sign needs to be aligned to the same biological question. Confirm biological correspondence explicitly.
4. Click **Compare**. Inspect overlap and exclusive sets, then the differential matrix. The three-by-three comparison crosses increased, not significant and decreased when the records support comparison. Concordant increases or decreases have aligned effects; opposite directions indicate discordance under the comparison rules. Keep not-tested and not-comparable cases distinct, and inspect both source rows before assigning biological meaning.
5. Select a derived set and destination, then click **Analyze this set...**. Review identity resolution, the new module's background and its settings before running. Use **Export consolidated workbook...** or the per-table **Export CSV...** and **Export XLSX...** actions where shown. **History** can load a previous comparison.

The **Functional Comparison** area compares compatible frozen module outputs from A and B. Choose sources and runs for the same module and choose a comparable unit if offered. Review snapshot, organism, tested definitions and annotation coverage before interpreting apparently unique terms. This is a descriptive comparison of independent results. A difference in significance categories is not itself a significance test of the difference; a formal interaction needs a joint model with the appropriate design and contrast.

## 10. Functional annotation and enrichment

### Start with the biological question and the universe

An annotation supplies a term, pathway membership, localization or association. **Frequency** counts eligible target entities with that annotation. It may be biologically interesting at high counts without being unusual relative to the assay. **Over-representation** tests overlap relative to an explicitly chosen eligible background. **Preranked GSEA** evaluates where set members lie along a ranking instead of selecting a hard target cutoff.

1. Decide what you want to examine, such as reproducibly Induced-specific proteins or a significant positive abundance set. Use stable identifiers and the intended experimental source.
2. Choose the assay universe eligible for selection. For a differential target it is often the features eligible for the comparison, after applying the same identity and background rules. A database's entire inventory is rarely the experimental universe. Read the module's mapping and exclusion outputs before proceeding. Where the app asks about target entities outside the background, investigate the mismatch and document any adjustment.
3. Read the reported unit—gene, canonical entity or accession—and the denominators. Keep ambiguity, unmapped IDs and missing annotations separate. Multiple annotations can contribute to different terms without adding new unique target entities. In an identical target/background analysis the descriptive results can remain useful, but enrichment is uninformative. A degenerate odds ratio gives no interpretable evidence of enrichment.
4. Compare adjusted significance together with overlap, effect or ratio and biological context. An odds ratio expresses an odds comparison under the specified contingency table; check whether the reference is the background *outside* the target. BH adjustment and coverage can differ across databases or collections; an FDR value from one run is not pooled with another. An enriched pathway indicates membership overlap or ranked association, not pathway activation.

Unless specified otherwise below, run the initial **Identification and Annotation**, check the organism and relevant local resource, choose target/background in the module's **Configuration**, then inspect the run's summary and mapping before using figures or export actions. Display limits are not universal selection criteria.

### Gene Ontology

1. Open **Analyses → Gene Ontology**. The local analysis supports human and mouse using the corresponding organism annotation package plus GO resources. Select target/background and at least one of **BP**, **MF**, **CC**. All three are initially selected. Choose **All evidence** (initial), **Exclude IEA** or **Experimental evidence only**. Evidence codes qualify source annotations; evidence attached to a term is not new experimental evidence from this PICh experiment.
2. Under **5. Advanced enrichment options**, review **FDR cutoff** 0.05, **p-value cutoff** 1, **Minimum gene count** 3 and **Top N** 20. **Simplify redundant terms (preserve originals)** is off by default; the similarity cutoff starts at 0.7.
3. Click **Run GO analysis**. Read annotations, unannotated entries, frequency and all versus significant summaries by ontology. Hypergeometric testing compares mapped target and background membership, with BH adjustment in the analysis strata. Redundancy reduction uses overlapping experiment-gene annotations; it does not establish equivalent biological terms. Use the **Results** and **Graphs** selectors and **Export current table**, **Export workbook** or **Export graph**. Compare term IDs and ontology rather than titles alone. [GO enrichment documentation](https://geneontology.org/docs/go-enrichment-analysis/)

### KEGG

1. Open the human **KEGG Homo sapiens** database card and install its core tables. Choose additional **KGML pathway files** and **Pathway PNG images** when needed. Open **Analyses → KEGG Pathways**. Choose **1. Select protein set**, **2. Select background** and **3. Select mapping policy**. **All KEGG-mapped genes in the experiment** is the initial background choice; **Unambiguous mappings only** is the default mapping policy. **Include all mapped candidates — exploratory** may count multiple candidate genes from a single input entity.
2. Review **FDR cutoff** 0.05, **P-value cutoff** 1, **Minimum gene count** 3 and **Top N** 20, then select **Run KEGG analysis**. Frequency counts unique KEGG genes per pathway; enrichment uses a hypergeometric test and BH adjustment. Summary counts of mapping rows can exceed the number of experimental entities. Inspect mappings, tested results and the number of unique genes before interpreting hits.
3. Double-click a pathway in **Pathway Frequency** or **Pathway Enrichment**. **Pathway Viewer** provides **Fit**, **1:1**, zoom, drag, **Full Screen** and **Show proteins**. **Export map…** exports an available highlighted map. The image/coordinates must match the run's snapshot; an official image can exist without matching frozen coordinates. Preserve the tabular outputs and figures from the run folder. [KEGG PATHWAY](https://www.kegg.jp/kegg/pathway.html)

### Reactome

1. In **Database Manager**, prepare **Reactome — Homo sapiens** core data; diagram and interactive pathway resources are separate. In **Analyses → Reactome**, choose the experimental target and background. Default resolution is strict and unique, with UniProt first and NCBI Gene as fallback. Review **Minimum overlap** 3, **FDR threshold** 0.05 and plot Top N 20 in **Advanced options**.
2. Click **Run Reactome analysis**. Inspect **Frequency**, **Enrichment**, **Mapping**, **Unmapped**, **Ambiguous** and **Hierarchy**. Frequency and hypergeometric enrichment use canonical entities; BH-adjusted enrichment results depend on the experimental universe and overlap criteria. An inferred functional link does not demonstrate interaction or activity in your samples.
3. Use **Pathways** or double-click a results row. **Open in Pathway Explorer** and **Manage pathway resources** are available there. **Diagram resources not installed**, **Diagram unavailable for this pathway**, and **Diagram loading failed** are different states. A PNG viewer is separate from a structural interactive resource; neither is necessary for valid core tables. Use the table/workbook/graph export actions in the applicable tabs, or **Export Reactome Diagram...** when a local diagram loads. [Reactome Pathway Browser](https://reactome.org/PathwayBrowser)

### MitoCarta and MitoPathways

1. Install the human **MitoCarta3.0 — Homo sapiens** snapshot. In **Analyses → MitoCarta** choose **Target set** and **Background**. The program resolves genes using NCBI Gene ID, then unique gene symbol, then unique UniProt fallback. Review **Advanced options** with initial **FDR threshold** 0.05, **Minimum overlap** 3 and **Top N pathways in plots** 20. Click **Run MitoCarta analysis**.
2. In **Membership**, inspect the resolved target genes and mitochondrial membership. **Overall enrichment** is a one-sided Fisher exact comparison of the target against the background outside the target. Review the contingency counts as well as any estimable odds ratio, confidence interval and p-value. **Sub-compartment frequency** and **MitoPathway frequency** address annotation counts. The matching enrichment tabs use hypergeometric tests with BH adjustment in the MitoCarta-positive universe. The displayed **Minimum overlap** applies to MitoPathways; testing a subcompartment uses a minimum overlap of one. A reference with no outside-target members is uninformative.
3. MitoPathways are hierarchical, curated annotations included in this module. Inspect full paths and membership to distinguish related parent/child results. Genes with multiple assignments may contribute to several sets. In **Genes**, click the diagram or legend to filter the frozen target. Use **Show all** to clear filters, and **Open in Protein Explorer** for the selected gene. Percentages use the unique MitoCarta genes in the frozen target, not the sum over compartments. Generic categories and unknowns remain separate. Use table/workbook/graph export actions on the applicable tabs. [MitoCarta 3.0 documentation](https://www.broadinstitute.org/mitocarta30-documentation)

### InterPro and Pfam

1. Open **Analyses → InterPro / Pfam** after configuring the project and mapping. In **Database Manager**, prepare the InterPro/Pfam metadata. A metadata snapshot is distinct from the annotation set for the actual target/background accessions. Use stable UniProt identities and review any unidentified, ambiguous or unsupported requests. Static inspection confirms accession-based acquisition; organism coverage depends on the selected identities and available annotations, rather than a comprehensive list of supported species validated for this release.
2. Use **Build annotation set** and choose **All eligible proteins**, **Current target**, **Current background** or **Current target and background**. To restrict acquisition, configure the target/background first, including **Manual selection** where appropriate. An internet connection is needed for acquisition. Watch progress and the active request. Use **Cancel**, **Resume incomplete annotation set**, or **Retry failed queries only** as appropriate. Review **Annotation coverage** and distinguish successful responses with no matches, unqueried proteins and failed requests. Select the saved annotation set and verify coverage of both target and background.
3. Choose **Target set** and **Background**. Initial choices for **FDR threshold**, **Minimum overlap**, and **Top N features in plots** are 0.05, 3 and 20. Use **Run InterPro/Pfam analysis**. The analysis uses the local set during testing, comparing presence of an entry among unique target accessions to the reference outside the target and reporting BH adjustment. Inspect frequency separately from enrichment.
4. InterPro integrates families, domains, sites and repeats across member resources. Pfam entries and their coordinates are exposed separately. Repeated occurrences, architecture, and number of unique proteins with a feature are different units. Inspect **InterPro**, **Pfam**, **Architecture**, **Repeated features** and coverage, then use the corresponding table/workbook/graph exports. A missing match or unresolved request cannot demonstrate that a domain is absent. [InterPro data](https://www.ebi.ac.uk/training/online/courses/interpro-quick-tour/interpro-data/) · [Pfam in InterPro](https://www.ebi.ac.uk/interpro/entry/pfam/)

### STRING

1. Install the human STRING resource, open **Analyses → STRING**, and choose a mapped seed set. Choose **Functional association** (initial) or **Physical**. The score choices are **Exploratory — 150**, **Functional — 400** (initial), **Robust — 700**, and **Custom**. These are confidence filters, not p-values.
2. Expansion defaults to **1 — Direct neighbors**. **0 — Seeds only** limits the view to seeds; **2 — Second-degree neighbors** can introduce many external nodes. Choose **Union** (initial) or **Strict common direct neighbors** when applicable, and inspect the external-node guard (10,000), minimum hub degree (3) and display Top N (20).
3. Click **Run STRING analysis**. Review seeds, mapping, internal versus expanded nodes, evidence, degree, components and hubs. A high-degree or close node is conditional on snapshot coverage, confidence and expansion. Coexpression and a functional association are not direct physical binding evidence. Use the applicable network-data, workbook, table and graph exports. [STRING documentation](https://string-db.org/cgi/about)

### BioGRID

BioGRID contributes interaction records in **Protein Explorer → Interactions** and **Network Explorer**. There is no independent BioGRID enrichment test in this version. In **Database Manager**, review **Release** (initially **LATEST**) and **Organisms**. Supply comma-separated NCBI Taxonomy IDs to constrain the installed organisms, or leave the field blank to install all organisms in the selected archive. Use taxon-compatible protein identifiers. In Network Explorer, enable **BioGRID physical interactions** and/or **BioGRID genetic interactions** according to the intended evidence. Physical is initially checked and genetic is initially unchecked. Inspect methods, publications and individual records. STRING scores do not express BioGRID confidence. Export the selected evidence or network package from the explorer. [BioGRID](https://thebiogrid.org/)

### Complex Portal

1. Install the human Complex Portal snapshot. In **Analyses → Complexes**, select a target/background and review mapping to canonical proteins. In **Advanced options**, check **FDR threshold** 0.05, **Minimum overlap** 3 and **Top N in plots** 20. Click **Run analysis**.
2. Inspect coverage, frequency and enrichment separately. Coverage describes represented protein-component groups in curated human complexes; alternatives may satisfy one group. Non-protein participants, nested complexes and unknown stoichiometry require separate interpretation. The enrichment comparison uses the outside-target reference with a hypergeometric calculation and BH adjustment.
3. Review the result tables and figures, then use table, workbook, detail or graph exports where applicable. Detected members do not establish that the full complex assembled or that abundance matches curated stoichiometry. [Complex Portal](https://www.ebi.ac.uk/complexportal/)

### mtDNA Evidence

1. Install the appropriate human evidence snapshot. In **Analyses → mtDNA Evidence**, choose the experimental target and background, then verify gene/protein resolution. Review the evidence source in the snapshot rather than assuming a universal evidence standard.
2. The initial advanced choices are **FDR threshold** 0.05, **Minimum overlap** 3 and **Top N in plots** 20. Click **Run analysis**. Inspect category frequency, independent evidence records, source overlap and enrichment. Category enrichment uses a one-sided Fisher exact comparison with the background outside the target and BH adjustment.
3. Separate proteins encoded by mitochondrial DNA from nuclear-encoded proteins with evidence related to mtDNA. Related processes do not establish direct DNA binding. Missing annotation does not establish lack of a mitochondrial role. Export tables, evidence, workbook or figures as provided. [NCBI human mitochondrial reference sequence](https://www.ncbi.nlm.nih.gov/nuccore/NC_012920.1)

### Human Protein Atlas and COMPARTMENTS

1. In **Database Manager**, choose the optional human HPA subcellular snapshot or a COMPARTMENTS organism/component. The COMPARTMENTS provider has selectors for human, mouse, rat, fly, worm, yeast and Arabidopsis, with integrated, knowledge, experiments, text mining and predictions subject to availability. Open a resolved entity in **Protein Explorer → Localization**, then use **Load annotations**. Keep the snapshot, taxon and reference identifier associated with each row.
2. HPA can supply several subcellular locations and source reliability categories. COMPARTMENTS keeps integrated and individual evidence sources distinct when present. Inspect whether the evidence is curated, experimental, text-mined or predicted where the record identifies it. A score from one database cannot be calibrated against a score from the other without a justified method. Evidence propagated through an ontology is not an independent direct observation.
3. Filter and export the displayed section with **Export section**. These resources provide context, not separate enrichment modules in 0.3.0. Missing annotation or coverage is not biological absence. [HPA downloads](https://www.proteinatlas.org/about/download) · [COMPARTMENTS downloads](https://compartments.jensenlab.org/Downloads)

### Preranked GSEA

1. Complete a differential statistics run and ensure an appropriate mapping catalog and eligible local gene sets. Open **Analyses → Preranked GSEA → Configure**. Select **Differential run** and **Ranking metric**. The initial metric is **Method t statistic**; alternatives are **log2FC** and **Signed -log10(method p-value)**. Check effect orientation and scale in the parent run.
2. **Repeated gene strategy** starts at **Unique genes only**. **Maximum absolute statistic** and **Median statistic** explicitly change how features are reduced to one gene score. In **Collections**, choose available **GO BP**, **GO MF**, **GO CC**, **KEGG**, **Reactome**, and **MitoPathways**. The GSEA GO collections require a ready human GO snapshot in Database Manager; the separate GO module uses organism packages. **GO evidence codes** filters GO sets when supplied. Some collections are restricted to human. Initial **Minimum set size** and **Maximum set size** are 15 and 500, **FDR threshold** is 0.05, **Weighting exponent** is 1 and **Random seed** is 12345. Set size is the effective overlap with the ranked genes for testing.
3. Click **Preview ranking** and inspect exclusions, missing mapping, repeated genes, ties and scale. Use the full eligible ranking, not only significant proteins. Click **Run GSEA**. The app uses `fgsea` on frozen ranked genes and local-set memberships.
4. In **Results and history**, ES is the signed running-score extremum, NES is the normalized score for comparison under the method, and the leading edge is the subset contributing to the excursion. Positive and negative scores refer to opposite ends of the chosen ranking. Neither is a direct measure of pathway activity. Review FDR, set size, exclusions and direction with the leading edge. Use **Export selected GSEA table CSV**, **Plot selected enrichment curve**, **Export NES bar and dot plots**, and **Review leading edge as target** as applicable. A leading-edge target still needs review and an explicit downstream universe.
5. In **GSEA comparison**, load the two frozen runs and confirm the biological and contrast correspondence. Use the reversal control deliberately. Inspect comparable versus unmatched sets before using the exported comparison table or NES scatter plot. Independent NES comparisons do not supply a formal interaction test. [fgsea reference](https://master.bioconductor.org/packages/release/bioc/manuals/fgsea/man/fgsea.pdf) · [GSEA documentation](https://gsea-msigdb.org/gsea/index.jsp)

## 11. Interactive biological exploration

### Protein Explorer

1. With the project open, type an accession, gene name or supported identifier in **Protein Explorer**, optionally filter by entity type or organism, and click **Search**. Select the intended hit and use **Open selected entity**. From an analysis table, use **Open in Protein Explorer** where applicable. Check the accession, isoform suffix, taxon, feature type and resolution before interpreting annotations.
2. Inspect **Overview** and **Experimental Data** for project identifiers, source context and experimental quantities. In **Historical Results**, load/select the available frozen results, use **Open selected historical result**, or **Return to source result** when the card has a compatible origin. Do not substitute a latest result for an unavailable historical one.
3. For **Localization**, **Biological Functions**, **Pathways**, **Domains**, **Complexes**, **Interactions** or **mtDNA Evidence**, click **Load annotations** where offered. Inspect the source, coverage, evidence and version. Filter the displayed records, page if needed, and use **Export section**. **External Resources** links to external records. Where offered, **Open in Network Explorer** seeds a network from the selected identity.

### Pathway Explorer

1. Select KEGG or Reactome using the source filter, enter a pathway identifier, name, category, gene or protein and click **Search**. Review source, organism and snapshot before **Open Selected Pathway**. You can also open the explorer from a compatible analysis.
2. Inspect **Pathway Information**, **Components**, **Hierarchy**, **Relations**, **Reactions** and **Selected Entity** where supported. Click a component or graphic to see the identity and evidence. Some resources are static images; they do not have documented clickable nodes. For an eligible missing resource, use **Acquire missing resources for this pathway…** and read the version checks. A missing diagram provides no evidence about pathway absence.
3. Use **Fit to View**, **Actual Size**, **Zoom In**, **Zoom Out**, drag and **Full Screen** as available. **Expand diagram area** or **Hide details** increases diagram area. Use **Open selected protein in Protein Explorer** on an eligible component. Diagram structure and interaction geometry come from the reference resource, not experimental estimates.
4. Choose the overlay type and a compatible frozen result table, review the context, then **Apply frozen overlay**. The layer types are **Presence/Absence**, **Differential Expression**, **Log2 Fold Change**, **Experiment Comparison**, **Mitochondrial Evidence**, **mtDNA Evidence**, **GSEA Leading Edge** and **Custom Protein Set**. Source choices depend on persisted artifacts. Use **Clear overlays** to clear them.
5. Where two compatible layers are selected, choose **Split-node comparison** or **Side-by-side comparison**. Read each layer's legend, orientation and unit. For comparable fold-change layers use the displayed scale. Categorical states commonly use orange for mixed, gray for missing information, white for not tested, red for increased/first-direction and blue for decreased/second-direction states, with green for other mapped categories. Refer to the active legend rather than inferring a state from hue alone. **Export overlay…** offers PNG and PDF, with SVG for compatible vector/interactive pathway resources. A raster substrate remains raster in PDF.

### Network Explorer

1. In **Network Explorer → Configuration**, enter explicit seed identifiers or open a seed from the Protein Explorer. Review **Evidence sources**, **Minimum native STRING score** (400 initially), **Maximum nodes** (500 initially) and **Maximum interactions** (2,000 initially). Click **Build network**. Functional and physical STRING evidence and physical BioGRID evidence start enabled; BioGRID genetic evidence is opt-in.
2. In **Network**, use the controls to search or highlight nodes, fit the view, zoom, move the view and inspect selection. Select a node or edge to inspect details in **Selected evidence**. **Expand selected nodes** queries neighbors within the configured limits; **Remove selected nodes** changes the displayed network. Review the limit message if a network cannot be expanded. The source evidence may contain several records for a single pair.
3. Use **Experimental overlay** and **Apply frozen node overlay** only with a compatible historical result. Inspect mixed, unavailable, and not-tested states independently. In the standalone STRING view, the legend distinguishes blue seed nodes, green direct neighbors, amber second-degree neighbors and bold-bordered hubs. In the interaction explorer an applied overlay can change the fills. Edge presence represents documented associations, not a response inferred from the experiment.
4. Use **Open selected protein in Protein Explorer** on an eligible node. Save node, edge, evidence and provenance exports with **Export network package…**. The graph exchange file can be inspected in software that reads GraphML where included. Image export belongs to the graph viewer and reflects the displayed diagram, not a table of evidence.

### Interactive MitoCarta and other cross-module context

In **Analyses → MitoCarta → Genes**, click MOM, IMS, MIM or Matrix in the vector diagram or legend. The active region is emphasized and the other regions remain visible. The count and percentage use the unique frozen target MitoCarta genes as denominator, and a separate count reports what the table currently shows after text or pathway filters. The same gene can appear in multiple filtered compartments. Generic or unresolved categories remain selectable separately and do not receive anatomical coordinates. Use **Hide table** for more diagram space and **Show all** to reset the filters. The schematic indicates annotated localization.

Use **Explore across analyses...** on a selected compatible source record to find matching persisted results in **Cross-module Explorer**. Use **Biological context...** to inspect a supported source feature or result in **Biological Context**. Check source identity, context, provenance and match status before following a linked row. A biological match across datasets does not establish that the same quantitative feature was measured.

## 12. Results, figures and reproducibility

### Recover and export a result

1. Open the analysis history and choose the exact run. Check project, experiment, dataset, contrast, run ID, and database snapshot. Keep the input and parameter metadata with the exported result. Use the per-module **Export current table...**, **Export workbook...**, or figure export when present. Button wording and formats are module-specific. Common table formats are CSV and XLSX; figure formats depend on original artifacts and viewer support.
2. In **Scientific Results**, click **Refresh frozen results** and filter by analysis or name. In **Scientific Figures** or **Integrated Results**, use **Open selected artifact**. **Export selected figure and data…** packages the available figure alongside its associated data. Vector support depends on the source; a PNG within a PDF or SVG remains a raster image.
3. **Regenerate figures…** is available for supported recipes and runs. It reads frozen results and writes a new figure set. Where offered, adjust the number of terms, plot dimensions or display selection, and record what you changed. This is not an editor for arbitrary figure files or a rerun of statistics. For frequency figures, read the count and page order and retain the selected data. Some recipes or plot files may be missing from old runs.
4. In **Reports**, use **Refresh source runs**, check the desired runs and their table/figure artifacts, and enter authorship and any researcher-written notes. Use **Preview selected figure…** for supported figures. Order sections by dragging or with **Move up** and **Move down**. Click **Generate report**, then use the history to **Open report**, **Export HTML...**, **Export PDF...** or **Export bundle...**. Choose the provenance appendix and attachments as needed. Review the resulting PDF separately before sharing, especially large tables.
5. The reproducibility package includes available frozen inputs, metadata, scripts, outputs and required references with relative paths and hashes. Read its manifest, missing-item notes and instructions. It may require independently installed R, packages or source resources. Passing file integrity verifies bytes. Scientific reproduction requires re-execution and comparison under documented conditions.

### Inspect or manage scientific scripts

1. In **Scripts / Logs**, the **Default**, **Custom** and **Snapshot** selectors distinguish shipped code, editable user variants and available frozen scripts. For a historical run use its snapshot when present. An unrecorded dependency version remains unknown.
2. To inspect without changing a run, select its script and use **Export** when needed. Advanced users can use **Create custom version**, **Edit**, **Save**, **Import**, **Compare with default** and **Validate syntax**. Syntax validation is not scientific validation. **Use custom for next analysis** explicitly arms the variant where supported. **Use default for next analysis** selects the shipped route; **Restore default** is available in the script manager. Preserve the original artifacts and mark results obtained with a custom method.
3. Keep the parameter/configuration file, actual script, available helper libraries, package versions, database snapshots, exact inputs, and any output failures. **Result / Session logs**, the project log, run status and any plot failure log provide different views of an error. Copy the first meaningful error with the run ID rather than treating a missing plot as proof of failed statistics.

## 13. Worked PICh example

**Question** Which proteins are reproducibly recovered in Induced PICh, which are quantitatively more abundant relative to Uninduced, and what evidence links them to mitochondrial functions, pathways or interaction networks?

1. **Create a project.** In **Project**, choose **New Project** and name it for the study. Use a writable location separate from the installation. Keep a copy of the source export.
2. **Import and define the design.** Use **Import XLSX, CSV, or TSV**. Use the layout in Section 5, with three independent Induced and three independent Uninduced specimens, and label sample IDs consistently. Use the six intensity columns as one quantitative family. Save **Experiment**, **Dataset** and the configurations. A production table should have enough eligible features for variance estimation, correlations, term tests and a useful rank list. The six illustrative rows alone are not a validated scientific benchmark.
3. **Map identities.** Set the taxon matching your material in **Identification and Annotation** and run **Map and annotate proteins**. Investigate ambiguous groups; decide whether a later gene-level analysis can resolve them reliably. Preserve the original rows.
4. **Review QC.** Run **Proteomics QC** with comparable sample columns, using a transformation justified by the input scale. Inspect missingness, distributions and PCA together. Review a poor sample against instrument or experiment records independently of whether removing it improves group separation.
5. **Prepare the data.** Choose Induced as the first contrast condition and Uninduced as the second. If values are positive linear intensities, log2 is a reasonable option for this illustration. Preserve existing normalization if it is appropriate; additional median centering can erase meaningful global differences. Keep **No imputation** for an initial observed-data assessment and inspect exclusions. A two-observation minimum per condition illustrates an eligibility rule for three biological replicates; use the rule justified for your experiment.
6. **Run detection.** In **Presence / absence**, use the quantification family that represents detection and agree on how blanks and zero encode nondetection. Under a two-of-three rule, the illustrative row P02768 could be Induced-specific and P62937 Uninduced-specific. “Specific” here describes the observed detection pattern in this experiment.
7. **Run differential statistics.** Choose the saved preparation and check **Induced − Uninduced**. Run limma for the example if the input meets its assumptions; only choose DEqMS with valid quantification evidence counts. P04637 has an illustrative fourfold difference in the input, but the fitted effect and significance depend on the run and thresholds. P02768 cannot provide an observed continuous effect across both conditions. Keep discoveries based on detection separate from quantitative candidates.
8. **Define the foreground and background.** For a functional question you might predefine a strict Induced-specific target or an effect- and FDR-qualified increased target. These answer different questions. Choose a background of features eligible under the corresponding design, review identity resolution and record any changes due to mapping. Verify the selected run and contrast rather than relying on a similarly named result.
9. **Run a functional analysis.** In **Gene Ontology** or a suitable installed pathway module, select the target/background, review overlap and evidence options, and run. Compare frequency with over-representation. If the list is small, describe observations rather than concluding that unreported functions are absent. For a rank-wide question try **Preranked GSEA** on a full eligible run, inspect the sign and leading edge, and document the gene-collapse rule.
10. **Investigate mitochondria.** In **MitoCarta**, examine membership, the contingency counts for overall enrichment and the subcompartment and MitoPathway summaries. Click a compartment in **Genes**, read its denominator, and open a candidate in **Protein Explorer**. Compare source evidence and recorded limitations. Use **mtDNA Evidence** only for its specific evidence question.
11. **Browse a pathway and network.** Open a pathway from an eligible result and apply a compatible frozen overlay. Inspect mixed or unmapped components. Open a candidate's network and separate experimental seed proteins from database neighbors. Consider connectivity and other associations as hypotheses to investigate.
12. **Export and record.** Export the detection and differential tables, relevant figures and a consolidated report. Keep the native project and run IDs, include background/accession rules, version information, exclusions, and methods. Write your interpretation in researcher notes rather than letting a threshold or figure color stand in for a biological conclusion.

## 14. Troubleshooting and FAQ

| Problem | What to inspect and do |
| --- | --- |
| Installer does not open or the file looks damaged | Verify the checksum, architecture and full download from the official release. Re-extract a portable ZIP into one writable folder with `_internal` intact. Consult your local administrator about unsigned code restrictions. |
| macOS blocks opening | Check Apple Silicon versus Intel and the DMG checksum. The current workflow lacks Developer ID signing and notarization; follow institutional policy. A successful build does not confirm launch on your hardware. |
| R missing or package error | Open **Scripts / Logs → Test R**. Note the executable and version found. Install required packages into the library of that R installation outside PichAnalysis; reopen and check again. For DEqMS or imputation, check conditional packages rather than substituting a different method silently. |
| Input is blank, numeric values are invalid or import is disabled | Open or create a project, verify file type, worksheet, headers and numeric locales. Check the preview, choose the proper identifier and save a validated column mapping. |
| Too many unmapped or ambiguous entities | Verify organism, identifier type, namespace, group delimiters and isoform accessions. Inspect **Row details** and mapping coverage. Unmapped is an annotation status and cannot establish that the protein is absent. |
| Database or diagram unavailable | In **Database Manager**, identify the needed organism, snapshot and component. Check disk space and connection for explicit acquisition. Associations can be ready even when compatible images or structural files are absent. Review the recorded run's snapshot before changing resources. |
| Annotation acquisition interrupted | Check the status and logs. In InterPro / Pfam, use **Resume incomplete annotation set** or **Retry failed queries only** as appropriate. Coverage statuses distinguish failed requests from absence of matches. |
| Can I run differential statistics when a condition has no observed values for a feature? | Review preparation eligibility and **Not tested** reasons. Do not fill an entire unobserved condition to force a continuous result. Consider a carefully defined detection comparison if it addresses the biological question. |
| Enrichment table is empty or most p-values are 1 | Check the mapped target size, background overlap, coverage, minimum overlap and adjusted cutoff. If target equals background, report descriptive results and the uninformative enrichment condition. Empty significant output is not evidence of no biological association. |
| Figure pane is blank or an export fails | Check saved table status independently of the plot. Open the run's graphical failure log if exposed, inspect missing dependencies or paths, and try **Regenerate figures…** only for a supported frozen result. Preserve any valid tables and report the affected format separately. |
| Which details should I send with a bug report? | OS/architecture, app version, module, organism, short steps, error text, run ID, dataset and snapshot identifiers, R/package versions as relevant, and whether **Default** or **Custom** code was used. Use a small sanitized example and omit private paths, protein lists or data unless disclosure is authorized. |

For project-scoped errors, inspect `logs/pichanalysis.log` from the project root. Also inspect the module's saved metadata, status messages and specific stderr or plot-failure files when provided. Reopen the project and select the exact historical run to distinguish an unavailable artifact from a new computation failure.

## 15. Scientific references and glossary

### References

- PichAnalysis [0.3.0 release](https://github.com/marcalrepoles/PichAnalysis/releases/tag/v0.3.0) and [tagged source](https://github.com/marcalrepoles/PichAnalysis/tree/v0.3.0). Local installation, runtime and update documents are linked in Section 2. Source verification for this manual used the application views in `src/pichanalysis/ui`, scientific orchestrators in `src/pichanalysis/core` and methods under `r_scripts`.
- Déjardin J and Kingston RE. *Purification of proteins associated with specific genomic loci*. Cell (2009). [PubMed](https://pubmed.ncbi.nlm.nih.gov/19135898/)
- Bioconductor documentation for [limma](https://bioconductor.org/packages/limma), [DEqMS](https://bioconductor.org/packages/DEqMS), and [fgsea](https://bioconductor.org/packages/fgsea). Method and package versions used in an individual analysis should come from the frozen run.
- Reference data and evidence documentation. [Gene Ontology](https://geneontology.org/docs/go-enrichment-analysis/), [KEGG](https://www.kegg.jp/kegg/pathway.html), [Reactome](https://reactome.org/PathwayBrowser), [MitoCarta3.0](https://www.broadinstitute.org/mitocarta30-documentation), [InterPro/Pfam](https://www.ebi.ac.uk/interpro/entry/pfam/), [STRING](https://string-db.org/cgi/about), [BioGRID](https://thebiogrid.org/), [Complex Portal](https://www.ebi.ac.uk/complexportal/), [Human Protein Atlas](https://www.proteinatlas.org/about/download), and [COMPARTMENTS](https://compartments.jensenlab.org/Downloads).

### Glossary

| Term | Meaning |
| --- | --- |
| Accession / isoform | A reference identifier for a protein entry or a specific sequence variant |
| Annotation / provenance | A sourced biological description or relationship / the record of where that evidence and a result came from |
| Background or universe | Entities eligible to be selected into the target under the applicable experiment and mapping rules |
| Biological replicate / technical replicate | An independent biological specimen / a repeat measurement of the same specimen |
| Canonical entity | The identity unit used after the analysis' resolution rules have been applied |
| Contrast / log2FC | An ordered difference between conditions / its log2-scale estimate, when the data and model support it |
| CV / PCA | Coefficient of variation / principal component analysis, which summarizes variation along multivariate axes |
| ES / NES / leading edge | Enrichment score / normalized enrichment score / set members contributing to the ranked score excursion |
| FDR / BH | False discovery rate / Benjamini–Hochberg multiple-testing adjustment |
| Frozen run / snapshot | Saved analysis inputs and artifacts / a versioned copy of an installed reference resource |
| Imputation | Replacing a missing measurement with an estimated value under a model |
| Jaccard similarity | Number of shared detected features divided by number detected in either set |
| LFQ / PSM | Label-free quantification / peptide-spectrum match |
| Moderated variance | A feature variance estimate stabilized using information across features in an empirical Bayes method |
| MOM / IMS / MIM / matrix | Outer mitochondrial membrane / intermembrane space / inner mitochondrial membrane / the compartment enclosed by the inner membrane |
| Nominal p-value / odds ratio | Unadjusted probability under the specified null test / ratio of odds under the specified contingency comparison |
| Over-representation | More overlaps with a term or set than expected under the selected statistical universe |
| Protein group | Multiple protein candidates sharing identification evidence or an upstream group-level quantity |
| Not tested / not detected / unannotated | No eligible statistical test / no qualifying measured detection / no qualifying annotation in the queried resource |
