# Preranked GSEA controlled validation

The application passes a full, unfiltered, finite gene-level ranking to the
official `fgsea::fgseaMultilevel` implementation. It does not implement a
separate enrichment algorithm. The independent reference is
`gsea_reference.R`; it calls `fgsea::fgseaMultilevel` directly without any
PichAnalysis scientific functions. `test_gsea_independent.py` compares ES,
NES, nominal p-values, collection-local BH FDR, log2err, and leading edges
with absolute tolerance 1e-12 and relative tolerance 1e-10. Discrete IDs,
exclusions, signs, and classifications use exact equality.

The controlled ranking cases cover tested versus untested features, zero,
nonfinite statistics, p-value zero, ambiguous gene IDs, duplicate gene IDs,
opposite-sign maximum ties, all three aggregation strategies, and DEqMS's
method-specific statistics. Small local fixtures exercise GO evidence and
`NOT` filtering plus membership conversion for KEGG, Reactome, and
MitoPathways. Synthetic positive and negative gene sets exercise the official
fgsea call and graphical exports. A cross-project fixture verifies frozen
copies, unchanged external sources, leading-edge overlap, and orientation
reversal.
The focused suite produced **6 PASS, 0 FAIL, 0 SKIP** on the local R library.
The official comparison includes a full synthetic run that reopens after its
simulated differential source is removed. The directly affected packaging,
English-text, and differential GUI regression tests produced **11 PASS**.

The random seed is set before every collection and the run uses one worker.
Ranking ties are ordered by stable NCBI gene ID and are never jittered.
Zero method p-values and nonfinite values are excluded with recorded reasons;
they are never converted into infinite statistics. BH is calculated by fgsea
within each tested collection. Set sizes are based on intersection with the
ranking. A missing or oversized set is marked not tested.

## Execution

```powershell
$env:PYTHONPATH='src'
$env:R_LIBS_USER='C:/Users/Bruno/AppData/Local/R/win-library/4.6'
python -m pytest -q validation/scientific_core/test_gsea_independent.py
```

R 4.6.0 and fgsea 1.38.0 were available in the local user library at validation
time. The remaining limitations are: no analysis against full real biological
snapshots or real differential runs was performed in this focused validation;
the synthetic gene sets are small and not a benchmark of biological validity;
and differences in R, fgsea, BiocParallel, or operating system may affect
Monte Carlo estimates even with the same seed. Comparing NES or significance
across experiments is descriptive, not a formal interaction test.

If fgsea is unavailable in the R library used by PichAnalysis, install it
explicitly in that library with:

```powershell
& 'C:\Program Files\R\R-4.6.0\bin\Rscript.exe' -e "BiocManager::install('fgsea', ask=FALSE, update=FALSE)"
```

Installation was not performed as part of this work.
