# Focused validation execution — 2026-12-17

Repository `main`, HEAD = `origin/main` = `5c87e9708ec7fa3054cdc0352857f4c2f4390c70`;
working tree was clean before adding this suite. Only these new files were added.

Environment: Windows; Python 3.11.9, pandas 3.0.5, openpyxl 3.1.5,
pytest 9.1.1; R 4.6.0. The R installation did not expose `limma`,
`MsCoreUtils`, `imputeLCMD`, `impute`, or `statmod`. No dependency was installed.

| Validation block | Outcome | Evidence |
| --- | --- | --- |
| CSV/TSV/XLSX equivalence | PASS | `1 passed` in focused pytest invocation |
| Presence/Absence | PASS | Controlled truth tables for zeros, blanks, threshold, 2/3 conditions, fraction/count reproducibility, exclusivity and group identifier |
| Proteomics QC | PASS | Detection, Pearson, Spearman, Jaccard, CV, complete-case PCA explained variance and sample distances |
| Differential Preparation deterministic rules | PASS | Eligibility, exclusions, qualitative exclusivity, log2 transformation and median shift |
| Differential Preparation MinProb/QRILC/KNN | NOT RUN | Required R packages unavailable; direct method comparisons are present in the script |
| Differential Analysis independent limma | NOT RUN | `limma` unavailable; independent group-design and contrast comparison is present in the script |

Initial invocations using global Python and bare `Rscript` failed at test
collection/command discovery, respectively. They were rerun with the existing
project virtual environment and the installed Rscript executable; these are
environment setup errors, not scientific mismatches. The first R execution
also exposed a names-attribute difference in the new numeric assertion
helper. The assertion now compares vectors, and the focused R script passes
all blocks that can execute in this environment. No application code changed.

No public dataset or user experiment was used. Therefore this run establishes
controlled arithmetic and import behavior, but does not establish real-data
sensitivity, false discovery calibration, or independent limma agreement yet.
The missing R blocks must be executed in an environment with the pinned
dependencies before claiming complete scientific validation.

## Follow-up execution — 2026-12-17

Set `R_LIBS_USER=C:/Users/Bruno/AppData/Local/R/win-library/4.6` and reran the
focused R validator using R 4.6.0, limma 3.68.5, MsCoreUtils 1.24.0,
imputeLCMD 2.1, impute 1.86.0 and statmod 1.5.2. All five R blocks now pass,
including direct MsCoreUtils comparisons and independent limma contrast.

The initial independent differential run exposed feature D4: the application's
direct coefficient was `2.9007785717557729e-15` while the equivalent reference
contrast returned zero. The former was labeled `higher_in_condition_A`. The
direction label now uses a scale-dependent floating-point roundoff bound;
effect, moderated t, p-value and BH-FDR remain unmodified. D4 is labeled
`no_difference`, which describes numerical direction only and does not assert
biological equivalence. The reference test still compares all coefficients,
t-statistics, p-values, FDR, tested sets, exclusions and classes. It checks
direction using an independently calculated bound and explicitly asserts the
D4 zero-versus-residue condition; it does not erase the coefficient difference.

The focused R unit test also covers exact zero, positive/negative numerical
residues, genuine positive/negative effects, non-finite values and consistency
of a numerically null effect with the significance class. The exact computed
value defines threshold-equality tests; equivalent model parameterizations
are compared with numeric tolerance rather than assumed bitwise identical.

## Scale-invariant direction follow-up — 2026-12-17

Removed the absolute unit floor from the numerical direction tolerance. The
bound now uses the maximum absolute finite value of each feature's prepared
model row, including values whose group means cancel. Positive rescaling of
both the values and their effect leaves the direction unchanged; genuinely
small continuous effects remain directional. The controlled R validator, the
direct differential R unit test, and 10 focused Python tests passed. No model
coefficient or statistical test value was changed.

### DEqMS local validation - 2026-12-17
R 4.6.0; DEqMS 1.30.0; limma 3.68.5.
PASS: independent official DEqMS contrast, effects, t, p-values, BH-FDR, tested family and classification.
