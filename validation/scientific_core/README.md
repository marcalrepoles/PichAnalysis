# Independent scientific-core validation

Run only this focused suite from the repository root:

```powershell
$env:PYTHONPATH = 'src'
python -m pytest -q validation/scientific_core/test_import_equivalence.py
Rscript validation/scientific_core/reference_validation.R
```

Use the project's `.venv/Scripts/python.exe` if the global Python does not have
the project's dependencies. If `Rscript` is not on `PATH`, invoke the existing
installation by its absolute path. Missing R packages are reported as `NOT RUN`;
this suite never installs them.

`fixtures/controlled.csv`, `.tsv` and `.xlsx` contain the same observations in
different column orders. The expected matrix in the Python test is written
independently of the importer. The R script uses separate arithmetic and direct
calls to base R, MsCoreUtils and limma. It does not source the application's R
test helpers. A reference limma design with two group columns and an explicit
contrast is compared with the application's direct A-minus-B coefficient.

Discrete outcomes must agree exactly. Numeric checks use `abs(actual-expected)
<= 1e-10 + 1e-8*abs(expected)` for independently fitted values, and 1e-12
absolute error for small arithmetic fixtures. These thresholds accommodate
floating-point order of operations while being much smaller than the FDR and
effect classification boundaries. Boundary cases check equality with the
threshold and values on both sides; the tested BH family is verified separately.

Direction labels use a separate *computational* zero bound:
`16 * .Machine$double.eps * max(abs(finite prepared values))`
per feature, with zero tolerance for a row with no finite values. This is a
roundoff allowance at the effective data scale, including cancellation in
group means; it is not an effect-size or biological
equivalence threshold. Coefficients, test statistics, p-values and BH-FDR are
never rounded or changed by it. A `no_difference` label means only that the
estimated direction cannot be distinguished from numerical zero at this
precision. When testing equality at an effect or FDR boundary, the exact
PichAnalysis computed value defines the boundary; separately fitted reference
values are compared using the stated numeric tolerance.

The runner prints R and relevant package versions. Record its stdout alongside
the Python and platform versions in any validation report. This focused suite
does not benchmark real-world sensitivity or validate upstream peptide calling.
