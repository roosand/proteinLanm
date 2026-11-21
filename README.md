# Hans-lanmodulin dimer signal across compartments and Dy/Nd enrichment across variants

Reproducible analysis of the supplied Hans-lanmodulin assembly and metal assay workbooks. The analytical unit is a matched preparation block. Three pilot blocks, six confirmation blocks and six S67T holdout blocks contribute 120 condition-level assay summaries.

**Experimental provenance remains unresolved.** The supplied outline reports that all 696 numerical assay inputs, the quality-control decisions and both forecasts were identical in an earlier workbook carrying SIM identifiers. The current workbook carries EXP identifiers. The original blots, instrument exports, sample-to-culture crosswalk, earlier workbook and independent forecast archive were unavailable for review. Cite the findings as a reanalysis of workbook entries until the original laboratory records establish their origin.

## Manuscript files

- [Results, statistical methods, three editable Word tables and five figure legends](manuscript/Hans_Lanmodulin_Results.docx)
- [Five 600 dpi RGB TIFF figures and five vector PDF editions](figures/) · [Figure legends](figures/Figure_legends.md)
- [Editable Excel tables](tables/manuscript_tables.xlsx) · [Table notes](tables/table_notes.md) · [CSV editions](tables/)

## Main results

| Within-block contrast | Estimate | Pointwise 95% CI |
| --- | ---: | ---: |
| WT periplasm minus cytosol, low external phosphate | 34.89 percentage points | 33.61 to 36.18 |
| Q88N/R100K versus WT, low-phosphate periplasmic Dy/Nd enrichment | 4.03-fold | 3.97 to 4.10 |
| WT compartment gap at low phosphate minus its gap at higher phosphate | 21.79 percentage points | 20.42 to 23.17 |
| Q88N/R100K versus WT, soluble Dy/Nd enrichment | 3.61-fold | 3.41 to 3.81 |
| S67T versus WT, low-phosphate periplasmic Dy/Nd enrichment | 2.24-fold | 2.15 to 2.34 |

The first two contrasts are the workbook-designated primary endpoints. All six confirmation blocks had positive contrasts for each. The exact two-sided sign-flip P value was 0.03125 for each endpoint under sign exchangeability. Treating the endpoints as a family gives a Holm-adjusted P value of 0.0625 for each. The S67T forecasts concern one variant and use a separate block series.

## Reproduce the analysis

From the repository root with Python 3.12 and a shell, run the following commands. Calculations use the two workbooks in this repository. Quantum checks run on a local statevector simulator.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/analyze.py
python scripts/quantum_checks.py
python scripts/make_figures.py
python scripts/build_tables.py
python scripts/build_manuscript.py
```

The build uses the tracked figure captions, the Excel layout in `scripts/assets` and the two original input workbooks. The Word prose and study design correspond to this specific dataset. Regenerate the report from a complete checkout. On Windows, activate the environment with `.venv\Scripts\activate`.

## Calculations and source records

- The assembly percentage is 100 × D/(D + M) using calibrated subunit-equivalent signals. The phosphate interaction subtracts the higher-phosphate periplasm–cytosol gap from the low-phosphate gap. [Assembly summaries](results/assembly.csv) · [Condition estimates](results/assembly_conditions.csv)
- Enrichment divides protein-associated Dy/Nd by the dissolved exposure Dy/Nd in cell isolates or the free equilibrium Dy/Nd in soluble competition. Fold effects back-transform the paired mean log₂ contrast and its t interval. [Metal summaries](results/metals.csv) · [Element-specific loadings](results/loadings.csv)
- The independent unit for inference is the block as defined by the workbook. Each contrast uses eligible matched conditions. The confidence intervals use the sample standard deviation of block contrasts and Student’s t quantile with n − 1 degrees of freedom. [Block contrasts](results/blocks.csv) · [Effect estimates](results/effects.csv) · [Sign-flip tests](results/sensitivity.csv) · [Leave-one-out estimates](results/leave_one_out.csv)
- Qiskit recomputes the WT interaction from the same four assembly values in each block. A second circuit illustrates the sign-flip probability and its amplification. Simulator sampling uses 4,096 shots and a fixed seed for each iteration count. [Circuit contrasts](results/quantum_interactions.csv) · [Circuit probabilities and sample counts](results/quantum_sign_flips.csv)
- All 906 comparisons to workbook results or manuscript table entries agreed at the checked precision. The source-file SHA-256 recorded in the supplied manuscript tables differs from the SHA-256 of the supplied assay workbook. [Input fingerprints](data/SOURCES.md) · [Audit summary](results/audit.json) · [Cell comparisons](results/reconciliation.csv)

For biological context, the metal-dependent oligomerization of purified Hans-lanmodulin was characterized by Mattocks and colleagues. [Nature, 2023](https://doi.org/10.1038/s41586-023-05945-5)
