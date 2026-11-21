# Supplied materials

| File | Role in this analysis | SHA-256 of the supplied file |
| --- | --- | --- |
| R15_Lanmodulin_Validated_Results.xlsx | Assay-level source. Assembly, Metals and Prediction lock supply the observations and forecasts. Results and Block contrasts are comparison targets. | `71858027d3a36e2960c4c738d9e333ec0950ae3c822524c1212ba5bbf8901279` |
| Frontiers_Lanmodulin_Tables.xlsx | Reference for reconciliation of manuscript values. | `6eeacb8e27c7a8293d27caef137969088f65f5194881d96e614c25ef3574729c` |
| Frontiers_Lanmodulin_Outline.docx | Source for the reported SIM-to-EXP identifier history and the manuscript design. | `1debac0009cfd35f82ada0df6729c0e9084b8ffce07b27825c2547338fe31892` |
| Frontiers_Lanmodulin_Figures_600dpi.zip | Visual reference for the five requested figures. | `3aece993602ac5e8829dbd6b8eb902a89345a5cb91dc81e00f1073f61dfa2a9f` |

The two XLSX files included here are byte-for-byte copies of the supplied workbooks. All analytical outputs are rebuilt from them. The outline and original figures served as references during manuscript development. The figures in this repository were redrawn from the recalculated results.

Cell A30 of the original tables workbook’s “Block calculations” sheet cites `208419a469211d2f2a04e8d5419c689cfe7aa17f9840e3b8e095c5bf627f9c36` as the assay workbook’s SHA-256. This differs from the delivered file’s hash above. Numerical agreement is documented in [the reconciliation file](../results/reconciliation.csv). The reason for the binary difference is unknown. Both this discrepancy and the earlier identifiers matter when tracing the data to laboratory records.

The forecast archive field contains the accession `EXP-SHA256-20261121-0001`. The accession and dates are workbook entries. Independent verification of a prospective test requires the separately dated model archive and blind key.
