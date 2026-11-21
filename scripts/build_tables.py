"""Build three manuscript tables from the assay analysis using the Python standard library."""

import argparse
import csv
from collections import Counter
from math import isfinite
from pathlib import Path
from tempfile import NamedTemporaryFile
from xml.etree import ElementTree as ET
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
LAYOUT = ROOT / "scripts" / "assets" / "manuscript_tables.layout.xlsx"
XLS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def read_rows(results, name):
    with (results / f"{name}.csv").open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def estimate(row, field):
    number = float(row[field])
    if not isfinite(number):
        raise ValueError(f"Missing or nonfinite {field} for {row}")
    return number


def coverage_table(results):
    coverage = {r["phase"]: r for r in read_rows(results, "coverage")}
    blocks = read_rows(results, "blocks")
    matrix_counts = Counter((r["phase"], r["matrix"]) for r in read_rows(results, "metals"))
    rows = []
    for phase, display in [("Pilot", "Pilot"), ("Confirm", "Confirmation"), ("Holdout", "S67T holdout")]:
        record = coverage[phase]
        ids = sorted({r["block"] for r in blocks if r["phase"] == phase})
        cell, soluble = (matrix_counts[phase, k] for k in ("Cell isolate", "Soluble"))
        if len(ids) != int(record["n_blocks"]) or cell + soluble != int(record["n_metals"]):
            raise ValueError(f"Block or metal assay count mismatch for {phase}")
        # List every ID if block numbering ever becomes discontinuous.
        contiguous = [int(block[1:]) for block in ids] == list(range(int(ids[0][1:]), int(ids[-1][1:]) + 1))
        span = f"{ids[0]}–{ids[-1]}" if contiguous and len(ids) > 1 else ", ".join(ids)
        rows.append([display, span, len(ids), int(record["n_assembly"]), cell, soluble])
    totals = [sum(row[col] for row in rows) for col in range(2, 6)]
    rows.append(["All series", "", *totals])
    assembly = [r for r in read_rows(results, "assembly") if r["phase"] == "Confirm"]
    phosphate = {
        group: [estimate(r, "phosphate_mM") for r in assembly if r["phosphate_group"] == group]
        for group in ("Low", "Higher")
    }
    assembly_qualified = sum(int(r["qualified_assembly"]) for r in coverage.values())
    metals_qualified = sum(int(r["qualified_metals"]) for r in coverage.values())
    notes = [
        "Each record summarizes an assay condition within a matched block. The pilot and confirmation series compared wild type with Q88N/R100K. The holdout series compared wild type with S67T.",
        f"Assembly crossed genotype, compartment and phosphate. Confirmatory external phosphate ranged from {min(phosphate['Low']):.3f} to {max(phosphate['Low']):.3f} mM (low) and {min(phosphate['Higher']):.2f} to {max(phosphate['Higher']):.2f} mM (higher). Cellular metal assays used low-phosphate periplasmic isolates.",
        f"The workbook classified {assembly_qualified}/{totals[1]} assembly and {metals_qualified}/{totals[2] + totals[3]} metal records as qualified. Eligibility required four recorded control flags to pass. Each metal concentration had to exceed its corresponding quantification limit.",
        "Counts come from the Assembly and Metals sheets of R15_Lanmodulin_Validated_Results.xlsx. Independent verification of laboratory provenance requires the corresponding blot images, instrument exports and culture records.",
    ]
    return {
        "file": "table_1_coverage", "title": "Table 1. Matched blocks and assay coverage",
        "headers": ["Series", "Block IDs", "Blocks", "Assembly records", "Cellular metal records", "Soluble metal records"],
        "rows": rows, "notes": notes,
    }


def effects_table(results):
    effects = {r["contrast"]: r for r in read_rows(results, "effects") if r["phase"] == "Confirm"}
    stats = {r["contrast"]: r for r in read_rows(results, "sensitivity")}
    definitions = [
        ("Primary", "WT compartment gap at low phosphate", "wt_low", "pp"),
        ("Primary", "Cellular enrichment, double mutant / WT", "cell", "fold"),
        ("Secondary", "WT compartment gap at higher phosphate", "wt_higher", "pp"),
        ("Secondary", "WT change in compartment gap", "wt_interaction", "pp"),
        ("Secondary", "Double-mutant gap at low phosphate", "double_low", "pp"),
        ("Secondary", "Double-mutant gap at higher phosphate", "double_higher", "pp"),
        ("Secondary", "Double-mutant change in gap", "double_interaction", "pp"),
        ("Secondary", "Soluble enrichment, double mutant / WT", "soluble", "fold"),
        ("Secondary", "Genotype enrichment ratio, cellular / soluble", "cell_minus_soluble", "fold"),
    ]
    rows = []
    for role, name, key, unit in definitions:
        row = effects[key]
        cols = ("fold", "fold_low", "fold_high") if unit == "fold" else ("mean", "ci_low", "ci_high")
        rows.append([role, name, unit, *(estimate(row, col) for col in cols)])
    counts = {int(effects[key]["n"]) for _, _, key, _ in definitions}
    if len(counts) != 1:
        raise ValueError("The planned paired contrasts use different numbers of confirmation blocks")
    n = counts.pop()
    p1, p2 = (stats[k] for k in ("wt_low", "cell"))
    notes = [
        f"Estimates use {n} matched confirmation blocks. WT denotes wild type. The double mutant is Q88N/R100K. Confidence limits are pointwise, two-sided Student t limits with {n - 1} degrees of freedom.",
        "The compartment gap is the periplasmic minus cytosolic percentage of subunit-equivalent signal in the dimer band. Change in gap subtracts the higher-phosphate gap from the low-phosphate gap. pp denotes percentage points.",
        "Enrichment is protein-associated Dy/Nd divided by dissolved external Dy/Nd in cellular assays or free equilibrium Dy/Nd in soluble assays. Fold estimates and limits back-transform the mean paired log₂ ratio and its interval.",
        f"Two-sided exact sign-flip P values under sign exchangeability were {float(p1['p_exact']):.5f} for the WT gap and {float(p2['p_exact']):.5f} for cellular enrichment. Holm adjustment across these two tests gave {float(p1['p_holm']):.4f} and {float(p2['p_holm']):.4f}, respectively.",
    ]
    return {
        "file": "table_2_effects", "title": "Table 2. Paired effects on dimer signal and Dy/Nd enrichment",
        "headers": ["Role", "Paired contrast", "Unit", "Estimate", "95% CI lower", "95% CI upper"],
        "rows": rows, "notes": notes,
    }


def forecast_table(results):
    rows = []
    effects = {r["contrast"]: r for r in read_rows(results, "effects") if r["phase"] == "Holdout"}
    forecasts = {r["model"]: estimate(r, "prediction") for r in read_rows(results, "forecasts")}
    blocks = [r for r in read_rows(results, "blocks") if r["phase"] == "Holdout"]
    for label in ("Simple", "Augmented"):
        prediction = forecasts[label]
        error = effects[f"{label.lower()}_error"]
        correct = sum(int(estimate(row, f"{label.lower()}_correct")) for row in blocks)
        rows.append([label, prediction, 2 ** prediction, estimate(error, "mean"), f"{correct}/{int(error['n'])}"])
    obs, delta = effects["holdout"], effects["error_difference"]
    notes = [
        f"In {int(obs['n'])} paired holdout blocks, the mean observed S67T/WT log₂ enrichment ratio was {float(obs['mean']):.3f} (95% CI {float(obs['ci_low']):.3f} to {float(obs['ci_high']):.3f}), equivalent to {float(obs['fold']):.2f}-fold enrichment ({float(obs['fold_low']):.2f} to {float(obs['fold_high']):.2f}).",
        f"Mean absolute error (MAE) averages the absolute difference between the observed log₂ ratio and the recorded forecast. The mean paired reduction in error (simple minus augmented) was {float(delta['mean']):.3f} log₂ units (95% CI {float(delta['ci_low']):.3f} to {float(delta['ci_high']):.3f}).",
        "Both models supplied one signed forecast for the same sequence, S67T. Each forecast was scored against all paired blocks in low-phosphate periplasmic isolates. Intervals describe variation across blocks for this variant.",
        "The Prediction lock sheet records a lock on 1 November 2026 and unblinding on 20 November 2026. Independent verification of prospective timing requires a separately timestamped model archive and blind key.",
    ]
    return {
        "file": "table_3_forecasts", "title": "Table 3. Forecasts of S67T enrichment relative to wild type",
        "headers": ["Forecast model", "Forecast (log₂ ratio)", "Forecast (fold)", "MAE (log₂ units)", "Direction correct (n/N)"],
        "rows": rows, "notes": notes,
    }


def table_cells(table):
    """Place scientific values into the three fixed, formatted manuscript layouts."""
    cells = {"A2": table["title"]}
    for i, row in enumerate([table["headers"], *table["rows"]], start=4):
        for j, val in enumerate(row):
            cells[f"{chr(65 + j)}{i}"] = val
    for i, note in enumerate(table["notes"], start=6 + len(table["rows"])):
        cells[f"A{i}"] = note
    return cells


def populate_sheet(xml, values):
    """Fill existing formatted cells while preserving row sizes and merged notes."""
    tree = ET.fromstring(xml)
    properties = ET.Element(XLS + "sheetPr")
    ET.SubElement(properties, XLS + "pageSetUpPr", fitToPage="1")
    tree.insert(0, properties)
    ET.SubElement(tree, XLS + "pageSetup", orientation="landscape", paperSize="9", fitToWidth="1", fitToHeight="1")
    cells = {c.attrib["r"]: c for c in tree.iter(XLS + "c")}
    for address, value in values.items():
        cell = cells[address]
        for child in list(cell):
            cell.remove(child)
        if isinstance(value, str):
            cell.set("t", "inlineStr")
            ET.SubElement(ET.SubElement(cell, XLS + "is"), XLS + "t").text = value
        else:
            cell.set("t", "n")
            ET.SubElement(cell, XLS + "v").text = str(value)
    return ET.tostring(tree, encoding="utf-8", xml_declaration=True)


def write_workbook(tables, path):
    values = {f"xl/worksheets/sheet{i}.xml": table_cells(t) for i, t in enumerate(tables, start=1)}
    with NamedTemporaryFile(dir=path.parent, suffix=".xlsx", delete=False) as tmp:
        staged = Path(tmp.name)
    try:
        with ZipFile(LAYOUT) as original, ZipFile(staged, "w") as output:
            for entry in original.infolist():
                blob = original.read(entry.filename)
                if entry.filename in values:
                    blob = populate_sheet(blob, values[entry.filename])
                output.writestr(entry, blob)
        staged.replace(path)
    finally:
        staged.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=ROOT / "results")
    parser.add_argument("--output", type=Path, default=ROOT / "tables")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    tables = [factory(args.results) for factory in (coverage_table, effects_table, forecast_table)]
    write_workbook(tables, args.output / "manuscript_tables.xlsx")
    notes = []
    for table in tables:
        with (args.output / f"{table['file']}.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(table["headers"])
            writer.writerows(table["rows"])
        notes += [f"## {table['title']}", "", *[n + "\n" for n in table["notes"]]]
    (args.output / "table_notes.md").write_text("\n".join(notes), encoding="utf-8")


if __name__ == "__main__":
    main()
