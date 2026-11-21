"""Assemble the study-specific Results, statistical methods, tables and legends in Word."""

import csv
import json
import re
from pathlib import Path

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

from build_tables import coverage_table, effects_table, forecast_table

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = ROOT / "manuscript" / "Hans_Lanmodulin_Results.docx"


def read_csv(name):
    with (RESULTS / name).open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def value(record, key, digits=2):
    return f"{float(record[key]):.{digits}f}"


def estimate_ci(record, fold=False, digits=2):
    fields = ("fold", "fold_low", "fold_high") if fold else ("mean", "ci_low", "ci_high")
    est, lo, hi = (value(record, key, digits) for key in fields)
    return f"{est} (95% CI {lo} to {hi})"


def style(doc):
    section = doc.sections[0]
    section.page_width, section.page_height = Inches(8.5), Inches(11)
    section.left_margin, section.right_margin = Inches(.85), Inches(.85)
    section.top_margin, section.bottom_margin = Inches(.72), Inches(.66)
    section.header_distance, section.footer_distance = Inches(.32), Inches(.34)
    for name, font, size in [
        ("Normal", "Cambria", 11.5), ("Title", "Cambria", 20),
        ("Heading 1", "Cambria", 18), ("Heading 2", "Cambria", 14),
    ]:
        s = doc.styles[name]
        s.font.name, s.font.size, s.font.color.rgb = font, Pt(size), RGBColor(0, 0, 0)
        s.font.bold = name != "Normal"
        s.font.italic = False
        s.paragraph_format.space_before = Pt(0 if name == "Normal" else 8)
        s.paragraph_format.space_after = Pt(7 if name == "Normal" else 4)
        s.paragraph_format.line_spacing = 1.12
    title_props = doc.styles["Title"].element.get_or_add_pPr()
    border = title_props.find(qn("w:pBdr"))
    if border is not None:
        title_props.remove(border)
    h = section.header.paragraphs[0]
    r = h.add_run("HANS-LANMODULIN     /     WORKBOOK REANALYSIS")
    r.font.name, r.font.size, r.font.color.rgb = "Calibri", Pt(8), RGBColor.from_string("435665")
    footer = section.footer.paragraphs[0]
    footer.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    r = footer.add_run("Analysis of supplied assay summaries     •     ")
    r.font.name, r.font.size = "Calibri", Pt(8)
    page = OxmlElement("w:fldSimple")
    page.set(qn("w:instr"), "PAGE")
    footer._p.append(page)


def note(doc, text):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(6)
    r = p.add_run(text)
    r.italic, r.font.size = True, Pt(10)
    return p


def table(doc, caption, headings, rows, widths):
    p = doc.add_paragraph()
    p.paragraph_format.keep_with_next = True
    p.paragraph_format.space_before = Pt(5)
    p.add_run(caption).bold = True
    t = doc.add_table(rows=0, cols=len(headings))
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    t.autofit = False
    for col, width in zip(t.columns, widths):
        col.width = Inches(width)
    borders = OxmlElement("w:tblBorders")
    for edge in ["top", "bottom", "left", "right", "insideH", "insideV"]:
        line = OxmlElement(f"w:{edge}")
        for k, v in {"val":"single", "sz":"4", "color":"D9D9D9"}.items():
            line.set(qn(f"w:{k}"), v)
        borders.append(line)
    t._tbl.tblPr.append(borders)
    for i, items in enumerate([headings, *rows]):
        row = t.add_row()
        for j, (cell, item, width) in enumerate(zip(row.cells, items, widths)):
            cell.width = Inches(width)
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            p = cell.paragraphs[0]
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.space_before = Pt(4)
            p.paragraph_format.line_spacing = 1.02
            if j > 0:
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            r = p.add_run(str(item))
            r.font.name, r.font.size = "Calibri", Pt(10)
            r.bold = i == 0
            sh = OxmlElement("w:shd")
            sh.set(qn("w:fill"), "D7E4EA" if i == 0 else ("F4F7F8" if i % 2 == 0 else "FFFFFF"))
            cell._tc.get_or_add_tcPr().append(sh)


def main():
    audit = json.loads((RESULTS / "audit.json").read_text())
    effects = {(r["phase"], r["contrast"]): r for r in read_csv("effects.csv")}
    c = {key: row for (phase, key), row in effects.items() if phase == "Confirm"}
    hold = {key: row for (phase, key), row in effects.items() if phase == "Holdout"}
    sens = {r["contrast"]: r for r in read_csv("sensitivity.csv")}
    cond = {(r["variant"], r["compartment"], r["phosphate_group"]): float(r["mean"])
            for r in read_csv("assembly_conditions.csv") if r["phase"] == "Confirm"}
    loading = {(r["variant"], r["ion"]): float(r["mean"]) for r in read_csv("loadings.csv")
               if r["phase"] == "Confirm" and r["matrix"] == "Cell isolate"}
    doc = Document()
    style(doc)
    doc.core_properties.title = "Hans-lanmodulin dimer signal across compartments and Dy/Nd enrichment across variants"
    doc.core_properties.subject = "Reanalysis of supplied assay summaries"
    doc.core_properties.author = ""
    doc.add_heading(doc.core_properties.title, 0)
    note(doc, "Data provenance. These results describe the supplied workbook. The outline reports that the numerical inputs previously carried SIM identifiers. Original assay records are needed to establish their experimental origin.")
    doc.add_heading("Results", 1)
    doc.add_paragraph("The workbook contains 72 dimer-band and 48 metal assay summaries across three series (Table 1). The six confirmation blocks each contain eight assembly conditions and four metal measurements. Each block contributes one paired estimate per contrast.")
    t1 = coverage_table(RESULTS)
    table(doc, t1["title"], ["Series", "Block IDs", "Blocks", "Assembly", "Cellular metal", "Soluble metal"], t1["rows"], [1.35,1.25,.65,1.05,1.25,1.25])
    note(doc, "Assembly and metal columns count condition-level assay summaries. S67T and its paired wild type (WT) appear only in the holdout cellular metal assay.")
    doc.add_heading("Compartment differences in dimer-associated signal", 2)
    low_peri = cond["WT", "Periplasm", "Low"]
    low_cyto = cond["WT", "Cytosol", "Low"]
    hi_peri = cond["WT", "Periplasm", "Higher"]
    hi_cyto = cond["WT", "Cytosol", "Higher"]
    doc.add_paragraph(f"At low external phosphate, the mean WT dimer-associated signal was {low_peri:.2f}% in the periplasm and {low_cyto:.2f}% in the cytosol (Figure 1). The paired difference was {estimate_ci(c['wt_low'])} percentage points. At higher phosphate, the corresponding means were {hi_peri:.2f}% and {hi_cyto:.2f}%, a gap of {estimate_ci(c['wt_higher'])} points. The WT periplasmic signal fell {low_peri - hi_peri:.2f} points across phosphate conditions, while the cytosolic signal fell {low_cyto - hi_cyto:.2f} points (Figure 2).")
    doc.add_heading("Dy/Nd enrichment on recovered protein", 2)
    doc.add_paragraph(f"In low-phosphate periplasmic isolates, the Q88N/R100K-to-WT geometric mean ratio of normalized dysprosium/neodymium (Dy/Nd) enrichment was {estimate_ci(c['cell'], fold=True)} (Figure 3). Both ions contributed. Mean Dy loading rose from {loading['WT','dy']:.3f} to {loading['Q88N/R100K','dy']:.3f} mol/mol recovered protein, while mean Nd loading fell from {loading['WT','nd']:.3f} to {loading['Q88N/R100K','nd']:.3f} mol/mol.")

    doc.add_page_break()
    doc.add_heading("Paired effects across phosphate conditions and assays", 1)
    doc.add_paragraph(f"The WT compartment gap narrowed by {estimate_ci(c['wt_interaction'])} percentage points across phosphate conditions (Figure 2). For Q88N/R100K, the corresponding reduction was {estimate_ci(c['double_interaction'])} points. In soluble competition, the double-mutant/WT enrichment ratio was {estimate_ci(c['soluble'], fold=True)}. Dividing the cellular genotype effect by the soluble effect within block gave a ratio of {estimate_ci(c['cell_minus_soluble'], fold=True)} (Table 2).")
    t2 = effects_table(RESULTS)
    compact = [[r[1],r[0],r[2],f"{r[3]:.2f}",f"{r[4]:.2f} to {r[5]:.2f}"] for r in t2["rows"]]
    table(doc, t2["title"], ["Paired contrast", "Role", "Unit", "Estimate", "95% CI"], compact, [2.90,.85,.55,.95,1.55])
    note(doc, "The compartment gap is periplasm minus cytosol. Change in gap is low minus higher phosphate. pp = percentage points. Metal estimates are geometric mean ratios. All nine intervals are pointwise paired t intervals across six confirmation blocks.")
    doc.add_heading("Consistency across blocks", 2)
    a, b = sens["wt_low"], sens["cell"]
    doc.add_paragraph(f"All six confirmation blocks had positive contrasts for each primary endpoint. Omitting each block in turn yielded WT gap estimates of {value(a,'loo_min')} to {value(a,'loo_max')} points and enrichment ratios of {value(b,'loo_fold_min')} to {value(b,'loo_fold_max')}. Under sign exchangeability, two of 64 sign assignments were as extreme as observed for each endpoint (two-sided P = {a['p_exact']}). With both endpoints treated as one family, Holm-adjusted P = {a['p_holm']} for each, above 0.05. The three pilot blocks gave separate descriptive estimates of {value(effects['Pilot','wt_low'],'mean')} points and {value(effects['Pilot','cell'],'fold')}-fold.")

    doc.add_page_break()
    doc.add_heading("Recorded forecasts for S67T", 1)
    doc.add_paragraph(f"In six holdout blocks, the geometric mean periplasmic S67T/WT enrichment ratio was {estimate_ci(hold['holdout'], fold=True)}. On the log₂ scale, the mean contrast was {estimate_ci(hold['holdout'], digits=3)}. Each model supplied one forecast for S67T and predicted the direction in all six blocks. The augmented forecast was closer in every block (Figure 4).")
    t3 = forecast_table(RESULTS)
    rows = [[name,f"{pred:+.2f}",f"{fold:.2f}",f"{err:.3f}",sign] for name,pred,fold,err,sign in t3["rows"]]
    table(doc,t3["title"],["Model","Forecast (log₂)","Forecast (fold)","Mean absolute error (log₂)","Direction correct"],rows,[1.2,1.3,1.3,1.65,1.35])
    note(doc, f"Mean paired reduction in absolute error (simple minus augmented) was {estimate_ci(hold['error_difference'], digits=3)} log₂ units. The six blocks measure variation for one sequence.")
    doc.add_paragraph("The workbook records forecast locking on 1 November 2026 and unblinding on 20 November 2026 (Pacific time). The listed accession identifies an archive. Verifying prospective timing requires its independently dated contents, the fixed model specifications and the blind key.")
    doc.add_heading("Computational verification", 2)
    quantum = read_csv("quantum_sign_flips.csv")
    diff = max(float(r["absolute_difference_pp"]) for r in read_csv("quantum_interactions.csv"))
    doc.add_paragraph(f"A two-qubit Qiskit {quantum[0]['qiskit_version']} statevector calculation reproduced the six direct WT phosphate interactions to within {diff * 1e15:.1f} × 10⁻¹⁵ percentage points (Figure 5). For each primary endpoint, the all-positive and all-negative sign patterns were the only assignments meeting the observed absolute mean. The unamplified circuit recovered their exact probability of 2/64. Amplitude amplification increased the flag probability over three iterations. The simulated intervals describe sampling of that circuit.")
    doc.add_heading("Scope of the biological interpretation", 2)
    doc.add_paragraph("The band signal measures the fraction of calibrated subunit signal assigned to the dimer band. Interpreting a compartment difference as a shift in native oligomerization requires fraction-purity, recovery, band-assignment and crosslink-response evidence. An amine-reactive crosslinker, if used, could respond differently to the added lysine in R100K.")
    doc.add_paragraph("The cellular metal records cover only periplasmic isolates at low phosphate. Metal delivery, partitioning and protein association can all affect enrichment. These measurements leave unresolved whether phosphate changes cellular Dy/Nd enrichment, which ion accounts for the assembly response under mixed exposure, and whether altered assembly mediates enrichment.")

    doc.add_page_break()
    doc.add_heading("Statistical methods and data provenance", 1)
    doc.add_heading("Assay eligibility and units", 2)
    doc.add_paragraph("Calculations began with the Assembly and Metals input sheets. We used the workbook’s matched culture block as the unit of analysis. The workbook defines each row as a condition-level summary of technical readings. Replicate-level data and the laboratory aggregation record were unavailable. The pilot, confirmation and S67T series were analyzed separately. No reserve block contributed. All 120 populated rows had a unique source ID and four recorded PASS flags. All 192 entered metal concentrations exceeded their corresponding quantification limits.")
    doc.add_heading("Endpoint definitions", 2)
    doc.add_paragraph("Assembly signal (%) was 100D/(D + M), using calibrated, background-subtracted dimer and monomer signals in subunit-equivalent units. Assembly conditions had nominal 1:1 Nd/Dy exposure. Recorded external phosphate in confirmation ranged from 0.095 to 0.106 mM in the low condition and 4.92 to 5.07 mM in the higher condition. We calculated the periplasm–cytosol gap within block, then subtracted the higher-phosphate gap from the low-phosphate gap.")
    doc.add_paragraph("For each metal record, E = (protein-associated Dy/Nd)/(reference-pool Dy/Nd). The reference was the dissolved exposure pool for cellular isolates and the free equilibrium pool for soluble assays. We averaged paired log₂(E variant/E WT) values, then exponentiated the mean and interval limits to base 2. Dividing the concentration of each associated metal by recovered protein concentration gave molar loading.")
    doc.add_heading("Uncertainty and computational checks", 2)
    doc.add_paragraph("Pointwise two-sided 95% intervals used the mean block contrast ± the 0.975 Student t quantile (n − 1 degrees of freedom) × SD/√n, assuming independent blocks and approximately normal contrasts. We enumerated within-block sign flips of each primary contrast under a symmetric null, scored the absolute mean, and applied Holm’s procedure to the two exact P values. For forecasts, we calculated absolute prediction errors within each holdout block before averaging. For Figure 5, we centered and normalized the four WT fractions ordered as low cytosol, low periplasm, higher cytosol and higher periplasm. Two Hadamard gates yielded a signed |11⟩ amplitude, which we multiplied by −200 times the centered vector norm.")
    doc.add_heading("Source records", 2)
    doc.add_paragraph(f"The outline reports identical inputs for 696 numeric entries in an earlier SIM-labeled file. The supplied workbook uses EXP identifiers. The earlier version, original blots, instrument exports, culture crosswalk and independent forecast archive were unavailable for this reanalysis. The source-file SHA-256 recorded in the supplied tables also differs from that of the delivered assay workbook. Of {audit['reconciliation_comparisons']} checked entries, {audit['reconciliation_mismatches']} differed at the comparison precision. The repository records both fingerprints and the cell comparisons. These checks establish numerical agreement. Experimental origin remains unresolved.")

    doc.add_page_break()
    doc.add_heading("Figure legends", 1)
    legend_text = (ROOT / "figures" / "Figure_legends.md").read_text()
    paragraphs = legend_text.strip().split("\n\n")
    note(doc, paragraphs[1])
    legends = [re.fullmatch(r"\*\*(Figure [1-5]\..+?)\*\* (.+)", para) for para in paragraphs[2:]]
    if len(legends) != 5 or not all(legends):
        raise ValueError("Expected five numbered captions in Figure_legends.md")
    for match in legends:
        p = doc.add_paragraph()
        p.paragraph_format.space_before = Pt(3)
        p.paragraph_format.space_after = Pt(4)
        r = p.add_run(match[1] + "  ")
        r.bold = True
        r.font.size = Pt(10.5)
        p.add_run(match[2]).font.size = Pt(10.5)
    OUT.parent.mkdir(exist_ok=True)
    doc.save(OUT)


if __name__ == "__main__":
    main()
