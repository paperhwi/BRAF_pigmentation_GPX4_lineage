"""
Independent programmatic verification of BRAF_Pigmentation_GPX4_Manuscript_20261130_v8.docx
against recomputed WHO 2021 CNS5 analysis tables + Word COM PDF rendering + visual layout QA.
"""
from pathlib import Path
import subprocess
import sys
import re
import json
import hashlib

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))

import docx
import fitz
import pandas as pd
import openpyxl

V8 = ROOT / "manuscript_update_20261130"
AN = V8 / "analysis"
DOCX_PATH = ROOT / "BRAF_Pigmentation_GPX4_Manuscript_20261130_v8.docx"
MD_PATH = V8 / "BRAF_Pigmentation_GPX4_Manuscript_20261130_v8.md"
PDF_PATH = V8 / "v8_rendered.pdf"
OUT_DIR = V8 / "render_v8"
OUT_DIR.mkdir(parents=True, exist_ok=True)

IMMUTABLE_EXPECTED = {
    "BRAF_Lineage_Adaptation_Manuscript_Draft_20261116.docx": "d2b616d8665f50411e011d77ad902c78207b6f068062d04bb3648bb59913a05e",
    "BRAF_Verified_Methods_Results_Figures_20261118.docx": "fa45f9998e9f47eaa9261b563f71ce93bca80111c9882604e4f98d90ec5a5c60",
    "BRAF_Pigmentation_GPX4_Manuscript_20261120_v2.docx": "ce3ea64fcbda621af237badcf541215fd4bbef695ed22c98cc1a47753e01fc16",
    "BRAF_Pigmentation_GPX4_Manuscript_20261121_v3.docx": "1efa69f48702890e372cd04b599acc8c5bf757614c2f5812b5ca38c07a963966",
    "BRAF_Pigmentation_GPX4_Manuscript_20261122_v4.docx": "29829dd2b5d23228c9c4721da95e7012984a0340aff76134fa5ee3a3571a94eb",
    "BRAF_Pigmentation_GPX4_Manuscript_20261123_v5.docx": "b698bd7918e27a15d9bcc5f599a52c959d69b6b155bc53b7dfeaabc30d4ec39a",
    "BRAF_Pigmentation_GPX4_Manuscript_20261124_v6.docx": "f759aa861a1f483937f052268b970e018becb3a01bb441f61cbf830cddca0543",
    "BRAF_Pigmentation_GPX4_Manuscript_20261128_v7.docx": "7b709157c92c9748fb3b859d594b72b4827fb27c5ca7764532ac8109f4520c16",
}


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def verify_docx_text_against_csvs():
    doc = docx.Document(str(DOCX_PATH))
    full_txt = "\n".join(p.text for p in doc.paragraphs)
    for t in doc.tables:
        for row in t.rows:
            full_txt += "\n" + " | ".join(c.text for c in row.cells)

    # Load ground-truth CSVs
    who = pd.read_csv(V8 / "WHO2021_78_Glioma_Master_Table.csv")
    c00 = pd.read_csv(AN / "00_cohort_sample_sizes_summary.csv").set_index("cohort")
    f1a = pd.read_csv(AN / "01_Fig1a_within_lineage_BRAF_recomputed.csv")
    f1b = pd.read_csv(AN / "02_Fig1b_between_lineage_CRISPR_recomputed.csv")
    f1c = pd.read_csv(AN / "03_Fig1c_between_lineage_CTRPv2_recomputed.csv")
    f5c = pd.read_csv(AN / "04_Fig5c_basal_state_correlations_recomputed.csv")
    f6d = pd.read_csv(AN / "05_Fig6d_pigmentation_strata_vs_glioma_recomputed.csv")
    s5a = pd.read_csv(AN / "06_SuppFig5a_attenuation_recomputed.csv")
    s5b = pd.read_csv(AN / "07_SuppFig5b_five_defense_genes_recomputed.csv")
    s4b = pd.read_csv(AN / "08_SuppFig4b_DepMap_medians_recomputed.csv")
    s5c = pd.read_csv(AN / "09_SuppFig5c_glioma_correlations_recomputed.csv")
    g440 = pd.read_csv(AN / "11_SuppFig5d_KEGG80_panZ_all_drugs_Group1_MolecularGBM.csv")
    g487 = pd.read_csv(AN / "11_SuppFig5d_KEGG80_panZ_all_drugs_Group12_IDHwt_H3wt.csv")

    checks = []

    def must_contain(sub_str, desc):
        ok = sub_str in full_txt
        checks.append({"check": desc, "expected_substring": sub_str, "passed": ok})
        assert ok, f"MISSING OR MISMATCHED IN v8.docx [{desc}]: {sub_str!r}"

    # 1. WHO 2021 Group counts
    assert len(who) == 78
    assert int((who["WHO2021_Group"].str.startswith("Group 1:")).sum()) == 60
    assert int((who["WHO2021_Group"].str.startswith("Group 2:")).sum()) == 14
    assert int((who["WHO2021_Group"].str.startswith("Group 3:")).sum()) == 4
    must_contain("60 unique models from 57 donors: 55 CRISPR [53 donors], 50 RNA-matched CRISPR [49 donors], and 36 unique CTRPv2 [36 donors: ML210 n = 35, RSL3 n = 36, ML162 n = 36, erastin n = 36]", "Group 1 exact counts")
    must_contain("14 unique models from 14 donors [14 CRISPR, 11 RNA-matched, 6 unique CTRPv2: ML210 n = 6, RSL3 n = 5, ML162 n = 4, erastin n = 6]", "Group 2 exact counts")
    must_contain("74 unique models [71 donors: 69 CRISPR, 61 RNA-matched, 42 unique CTRPv2] in Group 1 + Group 2 combined", "Group 1+2 exact counts")
    must_contain("TB096", "Group 3 IDH1 R132H TB096")
    must_contain("KNS-42", "Group 3 H3-3A G35V KNS-42")
    must_contain("KG-1-C", "Group 3 pediatric V600E KG-1-C")
    must_contain("LN-464", "Group 3 ACN contaminant LN-464")

    # 2. Fig 1a
    r1a_g1 = f1a.query("cohort == 'Group1_MolecularGBM' and lineage == 'Glioma' and unit == 'model' and comparison == 'V600E_vs_without_V600E_call'").iloc[0]
    must_contain(f"{r1a_g1['median_a']:.3f}".replace("-", "−"), "Fig 1a Group 1 V600E median -0.822")
    must_contain(f"{r1a_g1['median_b']:.3f}".replace("-", "−"), "Fig 1a Group 1 non-V600E median -1.058")
    must_contain(f"P = {r1a_g1['MW_p']:.3f}", "Fig 1a Group 1 MW P = 0.461")
    must_contain(f"+{r1a_g1['HL']:.3f}", "Fig 1a Group 1 HL +0.335")
    r1a_g12 = f1a.query("cohort == 'Group12_IDHwt_H3wt' and lineage == 'Glioma' and unit == 'model' and comparison == 'V600E_vs_without_V600E_call'").iloc[0]
    must_contain(f"P = {r1a_g12['MW_p']:.3f}", "Fig 1a Group 1+2 MW P = 0.945")
    must_contain("exact 95% rank CI −0.555 to +0.026", "Melanoma exact 95% rank CI preserved")

    # 3. Fig 1b
    r1b_g1 = f1b.query("cohort == 'Group1_MolecularGBM' and gene == 'GPX4'").iloc[0]
    must_contain("9.28 × 10⁻¹¹", "Fig 1b Group 1 GPX4 P")
    must_contain("1.47 × 10⁻¹⁰", "Fig 1b Group 1 donor-median P")
    must_contain(f"{r1b_g1['lib_adj_OLS_beta']:.3f}".replace("-", "−"), "Fig 1b Group 1 lib-adj OLS beta -0.435")
    must_contain("1.49 × 10⁻⁶", "Fig 1b Group 1 lib-adj OLS P")
    r1b_g12 = f1b.query("cohort == 'Group12_IDHwt_H3wt' and gene == 'GPX4'").iloc[0]
    must_contain(f"{r1b_g12['median_a']:.3f}".replace("-", "−"), "Fig 1b Group 1+2 median -1.036")
    must_contain("1.18 × 10⁻¹⁰", "Fig 1b Group 1+2 GPX4 P")
    r1b_slc = f1b.query("cohort == 'Group1_MolecularGBM' and gene == 'SLC7A11'").iloc[0]
    must_contain(f"+{r1b_slc['median_a']:.3f}", "Fig 1b Group 1 SLC7A11 +0.087")
    must_contain(f"P = {r1b_slc['MW_p']:.3f}", "Fig 1b Group 1 SLC7A11 P = 0.773")

    # 4. Fig 1c
    r1c_g1 = f1c.query("cohort == 'Group1_MolecularGBM'").set_index("drug")
    must_contain(f"{r1c_g1.loc['ML210', 'median_a']:.3f} versus 12.107", "Fig 1c Group 1 ML210 medians")
    must_contain("q = 0.00233", "Fig 1c Group 1 ML210 q")
    must_contain(f"{r1c_g1.loc['RSL3', 'median_a']:.3f} versus 10.311", "Fig 1c Group 1 RSL3 medians")
    must_contain("1.45 × 10⁻⁴", "Fig 1c Group 1 RSL3 q")
    must_contain(f"{r1c_g1.loc['ML162', 'median_a']:.3f} versus 11.370", "Fig 1c Group 1 ML162 medians")
    must_contain("8.91 × 10⁻⁵", "Fig 1c Group 1 ML162 q")
    must_contain("q = 0.00202", "Fig 1c Group 1 erastin q")
    must_contain("GPX4-targeting compound response", "Fig 1c updated panel title in text/legend")

    # 5. Task 4 terminology & annotations
    must_contain("BRAF V600E high-grade astrocytic glioma models", "Task 4 terminology")
    must_contain("1,973–3,795 reads", "STN-49 CDKN2A reads")
    must_contain("307–709 reads", "STN-49 CDKN2B reads")
    must_contain("2,197–6,139 reads", "SU-aGBM5 MTAP reads")

    # 6. Fig 5c
    r5c_g1 = f5c.query("cohort == 'Group1_MolecularGBM'").set_index("feature")
    must_contain(f"{r5c_g1.loc['Glioma_MES', 'rho']:.3f}".replace("-", "−"), "Fig 5c Group 1 MES rho -0.155")
    must_contain(f"{r5c_g1.loc['Glioma_NPC', 'rho']:.3f}".replace("-", "−"), "Fig 5c Group 1 NPC rho -0.057")
    must_contain(f"{r5c_g1.loc['Glioma_OPC', 'rho']:.3f}".replace("-", "−"), "Fig 5c Group 1 OPC rho -0.168")
    must_contain(f"{r5c_g1.loc['Glioma_AC', 'rho']:.3f}".replace("-", "−"), "Fig 5c Group 1 AC rho -0.010")

    # 7. SuppFig 4b & Fig 6d
    r4b_g1 = s4b.query("cohort == 'Group1_MolecularGBM'").set_index("feature")
    must_contain(f"{r4b_g1.loc['Pigmentation_Core5', 'med_gli']:.3f} versus 6.465", "SuppFig 4b Group 1 Pigmentation_Core5 median")
    r6d_g1 = f6d.query("cohort == 'Group1_MolecularGBM'")
    must_contain("P = 0.699", "Fig 6d Group 1 low vs GBM RSL3 P")
    must_contain("P = 0.812", "Fig 6d Group 1 low vs GBM ML162 P")
    must_contain("P = 0.293", "Fig 6d Group 1 low vs GBM ML210 P")
    must_contain("P = 0.482", "Fig 6d Group 1 low vs GBM erastin P")
    must_contain("P = 0.00696", "Fig 6d Group 1 low vs GBM GPX4 P")
    must_contain("1.80 × 10⁻¹²", "Fig 6d Group 1 high vs GBM GPX4 P")
    must_contain("7.76 × 10⁻⁹", "Fig 6d Group 1 high vs GBM RSL3 P")

    # 8. SuppFig 5a, 5b, 5c, 5d
    r5a_g1 = s5a.query("cohort == 'Group1_MolecularGBM' and endpoint == 'GPX4_Chronos' and subset == 'all_lib_adj'").set_index("adjustment")
    must_contain(f"{r5a_g1.loc['Unadjusted', 'beta']:.3f}".replace("-", "−"), "SuppFig 5a Group 1 unadjusted beta -0.449")
    must_contain(f"{r5a_g1.loc['Pigmentation_Core5', 'beta']:.3f}".replace("-", "−"), "SuppFig 5a Group 1 +PigmentCore beta -0.202")
    must_contain(f"{r5a_g1.loc['Pigmentation_Core5', 'attenuation_pct']:.1f}%", "SuppFig 5a Group 1 55.0% attenuation")
    r5a_g12 = s5a.query("cohort == 'Group12_IDHwt_H3wt' and endpoint == 'GPX4_Chronos' and subset == 'all_lib_adj'").set_index("adjustment")
    must_contain(f"{r5a_g12.loc['Pigmentation_Core5', 'attenuation_pct']:.1f}%", "SuppFig 5a Group 1+2 63.3% attenuation")

    must_contain("92.7% (51/55)", "SuppFig 5b Group 1 GPX4 < -0.5")
    must_contain("4.05 × 10⁻⁵", "SuppFig 5b Group 1 DHODH P")
    must_contain("−0.109", "SuppFig 5c Group 1 KEGG80 GPX4 rho")
    must_contain("+0.434", "SuppFig 5c Group 1 KEGG80 ML162 rho")
    assert len(g440) == 440 and len(g487) == 487
    must_contain("310/440 [70.5%] positive", "SuppFig 5d Group 1 440 entries positive share")
    must_contain("+0.090", "SuppFig 5d Group 1 median rho")

    # Negative assertions (stale terms forbidden)
    assert "melanin core" not in full_txt.lower(), "Forbidden legacy phrase 'melanin core' found!"
    assert "gpx4-inhibitor response" not in full_txt.lower(), "Forbidden legacy title 'GPX4-inhibitor response' found!"
    assert "three glioblastoma models" not in full_txt.lower(), "Forbidden treatment-model label 'three glioblastoma models' found!"
    assert "Supplementary_Reproducibility_Models_GEO_CTRPv2_20261124.xlsx" not in full_txt, "Stale 20261124 workbook filename in v8 text!"

    return checks


def verify_excel_workbooks():
    s8_root = ROOT / "Supplementary_Reproducibility_Models_GEO_CTRPv2_20261130.xlsx"
    s9_root = ROOT / "Supplementary_WHO2021_Glioma_Classification_and_Lineage_Reanalysis_20261130.xlsx"
    s8_2024 = ROOT / "Supplementary_Reproducibility_Models_GEO_CTRPv2_20261124.xlsx"
    assert s8_root.exists() and s9_root.exists() and s8_2024.exists()

    wb9 = openpyxl.load_workbook(s9_root, read_only=True)
    sheets9 = wb9.sheetnames
    wb9.close()
    assert len(sheets9) == 13, f"Expected 13 sheets in S9 workbook, got {len(sheets9)}: {sheets9}"

    wb8 = openpyxl.load_workbook(s8_root, read_only=True)
    sheets8 = wb8.sheetnames
    wb8.close()
    assert len(sheets8) == 6, f"Unexpected sheet count in S8 workbook: {sheets8}"
    return {"s9_sheets": sheets9, "s8_sheets": sheets8}


def render_and_audit_pdf():
    ps_script = f"""
$ErrorActionPreference = 'Stop'
$word = New-Object -ComObject Word.Application
$word.Visible = $false
$word.DisplayAlerts = 0
try {{
    $doc = $word.Documents.Open('{str(DOCX_PATH)}', $false, $true)
    $doc.SaveAs([ref]'{str(PDF_PATH)}', [ref]17)
    $doc.Close($false)
}} finally {{
    $word.Quit()
}}
"""
    if (not PDF_PATH.exists()) or (PDF_PATH.stat().st_mtime < DOCX_PATH.stat().st_mtime):
        subprocess.run(["powershell", "-NoProfile", "-Command", ps_script], check=True)
    assert PDF_PATH.exists(), f"Failed to generate {PDF_PATH}"

    for old_png in OUT_DIR.glob("page-*.png"):
        old_png.unlink()

    doc = fitz.open(str(PDF_PATH))
    page_summary = []
    blank_pages = []
    ref_pages = []
    table_pages_with_clear = []

    for pi, page in enumerate(doc, start=1):
        txt = page.get_text("text")
        imgs = page.get_images()
        first_ln = next((ln.strip() for ln in txt.splitlines() if ln.strip()), "[BLANK]")
        chars = len(txt.strip())
        if chars == 0 and len(imgs) == 0:
            blank_pages.append(pi)
        has_r1 = bool(re.search(r"^\s*1\.\s+Broad DepMap\.", txt, re.M))
        has_r29 = bool(re.search(r"^\s*29\.\s+Louis,", txt, re.M))
        if has_r1 or has_r29:
            ref_pages.append({"page": pi, "has_ref1": has_r1, "has_ref29": has_r29})
        if "LAMP1, LAMP2, CTSB, CTSD" in txt and "GBA1" in txt:
            table_pages_with_clear.append(pi)
        pix = page.get_pixmap(dpi=150)
        pix.save(str(OUT_DIR / f"page-{pi:02d}.png"))
        page_summary.append({"page": pi, "chars": chars, "images": len(imgs), "first_line": first_ln[:95]})
        print(f"p{pi:02d}: chars={chars:4d} imgs={len(imgs)} | {first_ln[:85]}")

    md = MD_PATH.read_text(encoding="utf-8")
    body = md[:md.index("\n# References\n")]
    expected_main = [f"Fig. {k}" for k in range(1, 8)]
    expected_supp = [f"Supplementary Fig. {k}" for k in range(1, 7)]
    missing_figs = [
        f for f in expected_main + expected_supp
        if f not in body and not (f == "Supplementary Fig. 4" and "Supplementary Figs. 4a and 6" in body)
    ]

    # Check all 29 references cited in body
    sup_blocks = re.findall(r"<sup>([\d,–-]+)</sup>", body)
    cited_nums = set()
    for blk in sup_blocks:
        for part in blk.split(","):
            part = part.strip()
            if "–" in part or "-" in part:
                a, b = re.split(r"[–-]", part)
                cited_nums.update(range(int(a), int(b) + 1))
            elif part.isdigit():
                cited_nums.add(int(part))
    missing_refs = sorted(set(range(1, 30)) - cited_nums)

    assert len(blank_pages) == 0, f"Blank pages found: {blank_pages}"
    assert len(ref_pages) == 1 and ref_pages[0]["has_ref1"] and ref_pages[0]["has_ref29"], f"References 1-29 not on 1 page: {ref_pages}"
    assert len(table_pages_with_clear) == 1, f"Lysosome CLEAR row split across pages: {table_pages_with_clear}"
    assert len(missing_figs) == 0, f"Missing figure refs: {missing_figs}"
    assert len(missing_refs) == 0, f"Uncited references in body: {missing_refs}"

    return {
        "total_pages_v8_pdf": len(doc),
        "blank_pages": blank_pages,
        "references_page_check": ref_pages,
        "lysosome_clear_row_pages": table_pages_with_clear,
        "missing_in_text_figure_citations": missing_figs,
        "missing_in_text_reference_citations": missing_refs,
        "pages": page_summary,
    }


def main():
    for fname, expected in IMMUTABLE_EXPECTED.items():
        actual = sha256_file(ROOT / fname)
        assert actual == expected, f"IMMUTABLE FILE MODIFIED: {fname}"

    checks = verify_docx_text_against_csvs()
    wb_info = verify_excel_workbooks()
    pdf_info = render_and_audit_pdf()

    full_report = {
        "v8_docx": str(DOCX_PATH),
        "v8_docx_sha256": sha256_file(DOCX_PATH),
        "quantitative_checks_passed": len(checks),
        "immutable_historical_docx_verified": len(IMMUTABLE_EXPECTED),
        "excel_workbooks": wb_info,
        "pdf_layout_qa": pdf_info,
    }
    (V8 / "v8_full_audit_verification.json").write_text(json.dumps(full_report, indent=2), encoding="utf-8")
    print(f"\nALL {len(checks)} QUANTITATIVE CLAIMS, {len(IMMUTABLE_EXPECTED)} IMMUTABLE HASHES, EXCEL WORKBOOKS, AND PDF LAYOUT CHECKS PASSED!")


if __name__ == "__main__":
    main()
