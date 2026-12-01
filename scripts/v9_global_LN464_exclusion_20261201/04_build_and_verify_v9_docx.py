"""
Step 4 (v9, 2026-12-01):
Build BRAF_Pigmentation_GPX4_Manuscript_20261201_v9.docx from
BRAF_Pigmentation_GPX4_Manuscript_20261201_v9.md, verify ALL 9 historical .docx
SHA-256 hashes remain bit-for-bit unchanged, run positive + negative XML claim
checks, export v9_rendered.pdf via Word COM, render PNG pages in render_v9/,
and verify References 1-29 fit cleanly on a single page with zero blank pages.
"""
import hashlib
import os
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))
if os.environ.get("BRAF_EXCEL_PACKAGES"):
    sys.path.append(os.environ["BRAF_EXCEL_PACKAGES"])

import docx
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn

V9 = ROOT / "manuscript_update_20261201"
V9_MD = V9 / "BRAF_Pigmentation_GPX4_Manuscript_20261201_v9.md"
V9_DOCX = ROOT / "BRAF_Pigmentation_GPX4_Manuscript_20261201_v9.docx"
V9_PDF = V9 / "v9_rendered.pdf"
RENDER_DIR = V9 / "render_v9"
RENDER_DIR.mkdir(parents=True, exist_ok=True)

HIST_HASHES = {
    "BRAF_Lineage_Adaptation_Manuscript_Draft_20261116.docx": "d2b616d8665f50411e011d77ad902c78207b6f068062d04bb3648bb59913a05e",
    "BRAF_Verified_Methods_Results_Figures_20261118.docx": "fa45f9998e9f47eaa9261b563f71ce93bca80111c9882604e4f98d90ec5a5c60",
    "BRAF_Pigmentation_GPX4_Manuscript_20261120_v2.docx": "ce3ea64fcbda621af237badcf541215fd4bbef695ed22c98cc1a47753e01fc16",
    "BRAF_Pigmentation_GPX4_Manuscript_20261121_v3.docx": "1efa69f48702890e372cd04b599acc8c5bf757614c2f5812b5ca38c07a963966",
    "BRAF_Pigmentation_GPX4_Manuscript_20261122_v4.docx": "29829dd2b5d23228c9c4721da95e7012984a0340aff76134fa5ee3a3571a94eb",
    "BRAF_Pigmentation_GPX4_Manuscript_20261123_v5.docx": "b698bd7918e27a15d9bcc5f599a52c959d69b6b155bc53b7dfeaabc30d4ec39a",
    "BRAF_Pigmentation_GPX4_Manuscript_20261124_v6.docx": "f759aa861a1f483937f052268b970e018becb3a01bb441f61cbf830cddca0543",
    "BRAF_Pigmentation_GPX4_Manuscript_20261128_v7.docx": "7b709157c92c9748fb3b859d594b72b4827fb27c5ca7764532ac8109f4520c16",
    "BRAF_Pigmentation_GPX4_Manuscript_20261130_v8.docx": "17531df1e002a86148ffc5106853842f304862c555065d65b3148a911ddd6d3f",
}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_historical_hashes():
    for fname, expected in HIST_HASHES.items():
        fp = ROOT / fname
        assert fp.exists(), f"Missing historical docx: {fp}"
        actual = sha256_file(fp)
        assert actual == expected, f"HASH MISMATCH on {fname}: {actual} != {expected}"
    print(f"[VERIFIED] All {len(HIST_HASHES)} historical .docx files match exact SHA-256.")


def render_inline(p, text, base_size=10.0, font_name="Calibri", bold=False, italic=False, color=RGBColor(0x20, 0x20, 0x20)):
    token_re = re.compile(r"(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`|<sup>[^<]+</sup>|<sub>[^<]+</sub>)")
    pos = 0
    for m in token_re.finditer(text):
        if m.start() > pos:
            r = p.add_run(text[pos:m.start()])
            r.font.name = font_name
            r.font.size = Pt(base_size)
            r.bold = bold
            r.italic = italic
            r.font.color.rgb = color
        tok = m.group(0)
        if tok.startswith("**") and tok.endswith("**"):
            render_inline(p, tok[2:-2], base_size, font_name, bold=True, italic=italic, color=color)
        elif tok.startswith("*") and tok.endswith("*"):
            render_inline(p, tok[1:-1], base_size, font_name, bold=bold, italic=True, color=color)
        elif tok.startswith("`") and tok.endswith("`"):
            r = p.add_run(tok[1:-1])
            r.font.name = "Consolas"
            r.font.size = Pt(max(base_size - 0.8, 7.2))
            r.bold = bold
            r.font.color.rgb = RGBColor(0x18, 0x36, 0x58)
        elif tok.startswith("<sup>") and tok.endswith("</sup>"):
            r = p.add_run(tok[5:-6])
            r.font.name = font_name
            r.font.size = Pt(base_size)
            r.font.superscript = True
            r.bold = bold
            r.italic = italic
            r.font.color.rgb = color
        elif tok.startswith("<sub>") and tok.endswith("</sub>"):
            r = p.add_run(tok[5:-6])
            r.font.name = font_name
            r.font.size = Pt(base_size)
            r.font.subscript = True
            r.bold = bold
            r.italic = italic
            r.font.color.rgb = color
        pos = m.end()
    if pos < len(text):
        r = p.add_run(text[pos:])
        r.font.name = font_name
        r.font.size = Pt(base_size)
        r.bold = bold
        r.italic = italic
        r.font.color.rgb = color


def set_cell_shading(cell, fill_hex):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>')
    tcPr.append(shd)


def set_cell_margins(cell, top=55, bottom=55, left=80, right=80):
    tcPr = cell._tc.get_or_add_tcPr()
    tcMar = OxmlElement("w:tcMar")
    for k, val in (("top", top), ("bottom", bottom), ("left", left), ("right", right)):
        el = OxmlElement(f"w:{k}")
        el.set(qn("w:w"), str(val))
        el.set(qn("w:type"), "dxa")
        tcMar.append(el)
    tcPr.append(tcMar)


def set_table_borders(table):
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="single" w:sz="10" w:space="0" w:color="0F4D92"/>'
        '<w:bottom w:val="single" w:sz="10" w:space="0" w:color="0F4D92"/>'
        '<w:insideH w:val="single" w:sz="4" w:space="0" w:color="D8DDE3"/>'
        '<w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>'
        '</w:tblBorders>'
    )
    tblPr.append(borders)


def add_md_table(doc, rows):
    """Add markdown table with dynamic column widths for 3-col gene table or 6-col cohort table."""
    ncols = len(rows[0])
    tbl = doc.add_table(rows=len(rows), cols=ncols)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = False
    set_table_borders(tbl)

    if ncols == 3:
        col_widths = [Inches(1.75), Inches(0.48), Inches(4.62)]
        font_sz = 7.8
        cell_pad = (45, 45, 70, 70)
    elif ncols == 6:
        col_widths = [Inches(2.32), Inches(0.46), Inches(0.84), Inches(0.96), Inches(0.60), Inches(1.67)]
        font_sz = 7.3
        cell_pad = (40, 40, 55, 55)
    else:
        col_widths = [Inches(6.85 / ncols)] * ncols
        font_sz = 7.5
        cell_pad = (45, 45, 65, 65)

    for r_idx, row_vals in enumerate(rows):
        trPr = tbl.rows[r_idx]._tr.get_or_add_trPr()
        trPr.append(OxmlElement("w:cantSplit"))
        if r_idx == 0:
            trPr.append(OxmlElement("w:tblHeader"))
        for c_idx, val in enumerate(row_vals):
            cell = tbl.cell(r_idx, c_idx)
            cell.width = col_widths[c_idx]
            set_cell_margins(cell, *cell_pad)
            if r_idx == 0:
                set_cell_shading(cell, "0F4D92")
            elif r_idx % 2 == 0:
                set_cell_shading(cell, "F5F8FC")
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = 1.05
            if ncols > 3 and c_idx > 0:
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            render_inline(
                p, val.strip(),
                base_size=font_sz,
                bold=(r_idx == 0),
                color=RGBColor(0xFF, 0xFF, 0xFF) if r_idx == 0 else RGBColor(0x22, 0x22, 0x22),
            )
    sp = doc.add_paragraph()
    sp.paragraph_format.space_before = Pt(0)
    sp.paragraph_format.space_after = Pt(4)


def add_page_number_footer(section):
    footer = section.footer
    p = footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    r = p.add_run("Page ")
    r.font.name = "Calibri"
    r.font.size = Pt(8.5)
    r.font.color.rgb = RGBColor(0x66, 0x66, 0x66)
    fld = parse_xml(r'<w:fldSimple %s w:instr="PAGE"/>' % nsdecls('w'))
    p._p.append(fld)


def build_docx():
    doc = docx.Document()
    for sec in doc.sections:
        sec.top_margin = Inches(0.75)
        sec.bottom_margin = Inches(0.75)
        sec.left_margin = Inches(0.825)
        sec.right_margin = Inches(0.825)
        add_page_number_footer(sec)

    lines = V9_MD.read_text(encoding="utf-8").splitlines()
    i = 0
    section_ctx = ""
    while i < len(lines):
        line = lines[i].rstrip()
        if not line:
            i += 1
            continue

        # Tables
        if line.startswith("|"):
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i].strip())
                i += 1
            parsed = []
            for tl in tbl_lines:
                cells = [c.strip() for c in tl.strip("|").split("|")]
                if all(re.fullmatch(r":?-+:?", c) for c in cells):
                    continue
                parsed.append(cells)
            if parsed:
                add_md_table(doc, parsed)
            continue

        # Image embeds: ![caption](rel_path)
        m_img = re.match(r"^!\[(.*?)\]\((.+?)\)$", line)
        if m_img:
            cap_text, rel_path = m_img.groups()
            img_path = V9 / rel_path
            assert img_path.exists(), f"Missing embedded image: {img_path}"
            p_img = doc.add_paragraph()
            p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p_img.paragraph_format.space_before = Pt(2)
            p_img.paragraph_format.space_after = Pt(2)
            p_img.paragraph_format.keep_with_next = True
            p_img.add_run().add_picture(str(img_path), width=Inches(6.72))

            p_cap = doc.add_paragraph()
            p_cap.paragraph_format.space_before = Pt(0)
            p_cap.paragraph_format.space_after = Pt(8)
            p_cap.paragraph_format.line_spacing = 1.08
            render_inline(p_cap, cap_text, base_size=8.2, color=RGBColor(0x33, 0x33, 0x33))
            i += 1
            continue

        # Headings
        if line.startswith("# "):
            heading_txt = line[2:].strip()
            if i == 0:
                p = doc.add_paragraph()
                p.paragraph_format.space_before = Pt(0)
                p.paragraph_format.space_after = Pt(8)
                render_inline(p, heading_txt, base_size=15.0, bold=True, color=RGBColor(0x0F, 0x4D, 0x92))
            else:
                section_ctx = heading_txt
                if heading_txt in ("References", "Figure legends", "Figures"):
                    doc.add_page_break()
                p = doc.add_paragraph()
                p.paragraph_format.space_before = Pt(8 if heading_txt != "References" else 0)
                p.paragraph_format.space_after = Pt(4)
                p.paragraph_format.keep_with_next = True
                render_inline(p, heading_txt, base_size=12.5, bold=True, color=RGBColor(0x0F, 0x4D, 0x92))
            i += 1
            continue

        if line.startswith("## "):
            sub_txt = line[3:].strip()
            if section_ctx == "Figures":
                if not sub_txt.startswith("Fig. 1"):
                    doc.add_page_break()
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(6)
            p.paragraph_format.space_after = Pt(2)
            p.paragraph_format.keep_with_next = True
            render_inline(p, sub_txt, base_size=10.5, bold=True, color=RGBColor(0x18, 0x36, 0x58))
            i += 1
            continue

        if line.startswith("### "):
            sub3_txt = line[4:].strip()
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(6)
            p.paragraph_format.space_after = Pt(2)
            p.paragraph_format.keep_with_next = True
            render_inline(p, sub3_txt, base_size=10.0, bold=True, color=RGBColor(0x18, 0x36, 0x58))
            i += 1
            continue

        # References lines (compact 7.8 pt so 1-29 fit cleanly on 1 single page)
        if section_ctx == "References":
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(1.8)
            p.paragraph_format.line_spacing = 1.03
            render_inline(p, line, base_size=7.6, color=RGBColor(0x25, 0x25, 0x25))
            i += 1
            continue

        # Figure legend lines
        if section_ctx == "Figure legends":
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.line_spacing = 1.08
            render_inline(p, line, base_size=8.6, color=RGBColor(0x25, 0x25, 0x25))
            i += 1
            continue

        # Body paragraph
        p = doc.add_paragraph()
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(5)
        p.paragraph_format.line_spacing = 1.13
        render_inline(p, line, base_size=9.8, color=RGBColor(0x20, 0x20, 0x20))
        i += 1

    doc.save(V9_DOCX)
    print(f"[OK] Saved {V9_DOCX.name} ({V9_DOCX.stat().st_size / (1024 * 1024):.2f} MB)")


def verify_docx_xml():
    d = docx.Document(V9_DOCX)
    all_text = "\n".join(p.text for p in d.paragraphs)
    for tbl in d.tables:
        for row in tbl.rows:
            all_text += "\n" + "\t".join(c.text for c in row.cells)

    must_have = [
        "1,177", "1,163", "n = 89", "1,029", "1,102",
        "n = 71", "n = 63", "n = 128",
        "n = 49", "n = 62", "n = 64",
        "n = 53", "n = 67", "n = 66",
        "Supplementary_WHO2021_Glioma_Classification_and_Lineage_Reanalysis_20261201.xlsx",
        "Supplementary_Reproducibility_Models_GEO_CTRPv2_20261201.xlsx",
    ]
    for tok in must_have:
        assert tok in all_text, f"Missing required v9 token in docx XML: {tok}"

    must_not_have = [
        "1,178", "1,164", "n = 90", "1,030", "1,103", "n = 129",
        "20261130.xlsx", "Original_DiffuseGlioma_72", "n = 72", "original n = 64",
    ]
    for tok in must_not_have:
        assert tok not in all_text, f"Stale v8 token detected in docx XML: {tok}"
    print("[VERIFIED] Programmatic XML audit passed all positive and negative assertions.")


def render_pdf_and_audit():
    import subprocess
    import fitz

    ps_script = (
        "$ErrorActionPreference = 'Stop'\n"
        "$w = New-Object -ComObject Word.Application\n"
        "$w.Visible = $false\n"
        "try {\n"
        f"  $d = $w.Documents.Open('{str(V9_DOCX.resolve())}', $false, $true)\n"
        f"  $d.ExportAsFixedFormat('{str(V9_PDF.resolve())}', 17)\n"
        "  $d.Close($false)\n"
        "} finally {\n"
        "  $w.Quit()\n"
        "}\n"
    )
    ps_path = V9 / "render_word.ps1"
    ps_path.write_text(ps_script, encoding="utf-8")
    subprocess.run(
        ["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", str(ps_path)],
        check=True,
    )
    ps_path.unlink(missing_ok=True)

    for old_png in RENDER_DIR.glob("*.png"):
        old_png.unlink()

    pdf = fitz.open(str(V9_PDF))
    ref_pages = []
    cohort_tbl_page = None
    fig_pages = {}
    blank_pages = []
    for pno in range(len(pdf)):
        page = pdf[pno]
        txt = page.get_text("text")
        if not txt.strip() and not page.get_images():
            blank_pages.append(pno + 1)
        if "Cohort and sensitivity model counts" in txt:
            cohort_tbl_page = pno + 1
        if "References\n" in txt or "Dempster, J. M." in txt or "29. Louis, D. N." in txt:
            ref_pages.append(pno + 1)
        for fid in ("Fig. 1", "Fig. 5", "Fig. 7", "Supplementary Fig. 1"):
            if f"\n{fid}\n" in txt or txt.startswith(f"{fid}\n") or f"{fid}:" in txt:
                if "Figure legends" not in txt and pno + 1 > 10:
                    fig_pages.setdefault(fid, []).append(pno + 1)
        pix = page.get_pixmap(dpi=150)
        pix.save(str(RENDER_DIR / f"page_{pno + 1:02d}.png"))

    print(f"[VERIFIED] Rendered PDF pages={len(pdf)}, blank_pages={blank_pages}, cohort_tbl_page={cohort_tbl_page}, ref_pages={ref_pages}, fig_pages={fig_pages}")
    assert len(blank_pages) == 0, f"Blank pages found: {blank_pages}"
    assert len(ref_pages) == 1, f"References should fit on 1 page, spanned: {ref_pages}"


def main():
    verify_historical_hashes()
    build_docx()
    verify_historical_hashes()
    verify_docx_xml()
    render_pdf_and_audit()


if __name__ == "__main__":
    main()
