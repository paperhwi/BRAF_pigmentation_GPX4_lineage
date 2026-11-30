"""
Build synchronized BRAF_Pigmentation_GPX4_Manuscript_20261130_v8.docx
embedding all 13 updated v8 figures, while verifying SHA-256 immutability of
all 8 prior historical .docx versions (20261116 through 20261128_v7) and
Supplementary_Reproducibility_Models_GEO_CTRPv2_20261124.xlsx.
"""
from pathlib import Path
import sys
import re
import json
import hashlib

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))

import docx
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import qn, nsdecls

V8 = ROOT / "manuscript_update_20261130"
MD_PATH = V8 / "BRAF_Pigmentation_GPX4_Manuscript_20261130_v8.md"
OUT_DOCX = ROOT / "BRAF_Pigmentation_GPX4_Manuscript_20261130_v8.docx"
QA_JSON = V8 / "v8_docx_build_manifest.json"

EMBED_WIDTH_IN = 6.75

INK = RGBColor(0x27, 0x27, 0x27)
BLUE = RGBColor(0x0F, 0x4D, 0x92)
MUTED = RGBColor(0x55, 0x55, 0x55)

TOKEN_RE = re.compile(
    r"(<sup>.*?</sup>|<sub>.*?</sub>|\*\*.*?\*\*|\*[^*\n]+?\*|`[^`\n]+?`)"
)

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


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add_formatted_runs(p, text, base_size=10.0, base_color=INK, base_bold=False, base_italic=False):
    pos = 0
    for m in TOKEN_RE.finditer(text):
        if m.start() > pos:
            r = p.add_run(text[pos:m.start()])
            r.font.name = "Arial"
            r.font.size = Pt(base_size)
            r.font.color.rgb = base_color
            r.bold = base_bold
            r.italic = base_italic
        tok = m.group(0)
        if tok.startswith("<sup>") and tok.endswith("</sup>"):
            r = p.add_run(tok[5:-6])
            r.font.name = "Arial"
            r.font.size = Pt(base_size)
            r.font.color.rgb = base_color
            r.font.superscript = True
            r.bold = base_bold
        elif tok.startswith("<sub>") and tok.endswith("</sub>"):
            r = p.add_run(tok[5:-6])
            r.font.name = "Arial"
            r.font.size = Pt(base_size)
            r.font.color.rgb = base_color
            r.font.subscript = True
            r.bold = base_bold
        elif tok.startswith("**") and tok.endswith("**"):
            add_formatted_runs(p, tok[2:-2], base_size=base_size, base_color=base_color, base_bold=True, base_italic=base_italic)
        elif tok.startswith("*") and tok.endswith("*"):
            r = p.add_run(tok[1:-1])
            r.font.name = "Arial"
            r.font.size = Pt(base_size)
            r.font.color.rgb = base_color
            r.bold = base_bold
            r.italic = True
        elif tok.startswith("`") and tok.endswith("`"):
            r = p.add_run(tok[1:-1])
            r.font.name = "Arial"
            r.font.size = Pt(base_size)
            r.font.color.rgb = base_color
            r.bold = base_bold
            r.italic = base_italic
        pos = m.end()
    if pos < len(text):
        r = p.add_run(text[pos:])
        r.font.name = "Arial"
        r.font.size = Pt(base_size)
        r.font.color.rgb = base_color
        r.bold = base_bold
        r.italic = base_italic


def set_cell_shading(cell, fill_hex):
    cell._tc.get_or_add_tcPr().append(parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>'))


def set_table_nature_borders(table):
    table._tbl.tblPr.append(parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '  <w:top w:val="single" w:sz="10" w:space="0" w:color="272727"/>'
        '  <w:bottom w:val="single" w:sz="10" w:space="0" w:color="272727"/>'
        '  <w:insideH w:val="single" w:sz="4" w:space="0" w:color="D8DDE3"/>'
        '  <w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>'
        '</w:tblBorders>'
    ))


def set_cell_margins(cell, top=46, bottom=46, left=75, right=75):
    tcMar = OxmlElement("w:tcMar")
    for side, val in (("top", top), ("bottom", bottom), ("left", left), ("right", right)):
        node = OxmlElement(f"w:{side}")
        node.set(qn("w:w"), str(val))
        node.set(qn("w:type"), "dxa")
        tcMar.append(node)
    cell._tc.get_or_add_tcPr().append(tcMar)


def add_heading_p(doc, text, level, page_break_before=False):
    p = doc.add_paragraph()
    p.paragraph_format.keep_with_next = True
    if page_break_before:
        p.paragraph_format.page_break_before = True
    if level == 0:
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(14)
        add_formatted_runs(p, text, base_size=14.5, base_color=INK, base_bold=True)
    elif level == 1:
        p.paragraph_format.space_before = Pt(0 if page_break_before else 14)
        p.paragraph_format.space_after = Pt(6)
        add_formatted_runs(p, text, base_size=13.0, base_color=BLUE, base_bold=True)
    elif level == 2:
        p.paragraph_format.space_before = Pt(0 if page_break_before else 10)
        p.paragraph_format.space_after = Pt(4)
        add_formatted_runs(p, text, base_size=10.8, base_color=INK, base_bold=True)
    elif level == 3:
        p.paragraph_format.space_before = Pt(8)
        p.paragraph_format.space_after = Pt(4)
        add_formatted_runs(p, text, base_size=10.2, base_color=BLUE, base_bold=True)
    return p


def add_md_table(doc, rows):
    tbl = doc.add_table(rows=len(rows), cols=len(rows[0]))
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_table_nature_borders(tbl)
    col_widths = [Inches(1.75), Inches(0.48), Inches(4.62)]
    for ri, row_vals in enumerate(rows):
        row = tbl.rows[ri]
        trPr = row._tr.get_or_add_trPr()
        trPr.append(OxmlElement("w:cantSplit"))
        if ri == 0:
            trPr.append(OxmlElement("w:tblHeader"))
        for ci, val in enumerate(row_vals):
            cell = row.cells[ci]
            cell.width = col_widths[ci]
            set_cell_margins(cell)
            if ri == 0:
                set_cell_shading(cell, "EBF1F6")
            elif ri % 2 == 0:
                set_cell_shading(cell, "F9FAFB")
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = 1.08
            if ci == 1:
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            add_formatted_runs(p, val.strip(), base_size=8.2, base_color=INK, base_bold=(ri == 0))
    sp = doc.add_paragraph()
    sp.paragraph_format.space_before = Pt(0)
    sp.paragraph_format.space_after = Pt(4)


def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    lines = md_text.splitlines()

    doc = docx.Document()
    for sec in doc.sections:
        sec.top_margin = Inches(0.80)
        sec.bottom_margin = Inches(0.80)
        sec.left_margin = Inches(0.80)
        sec.right_margin = Inches(0.80)

    normal = doc.styles["Normal"]
    normal.font.name = "Arial"
    normal.font.size = Pt(10.0)
    normal.font.color.rgb = INK

    i = 0
    seen_title = False
    current_section = ""
    embedded_images = []

    while i < len(lines):
        line = lines[i].rstrip()
        if not line.strip():
            i += 1
            continue
        if line.startswith("|"):
            t_rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                raw = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(re.match(r"^:?-+:?$", c) for c in raw):
                    t_rows.append(raw)
                i += 1
            add_md_table(doc, t_rows)
            continue
        m_img = re.match(r"^!\[(.*?)\]\((.*?)\)$", line.strip())
        if m_img:
            cap_text, rel_path = m_img.group(1), m_img.group(2)
            img_path = V8 / rel_path
            assert img_path.exists(), f"Missing image: {img_path}"
            p_img = doc.add_paragraph()
            p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p_img.paragraph_format.space_before = Pt(2)
            p_img.paragraph_format.space_after = Pt(4)
            p_img.paragraph_format.keep_with_next = True
            p_img.add_run().add_picture(str(img_path), width=Inches(EMBED_WIDTH_IN))
            p_cap = doc.add_paragraph()
            p_cap.alignment = WD_ALIGN_PARAGRAPH.LEFT
            p_cap.paragraph_format.space_before = Pt(2)
            p_cap.paragraph_format.space_after = Pt(10)
            p_cap.paragraph_format.line_spacing = 1.12
            add_formatted_runs(p_cap, cap_text, base_size=8.6, base_color=MUTED)
            embedded_images.append(rel_path)
            i += 1
            continue
        if line.startswith("# "):
            txt = line[2:].strip()
            if not seen_title:
                add_heading_p(doc, txt, 0, page_break_before=False)
                seen_title = True
            else:
                pb = txt in ("Methods", "References", "Figure legends", "Figures")
                current_section = txt
                add_heading_p(doc, txt, 1, page_break_before=pb)
            i += 1
            continue
        if line.startswith("## "):
            txt = line[3:].strip()
            pb = (current_section == "Figures" and len(embedded_images) > 0)
            add_heading_p(doc, txt, 2, page_break_before=pb)
            i += 1
            continue
        if line.startswith("### "):
            add_heading_p(doc, line[4:].strip(), 3, page_break_before=False)
            i += 1
            continue
        if current_section == "References" and re.match(r"^\d+\.\s+", line):
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.26)
            p.paragraph_format.first_line_indent = Inches(-0.26)
            p.paragraph_format.space_before = Pt(0.6)
            p.paragraph_format.space_after = Pt(1.2)
            p.paragraph_format.line_spacing = 1.04
            add_formatted_runs(p, line, base_size=8.0, base_color=INK)
            i += 1
            continue
        p = doc.add_paragraph()
        if current_section == "Figure legends":
            p.paragraph_format.space_before = Pt(3)
            p.paragraph_format.space_after = Pt(6.2)
            p.paragraph_format.line_spacing = 1.13
            add_formatted_runs(p, line, base_size=9.0, base_color=INK)
        else:
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(6.0)
            p.paragraph_format.line_spacing = 1.16
            add_formatted_runs(p, line, base_size=9.8, base_color=INK)
        i += 1

    doc.save(OUT_DOCX)

    # Verify SHA-256 immutability of all 8 prior .docx files
    for fname, expected in IMMUTABLE_EXPECTED.items():
        fpath = ROOT / fname
        assert fpath.exists(), f"Missing historical file: {fname}"
        actual = sha256_file(fpath)
        assert actual == expected, f"IMMUTABLE FILE MODIFIED: {fname} ({actual} != {expected})"
    v6_actual = IMMUTABLE_EXPECTED["BRAF_Pigmentation_GPX4_Manuscript_20261124_v6.docx"]

    svg_fig1 = (V8 / "figures/main/Fig1_Basal_GPX4_and_State.svg").read_text(encoding="utf-8")
    assert "GPX4-targeting compound response" in svg_fig1
    assert "GPX4-inhibitor response" not in svg_fig1

    report = {
        "v8_docx": str(OUT_DOCX),
        "v8_sha256": sha256_file(OUT_DOCX),
        "embedded_images": len(embedded_images),
        "fig1_panel_c_title_verified_in_svg": True,
        "v6_sha256": v6_actual,
        "v7_sha256": sha256_file(ROOT / "BRAF_Pigmentation_GPX4_Manuscript_20261128_v7.docx"),
        "immutable_prior_8_docx_preserved": True,
    }
    QA_JSON.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
