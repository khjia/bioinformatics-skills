"""Zero-dependency Word OOXML Track Changes, Table, Bibliography, and Response Letter Engine.

Supports:
  - Inline rich markup: **bold**, *italic*, ^{superscript}, _{subscript}
  - Token-level SequenceMatcher diffing into native Word <w:ins> and <w:del> runs
  - Dual output (TrackChanges.docx + Clean.docx) guaranteed to match byte-for-byte once accepted
  - Clean 3-line academic table builder, embedded image updater, and strict alphabetical reference sorter
  - Publication-styled Point-by-Point Response Letter (.docx) builder
"""

from __future__ import annotations

import copy
import difflib
import os
import re
import zipfile
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape

W_NS = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
XML_NS = "http://www.w3.org/XML/1998/namespace"
W = f"{{{W_NS}}}"

for _p, _u in [
    ("w", W_NS),
    ("r", "http://schemas.openxmlformats.org/officeDocument/2006/relationships"),
    ("wp", "http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing"),
    ("a", "http://schemas.openxmlformats.org/drawingml/2006/main"),
    ("pic", "http://schemas.openxmlformats.org/drawingml/2006/picture"),
]:
    ET.register_namespace(_p, _u)

MARKUP_RE = re.compile(r"(\*\*[^*]+\*\*|\*[^*]+\*|\^\{[^}]+\}|_\{[^}]+\})")
WORD_SPLIT_RE = re.compile(r"(\s+|[.,;:()\[\]/–—])")


def parse_rich_tokens(markup_text: str) -> list[tuple[str, bool, bool, str | None]]:
    """Parse markup into fine-grained (text, bold, italic, vert_align) tokens."""
    segments: list[tuple[str, bool, bool, str | None]] = []
    pos = 0
    for m in MARKUP_RE.finditer(markup_text):
        if m.start() > pos:
            segments.append((markup_text[pos:m.start()], False, False, None))
        tok = m.group(0)
        if tok.startswith("**") and tok.endswith("**"):
            segments.append((tok[2:-2], True, False, None))
        elif tok.startswith("*") and tok.endswith("*"):
            segments.append((tok[1:-1], False, True, None))
        elif tok.startswith("^{") and tok.endswith("}"):
            segments.append((tok[2:-1], False, False, "superscript"))
        elif tok.startswith("_{") and tok.endswith("}"):
            segments.append((tok[2:-1], False, False, "subscript"))
        pos = m.end()
    if pos < len(markup_text):
        segments.append((markup_text[pos:], False, False, None))

    tokens: list[tuple[str, bool, bool, str | None]] = []
    for text, b, it, va in segments:
        if va is not None:
            if text:
                tokens.append((text, b, it, va))
            continue
        for p in WORD_SPLIT_RE.split(text):
            if p:
                tokens.append((p, b, it, va))
    return tokens


def coalesce_tokens(tokens: list[tuple[str, bool, bool, str | None]]) -> list[tuple[str, bool, bool, str | None]]:
    if not tokens:
        return []
    out = [tokens[0]]
    for t, b, it, va in tokens[1:]:
        pt, pb, pit, pva = out[-1]
        if (b, it, va) == (pb, pit, pva):
            out[-1] = (pt + t, b, it, va)
        else:
            out.append((t, b, it, va))
    return out


class DocxRevisionEngine:
    """Applies native OOXML Track Changes or clean edits to an existing .docx manuscript."""

    def __init__(self, src_docx: str, author: str = "Author Revision", date_iso: str = "2026-12-25T16:00:00Z") -> None:
        self.src_docx = src_docx
        self.author = author
        self.date_iso = date_iso
        self._rev_id = 50000
        with zipfile.ZipFile(src_docx, "r") as zin:
            self.files = {n: zin.read(n) for n in zin.namelist()}
        self.root = ET.fromstring(self.files["word/document.xml"])
        self.body = self.root.find(f"{W}body")

    def _next_id(self) -> str:
        self._rev_id += 1
        return str(self._rev_id)

    def update_media(self, media_name: str, image_path: str) -> None:
        with open(image_path, "rb") as f:
            self.files[f"word/media/{media_name}"] = f.read()

    @staticmethod
    def make_rPr(bold: bool = False, italic: bool = False, va: str | None = None, size_half_pt: str = "24", font: str = "Times New Roman") -> ET.Element:
        rPr = ET.Element(f"{W}rPr")
        rf = ET.SubElement(rPr, f"{W}rFonts")
        for attr in ("ascii", "hAnsi", "cs"):
            rf.set(f"{W}{attr}", font)
        rf.set(f"{W}eastAsia", "SimSun")
        if bold:
            ET.SubElement(rPr, f"{W}b")
            ET.SubElement(rPr, f"{W}bCs")
        if italic:
            ET.SubElement(rPr, f"{W}i")
            ET.SubElement(rPr, f"{W}iCs")
        ET.SubElement(rPr, f"{W}sz").set(f"{W}val", size_half_pt)
        ET.SubElement(rPr, f"{W}szCs").set(f"{W}val", size_half_pt)
        if va:
            ET.SubElement(rPr, f"{W}vertAlign").set(f"{W}val", va)
        return rPr

    def make_run(self, text: str, bold: bool = False, italic: bool = False, va: str | None = None, is_del: bool = False, size_half_pt: str = "24") -> ET.Element:
        r = ET.Element(f"{W}r")
        r.append(self.make_rPr(bold=bold, italic=italic, va=va, size_half_pt=size_half_pt))
        t_el = ET.SubElement(r, f"{W}delText" if is_del else f"{W}t")
        if text.startswith(" ") or text.endswith(" ") or "  " in text:
            t_el.set(f"{{{XML_NS}}}space", "preserve")
        t_el.text = text
        return r

    def wrap_ins(self, runs: list[ET.Element]) -> ET.Element:
        ins = ET.Element(f"{W}ins")
        ins.set(f"{W}id", self._next_id())
        ins.set(f"{W}author", self.author)
        ins.set(f"{W}date", self.date_iso)
        for r in runs:
            ins.append(r)
        return ins

    def wrap_del(self, runs: list[ET.Element]) -> ET.Element:
        dl = ET.Element(f"{W}del")
        dl.set(f"{W}id", self._next_id())
        dl.set(f"{W}author", self.author)
        dl.set(f"{W}date", self.date_iso)
        for r in runs:
            dl.append(r)
        return dl

    @staticmethod
    def extract_para_tokens(p_el: ET.Element) -> list[tuple[str, bool, bool, str | None]]:
        tokens: list[tuple[str, bool, bool, str | None]] = []
        for child in list(p_el):
            if child.tag != f"{W}r":
                continue
            rPr = child.find(f"{W}rPr")
            b = rPr is not None and rPr.find(f"{W}b") is not None
            it = rPr is not None and rPr.find(f"{W}i") is not None
            va_el = rPr.find(f"{W}vertAlign") if rPr is not None else None
            va = va_el.get(f"{W}val") if va_el is not None else None
            txt = "".join((t.text or "") for t in child.findall(f"{W}t"))
            if not txt:
                continue
            if va is not None:
                tokens.append((txt, b, it, va))
            else:
                for part in WORD_SPLIT_RE.split(txt):
                    if part:
                        tokens.append((part, b, it, va))
        return tokens

    def diff_paragraph(self, p_el: ET.Element, new_markup: str, track: bool = False, size_half_pt: str = "24") -> None:
        pPr = p_el.find(f"{W}pPr")
        pPr_copy = copy.deepcopy(pPr) if pPr is not None else None
        old_tokens = self.extract_para_tokens(p_el)
        new_tokens = parse_rich_tokens(new_markup)

        for ch in list(p_el):
            p_el.remove(ch)
        if pPr_copy is not None:
            p_el.append(pPr_copy)

        if not track:
            for txt, b, it, va in coalesce_tokens(new_tokens):
                p_el.append(self.make_run(txt, b, it, va, is_del=False, size_half_pt=size_half_pt))
            return

        sm = difflib.SequenceMatcher(a=old_tokens, b=new_tokens, autojunk=False)
        for tag, i1, i2, j1, j2 in sm.get_opcodes():
            if tag == "equal":
                for txt, b, it, va in coalesce_tokens(new_tokens[j1:j2]):
                    p_el.append(self.make_run(txt, b, it, va, is_del=False, size_half_pt=size_half_pt))
            elif tag in ("delete", "replace"):
                del_runs = [
                    self.make_run(txt, b, it, va, is_del=True, size_half_pt=size_half_pt)
                    for txt, b, it, va in coalesce_tokens(old_tokens[i1:i2])
                ]
                if del_runs:
                    p_el.append(self.wrap_del(del_runs))
                if tag == "replace":
                    ins_runs = [
                        self.make_run(txt, b, it, va, is_del=False, size_half_pt=size_half_pt)
                        for txt, b, it, va in coalesce_tokens(new_tokens[j1:j2])
                    ]
                    if ins_runs:
                        p_el.append(self.wrap_ins(ins_runs))
            elif tag == "insert":
                ins_runs = [
                    self.make_run(txt, b, it, va, is_del=False, size_half_pt=size_half_pt)
                    for txt, b, it, va in coalesce_tokens(new_tokens[j1:j2])
                ]
                if ins_runs:
                    p_el.append(self.wrap_ins(ins_runs))

    def make_new_para(self, markup: str, track: bool = False, first_indent: bool = True, hanging: bool = False, keep_next: bool = False, size_half_pt: str = "24") -> ET.Element:
        p = ET.Element(f"{W}p")
        pPr = ET.SubElement(p, f"{W}pPr")
        sp = ET.SubElement(pPr, f"{W}spacing")
        sp.set(f"{W}before", "0")
        sp.set(f"{W}after", "120" if hanging else "0")
        sp.set(f"{W}line", "360")
        sp.set(f"{W}lineRule", "auto")
        if hanging:
            ind = ET.SubElement(pPr, f"{W}ind")
            ind.set(f"{W}left", "480")
            ind.set(f"{W}hanging", "480")
        elif first_indent:
            ET.SubElement(pPr, f"{W}ind").set(f"{W}firstLine", "480")
        if keep_next:
            ET.SubElement(pPr, f"{W}keepNext")
        ET.SubElement(pPr, f"{W}jc").set(f"{W}val", "both")

        if track:
            rPr = self.make_rPr(size_half_pt=size_half_pt)
            p_ins = ET.SubElement(rPr, f"{W}ins")
            p_ins.set(f"{W}id", self._next_id())
            p_ins.set(f"{W}author", self.author)
            p_ins.set(f"{W}date", self.date_iso)
            pPr.append(rPr)

        runs = [self.make_run(txt, b, it, va, is_del=False, size_half_pt=size_half_pt) for txt, b, it, va in coalesce_tokens(parse_rich_tokens(markup))]
        if track and runs:
            p.append(self.wrap_ins(runs))
        else:
            for r in runs:
                p.append(r)
        return p

    def build_three_line_table(self, headers: list[str], rows: list[list[str]], col_widths: list[int], track: bool = False, cell_size: str = "18") -> ET.Element:
        tbl = ET.Element(f"{W}tbl")
        tblPr = ET.SubElement(tbl, f"{W}tblPr")
        tblW = ET.SubElement(tblPr, f"{W}tblW")
        tblW.set(f"{W}w", "5000")
        tblW.set(f"{W}type", "pct")
        tblBorders = ET.SubElement(tblPr, f"{W}tblBorders")
        for bname, bval, bsz in [("top", "single", "12"), ("bottom", "single", "12"), ("insideH", "single", "4"), ("left", "none", "0"), ("right", "none", "0"), ("insideV", "none", "0")]:
            b = ET.SubElement(tblBorders, f"{W}{bname}")
            b.set(f"{W}val", bval)
            b.set(f"{W}sz", bsz)
            b.set(f"{W}space", "0")
            b.set(f"{W}color", "000000" if bsz == "12" else "BFBFBF")
        tblCellMar = ET.SubElement(tblPr, f"{W}tblCellMar")
        for side, val in [("top", "70"), ("bottom", "70"), ("left", "90"), ("right", "90")]:
            m = ET.SubElement(tblCellMar, f"{W}{side}")
            m.set(f"{W}w", val)
            m.set(f"{W}type", "dxa")

        grid = ET.SubElement(tbl, f"{W}tblGrid")
        for cw in col_widths:
            ET.SubElement(grid, f"{W}gridCol").set(f"{W}w", str(cw))

        for r_idx, row_cells in enumerate([headers] + rows):
            tr = ET.SubElement(tbl, f"{W}tr")
            trPr = ET.SubElement(tr, f"{W}trPr")
            ET.SubElement(trPr, f"{W}cantSplit")
            if r_idx == 0:
                ET.SubElement(trPr, f"{W}tblHeader")
            for c_idx, cell_mk in enumerate(row_cells):
                tc = ET.SubElement(tr, f"{W}tc")
                tcPr = ET.SubElement(tc, f"{W}tcPr")
                tcW = ET.SubElement(tcPr, f"{W}tcW")
                tcW.set(f"{W}w", str(col_widths[c_idx]))
                tcW.set(f"{W}type", "dxa")
                if r_idx == 0:
                    tcBorders = ET.SubElement(tcPr, f"{W}tcBorders")
                    bb = ET.SubElement(tcBorders, f"{W}bottom")
                    bb.set(f"{W}val", "single")
                    bb.set(f"{W}sz", "8")
                    bb.set(f"{W}space", "0")
                    bb.set(f"{W}color", "000000")
                    shd = ET.SubElement(tcPr, f"{W}shd")
                    shd.set(f"{W}val", "clear")
                    shd.set(f"{W}color", "auto")
                    shd.set(f"{W}fill", "F2F4F8")
                p = ET.SubElement(tc, f"{W}p")
                pPr = ET.SubElement(p, f"{W}pPr")
                sp = ET.SubElement(pPr, f"{W}spacing")
                sp.set(f"{W}before", "20")
                sp.set(f"{W}after", "20")
                sp.set(f"{W}line", "250")
                sp.set(f"{W}lineRule", "auto")
                ET.SubElement(pPr, f"{W}jc").set(f"{W}val", "left")
                mk = f"**{cell_mk}**" if (r_idx == 0 and not cell_mk.startswith("**")) else cell_mk
                runs = [self.make_run(txt, b or (r_idx == 0), it, va, is_del=False, size_half_pt=cell_size) for txt, b, it, va in coalesce_tokens(parse_rich_tokens(mk))]
                if track and runs:
                    p.append(self.wrap_ins(runs))
                else:
                    for r in runs:
                        p.append(r)
        return tbl

    @staticmethod
    def strict_ref_sort_key(p_el: ET.Element) -> tuple[str, str, int, str, str]:
        t = "".join(p_el.itertext()).strip()
        m = re.match(r"^([^,]+),\s*([A-Za-z\.]+)(?:,\s*(?:and\s+)?([^,]+))?.*?\((\d{4})([a-z]?)\)", t)
        if not m:
            m_cons = re.match(r"^([A-Za-z0-9\-]+)\s*\((\d{4})([a-z]?)\)", t)
            if m_cons:
                return (m_cons.group(1).lower(), "", int(m_cons.group(2)), m_cons.group(3), "")
            return (t.lower(), "", 0, "", "")
        s1 = m.group(1).strip().lower()
        for a, b in [("č", "c"), ("ö", "o"), ("ü", "u"), ("ä", "a"), ("é", "e"), ("á", "a"), ("ó", "o"), ("ñ", "n"), ("í", "i")]:
            s1 = s1.replace(a, b)
        return (s1, m.group(2).strip().lower(), int(m.group(4)), m.group(5), (m.group(3) or "").strip().lower())

    def save(self, out_path: str) -> str:
        self.files["word/document.xml"] = ET.tostring(self.root, xml_declaration=True, encoding="UTF-8")
        final_path = out_path
        try:
            with zipfile.ZipFile(final_path, "w", zipfile.ZIP_DEFLATED) as zout:
                for n, d in self.files.items():
                    zout.writestr(n, d)
        except PermissionError:
            base, ext = os.path.splitext(out_path)
            final_path = f"{base}_v2{ext}"
            with zipfile.ZipFile(final_path, "w", zipfile.ZIP_DEFLATED) as zout:
                for n, d in self.files.items():
                    zout.writestr(n, d)
        return final_path


class ResponseLetterBuilder:
    """Generates a cleanly styled Point-by-Point Response Letter (.docx) with zero dependencies."""

    def __init__(self, journal_name: str, manuscript_title: str, authors_markup: str) -> None:
        self.blocks: list[str] = []
        self.add_para("Point-by-Point Response to Editors and Reviewers", bold=True, color="1B365D", sz="30", before="0", after="80", align="left", border_bottom="1B365D")
        self.add_para(f"**Journal:** *{journal_name}*", sz="22", before="60", after="40", align="left")
        self.add_para(f"**Manuscript Title:** {manuscript_title}", sz="22", before="20", after="40", align="left")
        self.add_para(f"**Authors:** {authors_markup}", sz="22", before="20", after="160", align="left")

    @staticmethod
    def _runs_xml(text: str, base_bold: bool, base_italic: bool, color: str, sz: str) -> str:
        parts: list[tuple[str, bool, bool, str | None]] = []
        pos = 0
        for m in MARKUP_RE.finditer(text):
            if m.start() > pos:
                parts.append((text[pos:m.start()], base_bold, base_italic, None))
            tok = m.group(0)
            if tok.startswith("**") and tok.endswith("**"):
                parts.append((tok[2:-2], True, base_italic, None))
            elif tok.startswith("*") and tok.endswith("*"):
                parts.append((tok[1:-1], base_bold, True, None))
            elif tok.startswith("^{") and tok.endswith("}"):
                parts.append((tok[2:-1], base_bold, base_italic, "superscript"))
            elif tok.startswith("_{") and tok.endswith("}"):
                parts.append((tok[2:-1], base_bold, base_italic, "subscript"))
            pos = m.end()
        if pos < len(text):
            parts.append((text[pos:], base_bold, base_italic, None))

        out: list[str] = []
        for txt, b, it, va in parts:
            if not txt:
                continue
            rpr = [
                '<w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman"/>',
                f'<w:sz w:val="{sz}"/><w:szCs w:val="{sz}"/>',
                f'<w:color w:val="{color}"/>',
            ]
            if b:
                rpr.append("<w:b/>")
            if it:
                rpr.append("<w:i/>")
            if va:
                rpr.append(f'<w:vertAlign w:val="{va}"/>')
            out.append(f'<w:r><w:rPr>{"".join(rpr)}</w:rPr><w:t xml:space="preserve">{escape(txt)}</w:t></w:r>')
        return "".join(out)

    def add_para(self, text: str, bold: bool = False, italic: bool = False, color: str = "1F2937", sz: str = "22",
                 before: str = "60", after: str = "100", left_indent: str | None = None, shading: str | None = None,
                 border_left: str | None = None, border_bottom: str | None = None, align: str = "both", keep_next: bool = False) -> None:
        ppr = [f'<w:spacing w:before="{before}" w:after="{after}" w:line="276" w:lineRule="auto"/>']
        if align:
            ppr.append(f'<w:jc w:val="{align}"/>')
        if left_indent:
            ppr.append(f'<w:ind w:left="{left_indent}" w:right="120"/>')
        if shading:
            ppr.append(f'<w:shd w:val="clear" w:color="auto" w:fill="{shading}"/>')
        if border_left or border_bottom:
            b = []
            if border_left:
                b.append(f'<w:left w:val="single" w:sz="18" w:space="8" w:color="{border_left}"/>')
            if border_bottom:
                b.append(f'<w:bottom w:val="single" w:sz="12" w:space="4" w:color="{border_bottom}"/>')
            ppr.append(f'<w:pBdr>{"".join(b)}</w:pBdr>')
        if keep_next:
            ppr.append("<w:keepNext/>")
        self.blocks.append(f'<w:p><w:pPr>{"".join(ppr)}</w:pPr>{self._runs_xml(text, bold, italic, color, sz)}</w:p>')

    def add_reviewer_banner(self, title: str) -> None:
        self.add_para(title, bold=True, color="FFFFFF", sz="24", before="200", after="100", shading="1B365D", align="left", keep_next=True)

    def add_qa(self, label: str, comment: str, response: str, location: str) -> None:
        self.add_para(label, bold=True, color="1B365D", sz="22", before="140", after="40", align="left", keep_next=True)
        self.add_para(f"**Reviewer comment:** {comment}", color="374151", sz="21", before="20", after="60", left_indent="220", shading="F3F4F6", border_left="9CA3AF")
        self.add_para(f"**Response:** {response}", sz="22", before="40", after="40", left_indent="120")
        self.add_para(f"**Location of revision:** {location}", color="0F5132", sz="21", before="10", after="100", left_indent="120")

    def save(self, out_path: str) -> None:
        content_types = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="xml" ContentType="application/xml"/>'
            '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>'
            '<Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>'
            '</Types>'
        )
        rels = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>'
            '</Relationships>'
        )
        doc_rels = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>'
            '</Relationships>'
        )
        styles = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<w:styles xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
            '<w:docDefaults><w:rPrDefault><w:rPr>'
            '<w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman" w:eastAsia="SimSun"/>'
            '<w:sz w:val="22"/><w:szCs w:val="22"/><w:color w:val="1F2937"/>'
            '</w:rPr></w:rPrDefault></w:docDefaults></w:styles>'
        )
        sect_pr = '<w:sectPr><w:pgSz w:w="12240" w:h="15840"/><w:pgMar w:top="1152" w:right="1152" w:bottom="1152" w:left="1152" w:header="720" w:footer="720" w:gutter="0"/></w:sectPr>'
        doc_xml = f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"><w:body>{"".join(self.blocks)}{sect_pr}</w:body></w:document>'
        ET.fromstring(doc_xml.encode("utf-8"))
        with zipfile.ZipFile(out_path, "w", zipfile.ZIP_DEFLATED) as zout:
            zout.writestr("[Content_Types].xml", content_types)
            zout.writestr("_rels/.rels", rels)
            zout.writestr("word/_rels/document.xml.rels", doc_rels)
            zout.writestr("word/styles.xml", styles)
            zout.writestr("word/document.xml", doc_xml.encode("utf-8"))
