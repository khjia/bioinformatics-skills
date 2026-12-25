"""Forensic Audit CLI for Academic Review Manuscripts (.docx) & Response Letters.

Usage:
  python audit_docx_review.py --clean paper_Clean.docx [--track paper_TrackChanges.docx] [--response Response.docx]
"""

from __future__ import annotations

import argparse
import re
import sys
import zipfile
import xml.etree.ElementTree as ET

W_NS = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
W = f"{{{W_NS}}}"


def load_root(path: str) -> ET.Element:
    with zipfile.ZipFile(path, "r") as z:
        return ET.fromstring(z.read("word/document.xml"))


def accepted_text(el: ET.Element) -> str:
    out: list[str] = []

    def walk(node: ET.Element) -> None:
        if node.tag == f"{W}del":
            return
        if node.tag == f"{W}t" and node.text:
            out.append(node.text)
        for ch in node:
            walk(ch)

    walk(el)
    return "".join(out)


def check_nested_rev(root: ET.Element) -> int:
    nested = 0
    for tag in (f"{W}ins", f"{W}del"):
        for node in root.iter(tag):
            for desc in list(node.iter())[1:]:
                if desc.tag in (f"{W}ins", f"{W}del"):
                    nested += 1
    return nested


def get_styled_spans(p_el: ET.Element) -> list[tuple[str, bool]]:
    spans: list[tuple[str, bool]] = []
    for r in p_el.findall(f"{W}r"):
        rpr = r.find(f"{W}rPr")
        is_i = rpr is not None and rpr.find(f"{W}i") is not None
        t = "".join(x.text or "" for x in r.findall(f"{W}t"))
        if t:
            if spans and spans[-1][1] == is_i:
                spans[-1] = (spans[-1][0] + t, is_i)
            else:
                spans.append((t, is_i))
    return spans


def norm_surname(s: str) -> str:
    for a, b in [("č", "c"), ("ö", "o"), ("ü", "u"), ("ä", "a"), ("é", "e"), ("á", "a"), ("ó", "o"), ("ñ", "n"), ("í", "i")]:
        s = s.replace(a, b)
    return s.lower()


def main() -> int:
    ap = argparse.ArgumentParser(description="Forensic quality & AI-trace audit for review .docx manuscripts")
    ap.add_argument("--clean", required=True, help="Path to clean .docx manuscript")
    ap.add_argument("--track", default=None, help="Optional path to TrackChanges .docx manuscript")
    ap.add_argument("--response", default=None, help="Optional path to Response_to_Reviewers.docx")
    args = ap.parse_args()

    errors = 0
    warnings = 0

    cl_root = load_root(args.clean)
    cl_acc = accepted_text(cl_root)
    body = cl_root.find(f"{W}body")

    print("=== 1. OOXML & TRACK-CHANGES INTEGRITY ===")
    clean_revs = len(list(cl_root.iter(f"{W}ins"))) + len(list(cl_root.iter(f"{W}del")))
    print(f"  Clean rev nodes: {clean_revs} | Tables: {len(list(cl_root.iter(f'{W}tbl')))} | Drawings: {len(list(cl_root.iter(f'{W}drawing')))}")
    if clean_revs > 0:
        print("  [ERROR] Clean .docx still contains unaccepted Track Changes nodes!")
        errors += 1

    if args.track:
        tc_root = load_root(args.track)
        tc_acc = accepted_text(tc_root)
        nested = check_nested_rev(tc_root)
        parity = tc_acc == cl_acc
        print(f"  TrackChanges accepted == Clean: {parity} | Nested ins/del: {nested} | ins={len(list(tc_root.iter(f'{W}ins')))} del={len(list(tc_root.iter(f'{W}del')))}")
        if not parity or nested > 0:
            print("  [ERROR] TrackChanges parity mismatch or nested ins/del!")
            errors += 1

    # Split body into main text and references
    prose_paras: list[tuple[int, str]] = []
    all_main_chunks: list[str] = []
    ref_paras: list[tuple[int, str]] = []
    in_refs = False
    for idx, el in enumerate(body):
        if el.tag == f"{W}p":
            t = accepted_text(el).strip()
            if t == "References":
                in_refs = True
                continue
            if not t:
                continue
            if in_refs:
                ref_paras.append((idx, t))
            else:
                prose_paras.append((idx, t))
                all_main_chunks.append(t)
        elif el.tag == f"{W}tbl" and not in_refs:
            all_main_chunks.append(accepted_text(el))

    main_text = "\n".join(all_main_chunks)

    print("\n=== 2. BIBLIOGRAPHY & BIDIRECTIONAL CITATION CHECK ===")
    print(f"  Total references: {len(ref_paras)}")
    parsed_refs: list[tuple[str, str, str]] = []
    ref_keys: list[tuple[str, int, str]] = []
    for idx, rp in ref_paras:
        m = re.match(r"^([^,]+),\s*([A-Za-z\.]+).*?\((\d{4})([a-z]?)\)", rp)
        if m:
            sur, yr = m.group(1).strip(), m.group(3) + m.group(4)
            parsed_refs.append((sur, yr, rp))
            ref_keys.append((norm_surname(sur), int(m.group(3)), m.group(4)))
        else:
            mc = re.match(r"^([A-Za-z0-9\-]+)\s*\((\d{4})([a-z]?)\)", rp)
            if mc:
                sur, yr = mc.group(1), mc.group(2) + mc.group(3)
                parsed_refs.append((sur, yr, rp))
                ref_keys.append((norm_surname(sur), int(mc.group(2)), mc.group(3)))
            else:
                print(f"  [WARN] Unparsed reference [P{idx}]: {rp[:80]}")
                warnings += 1

        # Ref formatting anomalies
        if re.search(r"[a-z][0-9]+,\s*[0-9e]", rp):
            print(f"  [ERROR] Missing space before volume [P{idx}]: {rp[:100]}")
            errors += 1
        m_title = re.search(r"\(\d{4}[a-z]?\)\.\s+([^.]+)\.", rp)
        if m_title:
            caps = [w for w in m_title.group(1).split()[1:] if len(w) > 3 and w[0].isupper() and not w.isupper()]
            if len(caps) >= 5:
                print(f"  [WARN] Possible Title-Case reference [P{idx}]: {m_title.group(1)}")
                warnings += 1

    for i in range(len(ref_keys) - 1):
        if ref_keys[i][0] > ref_keys[i + 1][0]:
            print(f"  [ERROR] Alphabetical sort violation: {ref_keys[i]} > {ref_keys[i + 1]}")
            errors += 1

    uncited = [
        (s, y) for s, y, _ in parsed_refs
        if not re.search(re.escape(s) + r"(?:\s+and\s+[A-Z][^\d,\)]+|\s+et\s+al\.)?,?\s*(?:\()?(?:[0-9]{4}[a-z]?,\s*)*" + re.escape(y), main_text)
    ]
    ref_set = {(s, y) for s, y, _ in parsed_refs}
    missing = set()
    for m in re.finditer(r"([A-Z][A-Za-zÀ-ž\-]+)(?:\s+and\s+[A-Z][A-Za-zÀ-ž\-]+|\s+et\s+al\.)(?:,?\s*\(?|\s+\()((?:19|20)\d{2}[a-z]?(?:,\s*(?:19|20)\d{2}[a-z]?)*)", main_text):
        for y in (x.strip() for x in m.group(2).split(",")):
            if (m.group(1), y) not in ref_set:
                missing.add((m.group(1), y))
    print(f"  Uncited refs: {len(uncited)} {uncited[:5]} | Missing refs: {len(missing)} {sorted(missing)[:5]}")
    if uncited or missing:
        errors += 1

    print("\n=== 3. FIGURE & TABLE SEQUENTIAL CALLOUT ORDER ===")
    fig_order: list[str] = []
    for m in re.finditer(r"\bFigure\s+(\d[A-D]?)\b", main_text):
        if main_text[m.start():m.start() + 10].endswith("."):
            continue
        if m.group(1) not in fig_order:
            fig_order.append(m.group(1))
    tbl_order: list[str] = []
    for m in re.finditer(r"\bTable\s+(\d+)\b", main_text):
        if main_text[m.start():m.start() + 8].endswith("."):
            continue
        if m.group(1) not in tbl_order:
            tbl_order.append(m.group(1))
    print(f"  Figures: {fig_order}")
    print(f"  Tables : {tbl_order}")
    if tbl_order != sorted(tbl_order, key=int):
        print("  [ERROR] Tables are cited out of numerical order!")
        errors += 1

    print("\n=== 4. CHEMICAL FORMULAS, LATIN PHRASES & STRAY MARKUP ===")
    unformatted_chem = []
    for p in cl_root.iter(f"{W}p"):
        pt = accepted_text(p)
        for m in re.finditer(r"\b(Na\+|K\+|Ca2\+|Mg2\+|Al3\+|Fe2\+|Fe3\+|NH4\+|NO3-|N2|CO2|O2|H2O2)\b", pt):
            has_va = any(r.find(f"{W}rPr/{W}vertAlign") is not None for r in p.iter(f"{W}r"))
            if not has_va:
                unformatted_chem.append((m.group(0), pt[:80]))
    print(f"  Unformatted chemical/ionic symbols: {len(unformatted_chem)}")
    if unformatted_chem:
        for c in unformatted_chem[:5]:
            print("   ", c)
        errors += 1

    latin_missing = []
    in_r = False
    for idx, el in enumerate(body):
        if el.tag == f"{W}p":
            ft = accepted_text(el).strip()
            if ft == "References":
                in_r = True
                continue
            if in_r:
                continue
            for st, is_i in get_styled_spans(el):
                for lat in ("in situ", "de novo", "in vitro", "in vivo", "cis-regulatory"):
                    if re.search(r"\b" + re.escape(lat) + r"\b", st) and not is_i:
                        latin_missing.append((f"P{idx}", lat))
    print(f"  Unitalicized Latin terms in prose: {len(latin_missing)} {latin_missing}")
    if latin_missing:
        warnings += 1

    stray = [s for s in re.findall(r"(?:\*\*[^*\n]+\*\*|\^\{[^}]+\}|_\{[^}]+\})", main_text)]
    print(f"  Stray unparsed markup tokens: {len(stray)} {stray[:5]}")
    if stray:
        errors += 1

    print("\n=== 5. AI WRITING TRACE DIAGNOSTICS ===")
    prose_only = "\n".join(t for _, t in prose_paras[4:])
    em_dashes = prose_only.count("—")
    print(f"  Em dashes ('—') in prose: {em_dashes}")
    if em_dashes > 0:
        warnings += 1

    tells = [
        ("not simply", 0), ("not merely", 0), ("does not by itself", 0), ("does not automatically", 0),
        ("cornerstone", 0), ("proving ground", 0), ("serves as", 0), ("serve as", 0),
        ("unlock", 0), ("unleash", 0), ("high-value frontier", 0), ("emerging frontiers", 0),
        ("underscoring", 0), ("illustrating", 0), ("highlighting", 0), ("together, these", 0),
        ("rather than", 3), ("alongside", 2),
    ]
    for phrase, max_ok in tells:
        cnt = len(re.findall(r"\b" + re.escape(phrase) + r"\b", prose_only, re.I))
        flag = " [WARN]" if cnt > max_ok else ""
        if cnt > 0 or max_ok == 0:
            if cnt > max_ok:
                warnings += 1
            if cnt > 0:
                print(f"  {phrase!r:26s}: {cnt:2d} (target <= {max_ok}){flag}")

    long_sents = []
    for idx, t in prose_paras:
        if t.startswith("Figure ") or idx <= 13:
            continue
        for s in re.split(r"(?<=[.!?])\s+(?=[A-Z])", t):
            s_prose = re.sub(r"\([^)]*\d{4}[^)]*\)", "", s)
            wc = len(s_prose.split())
            if wc > 50:
                long_sents.append((idx, wc, s[:90]))
    print(f"  Prose sentences >50 non-citation words (excl. legends): {len(long_sents)}")
    for idx, wc, prev in long_sents[:5]:
        print(f"    [P{idx}] ({wc}w): {prev}...")

    if args.response:
        print("\n=== 6. RESPONSE LETTER CONSISTENCY CHECK ===")
        resp_root = load_root(args.response)
        resp_txt = "\n".join(accepted_text(p) for p in resp_root.iter(f"{W}p"))
        resp_em = resp_txt.count("—")
        resp_stray = re.findall(r"(?:\*\*[^*\n]+\*\*|\^\{[^}]+\}|_\{[^}]+\}|\x60)", resp_txt)
        # Compare first and last author surname from manuscript [P1]
        ms_author_p = prose_paras[1][1] if len(prose_paras) > 1 else ""
        ms_surnames = re.findall(r"([A-Z][a-z]+)(?:[0-9,\*]+|$)", ms_author_p)
        resp_auth_lines = [l for l in resp_txt.splitlines() if l.startswith("Authors:")]
        resp_auth_line = resp_auth_lines[0] if resp_auth_lines else ""
        missing_coauthors = [s for s in ms_surnames if s not in resp_auth_line]
        print(f"  Response em dashes: {resp_em} | Stray markup: {len(resp_stray)} | Missing manuscript co-authors: {missing_coauthors}")
        if resp_stray or missing_coauthors:
            errors += 1

    print(f"\nAUDIT SUMMARY: {errors} error(s), {warnings} warning(s).")
    return 1 if errors > 0 else 0


if __name__ == "__main__":
    sys.exit(main())
