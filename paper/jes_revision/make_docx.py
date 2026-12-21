#!/usr/bin/env python
"""Word versions of the built manuscript and Supporting Information (pandoc; equations as Word equations).

    python paper/jes_revision/make_docx.py [output directory]

The markdown is preprocessed for Word only: LaTeX blocks become display equations and the plain-text subscripts of the
symbols (V_ref, Q_n, F_obs, g_S, ...) become real subscripts.  The text is not changed otherwise.
"""
from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SUB = re.compile(r"(?<![\w`])((?:V′|[VQFNIrqdxemPδζφ]|mg|g))_(ref|n|mid|cut|obs|scale|bal|S|i|s|m|e|min)(?!\w)")


def prep(text):
    out, code = [], False
    lines = text.split("\n")
    i = 0
    while i < len(lines):
        ln = lines[i]
        if ln.strip() == "```latex":
            j = i + 1
            while lines[j].strip() != "```":
                j += 1
            out += ["$$", *lines[i + 1:j], "$$"]
            i = j + 1
            continue
        if ln.strip().startswith("```"):
            code = not code
        if not code:
            parts = re.split(r"(`[^`]*`)", ln)             # leave inline code (file names, commands) untouched
            ln = "".join(p if p.startswith("`") else SUB.sub(r"\1~\2~", p) for p in parts)
        out.append(ln)
        i += 1
    return "\n".join(out)


TABLE_PROPS = ('<w:tblLayout w:type="autofit"/>'
               '<w:tblCellMar><w:left w:w="72" w:type="dxa"/><w:right w:w="72" w:type="dxa"/></w:tblCellMar>')


def table_props(t):
    """Table properties in the order of the WordprocessingML schema: alignment after the width, then the automatic
    layout and 0.05-inch cell margins (the column widths of make_si_tables.py assume these margins), then tblLook."""
    m = re.search(r"<w:tblPr>.*?</w:tblPr>", t, flags=re.S)
    if not m:
        return t
    pr = re.sub(r"<w:tblLayout[^>]*/>|<w:tblCellMar>.*?</w:tblCellMar>", "", m.group(0), flags=re.S)
    jc = re.search(r"<w:jc [^>]*/>", pr)
    if jc and "<w:tblW" in pr:
        pr = pr.replace(jc.group(0), "", 1)
        pr = re.sub(r"(<w:tblW [^>]*/>)", lambda w: w.group(1) + jc.group(0), pr, count=1)
    pr = pr.replace("<w:tblLook", TABLE_PROPS + "<w:tblLook", 1) if "<w:tblLook" in pr else pr.replace("</w:tblPr>", TABLE_PROPS + "</w:tblPr>")
    return t[:m.start()] + pr + t[m.end():]


def keep_with_next(xml):
    """Keep a table caption (the paragraph just before a table) and every picture on the page of what follows them."""
    def add(par):
        if "<w:keepNext" in par:
            return par
        m = re.match(r"<w:p(?:\s[^>]*)?>", par)
        head, rest = par[:m.end()], par[m.end():]
        if rest.startswith("<w:pPr>"):
            st = re.match(r"<w:pPr>(<w:pStyle [^>]*/>)?", rest)
            return head + rest[:st.end()] + "<w:keepNext/>" + rest[st.end():]
        return head + "<w:pPr><w:keepNext/></w:pPr>" + rest
    par = r"<w:p(?:\s[^>]*)?>(?:(?!<w:p[\s>]).)*?</w:p>"
    xml = re.sub(f"({par})(?=<w:tbl>)", lambda m: add(m.group(1)), xml, flags=re.S)
    return re.sub(par, lambda m: add(m.group(0)) if "<w:drawing>" in m.group(0) else m.group(0), xml, flags=re.S)


def table_rows(docx, size_half_points=16):
    """Repeat the first row of every table on each page, keep rows from breaking across pages, set the table text to
    8 pt, narrow the cell margins and let Word fit the columns to their content (wide SI tables otherwise split words
    across lines); keep captions with their tables and pictures with their captions."""
    import shutil
    import tempfile
    import zipfile
    with zipfile.ZipFile(docx) as z:
        items = {n: z.read(n) for n in z.namelist()}
    xml = items["word/document.xml"].decode("utf8")

    def row(m, header):
        tr = m.group(0)
        props = "<w:cantSplit/>" + ("<w:tblHeader/>" if header and "<w:tblHeader" not in tr else "")
        if "<w:trPr>" in tr[:200]:
            return tr.replace("<w:trPr>", "<w:trPr>" + props, 1)
        return re.sub(r"^<w:tr(\s[^>]*)?>", lambda t: t.group(0) + "<w:trPr>" + props + "</w:trPr>", tr, count=1)

    sz = f'<w:sz w:val="{size_half_points}"/><w:szCs w:val="{size_half_points}"/>'

    def runs(t):
        t = re.sub(r"<w:r>(?!<w:rPr>)", "<w:r><w:rPr>" + sz + "</w:rPr>", t)
        return re.sub(r"<w:r>(<w:rPr>)(?![^<]*<w:sz )", lambda m: "<w:r>" + m.group(1) + sz, t)

    def tbl(m):
        t, first = m.group(0), [True]

        def one(r):
            h, first[0] = first[0], False
            return row(r, h)
        t = re.sub(r"<w:tr(?:\s[^>]*)?>.*?</w:tr>", one, t, flags=re.S)
        return runs(table_props(t))
    xml = re.sub(r"<w:tbl>.*?</w:tbl>", tbl, xml, flags=re.S)
    items["word/document.xml"] = keep_with_next(xml).encode("utf8")
    fd, tmp = tempfile.mkstemp(suffix=".docx")
    with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as z:
        for n, b in items.items():
            z.writestr(n, b)
    shutil.move(tmp, docx)


def main():
    args = [a for a in sys.argv[1:] if a != "--plain"]
    plain = "--plain" in sys.argv          # equations kept as LaTeX text and symbols as typed (for import into other editors)
    dst = Path(args[0]) if args else HERE / "docx"
    dst.mkdir(parents=True, exist_ok=True)
    if plain:
        for src, name in (("manuscript.md", "manuscript_plain.docx"), ("supporting_information.md", "supporting_information_plain.docx")):
            subprocess.run(["pandoc", "-f", "gfm", "-t", "docx", "--resource-path", str(HERE), "-o", str(dst / name), str(HERE / src)], check=True)
            print("written", dst / name)
        return
    for src, name in (("manuscript.md", "LiSPAN_JES_manuscript_revised.docx"), ("supporting_information.md", "LiSPAN_JES_supporting_information_revised.docx")):
        tmp = HERE / f"_{src}"
        tmp.write_text(prep((HERE / src).read_text()))
        subprocess.run(["pandoc", "-f", "markdown+pipe_tables+subscript-superscript-implicit_figures-citations", "-t", "docx", "--resource-path", str(HERE),
                        "-o", str(dst / name), str(tmp)], check=True)
        tmp.unlink()
        table_rows(dst / name)
        print("written", dst / name)


if __name__ == "__main__":
    main()
