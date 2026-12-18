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
        print("written", dst / name)


if __name__ == "__main__":
    main()
