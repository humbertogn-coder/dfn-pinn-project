#!/usr/bin/env python
"""Build the numbered manuscript and Supporting Information of the JES revision from their sources.

    python paper/jes_revision/build.py

src/manuscript_src.md and src/si_src.md cite references by stable keys, e.g. [@O08;@N12] (keys of the revision plan:
O01-O30 original references, N01-N33 new references; D.. = data sources taken from the database record).  This script
numbers the references in order of first appearance (each document has its own list, as required for a separate
Supporting Information file), writes manuscript.md, supporting_information.md and reference_crosswalk.md (number, key,
DOI, status of the metadata).  Reference entries are in references.json; nothing is added to them here.
"""
from __future__ import annotations

import datetime
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
REFS = json.loads((HERE / "references.json").read_text())
CITE = re.compile(r"\[((?:@[A-Z]\d+;?)+)\]")


def ranges(nums):
    nums = sorted(set(nums))
    out, i = [], 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
            j += 1
        out.append(str(nums[i]) if j == i else (f"{nums[i]},{nums[j]}" if j == i + 1 else f"{nums[i]}–{nums[j]}"))
        i = j + 1
    return ",".join(out)


TAB = re.compile(r"\{\{TABLE:([a-z_0-9]+)\}\}")
TNUM = re.compile(r"\{\{T:([a-z_0-9]+)\}\}")


def table_numbers():
    """Number the SI tables in the order of their captions ('**Table S{{T:name}}.**') in src/si_src.md."""
    text = (HERE / "src" / "si_src.md").read_text()
    order = []
    for m in re.finditer(r"\*\*Table S\{\{T:([a-z_0-9]+)\}\}\.\*\*", text):
        if m.group(1) in order:
            raise SystemExit(f"table label defined twice: {m.group(1)}")
        order.append(m.group(1))
    return {k: i + 1 for i, k in enumerate(order)}


def build(src, dst, prefix="", tnum=None):
    text = (HERE / "src" / src).read_text()
    text = TAB.sub(lambda m: (HERE / "src" / "si_tables" / f"{m.group(1)}.md").read_text().rstrip(), text)
    missing = sorted({k for k in TNUM.findall(text) if k not in tnum})
    if missing:
        raise SystemExit(f"{src}: table labels without a caption in the SI: {missing}")
    text = TNUM.sub(lambda m: str(tnum[m.group(1)]), text)
    order = []
    for m in CITE.finditer(text):
        for k in m.group(1).replace("@", "").split(";"):
            if k and k not in order:
                if k not in REFS:
                    raise SystemExit(f"{src}: unknown reference key {k}")
                order.append(k)
    num = {k: i + 1 for i, k in enumerate(order)}
    text = CITE.sub(lambda m: "[" + prefix + ranges([num[k] for k in m.group(1).replace("@", "").split(";") if k]) + "]", text)
    # "1." lines form a numbered list; "S1." lines are not a list marker, so each needs its own paragraph
    reflist = ("\n\n" if prefix else "\n").join(f"{prefix}{num[k]}. {REFS[k]['text']}" for k in order)
    text = text.replace("{{REFERENCES}}", reflist).replace("{{DATE}}", datetime.date.today().isoformat())
    (HERE / dst).write_text(text)
    return order, num


def main():
    cross = ["# Reference crosswalk", "",
             "Final reference numbers against the stable keys of the revision plan and the DOI of each entry. Entries are "
             "typeset without hyperlinks in the reference lists; this table preserves the DOI. Status notes mark metadata "
             "that the authors must complete or verify against the source before submission.", ""]
    tnum = table_numbers()
    (HERE / "table_numbers.json").write_text(json.dumps(tnum, indent=1))
    for src, dst, prefix, title in (("manuscript_src.md", "manuscript.md", "", "Manuscript"),
                                    ("si_src.md", "supporting_information.md", "S", "Supporting Information")):
        if not (HERE / "src" / src).exists():
            continue
        order, num = build(src, dst, prefix, tnum)
        cross += [f"## {title} ({len(order)} references)", "", "| No. | Key | DOI | Status of the metadata |", "| --- | --- | --- | --- |"]
        cross += [f"| {prefix}{num[k]} | {k} | {REFS[k]['doi']} | {REFS[k]['status']} |" for k in order]
        cross.append("")
        print(dst, len(order), "references")
    used = set()
    for src in ("manuscript_src.md", "si_src.md"):
        if (HERE / "src" / src).exists():
            used |= set(re.findall(r"@([A-Z]\d+)", (HERE / "src" / src).read_text()))
    cross += ["## Entries of the ledger that are not cited", "", ", ".join(sorted(set(REFS) - used)) or "none", ""]
    (HERE / "reference_crosswalk.md").write_text("\n".join(cross))


if __name__ == "__main__":
    main()
