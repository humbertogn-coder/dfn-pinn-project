#!/usr/bin/env python
"""Write the DOI of the Zenodo record into the files that announce it.

    python paper/jes_revision/zenodo/set_doi.py 10.5281/zenodo.1234567

Run it after reserving the DOI in the Zenodo draft and before the release commit.  For a new version of the record,
run it again with the DOI of that version: it replaces the words "DOI to be added" or the DOI of the earlier version
in README.md, paper/jes_revision/README.md and paper/jes_revision/zenodo/README_DEPOSIT.md, and adds
the `doi` field to CITATION.cff.  Standard library only.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
FILES = ("README.md", "paper/jes_revision/README.md", "paper/jes_revision/zenodo/README_DEPOSIT.md")
PLACEHOLDER = "DOI to be added"
EARLIER = re.compile(r"https://doi\.org/10\.5281/zenodo\.\d+")


def main(argv):
    if len(argv) != 2 or not re.fullmatch(r"10\.\d{4,9}/[^\s]+", argv[1]):
        raise SystemExit("usage: set_doi.py 10.5281/zenodo.<number>")
    doi = argv[1]
    for name in FILES:
        p = REPO / name
        text = p.read_text(encoding="utf-8")
        n = text.count(PLACEHOLDER)
        text = text.replace(PLACEHOLDER, f"https://doi.org/{doi}")
        text, m = EARLIER.subn(f"https://doi.org/{doi}", text)       # DOI of an earlier version of the record
        if n + m == 0:
            print(f"{name}: no placeholder and no earlier DOI found")
            continue
        p.write_text(text, encoding="utf-8", newline="\n")
        print(f"{name}: {n + m} replaced")
    p = REPO / "CITATION.cff"
    text = p.read_text(encoding="utf-8")
    if re.search(r"^doi:", text, flags=re.M):
        text = re.sub(r"^doi:.*$", f'doi: "{doi}"', text, flags=re.M)
    else:
        text = text.replace("\nversion:", f'\ndoi: "{doi}"\nversion:', 1)
    p.write_text(text, encoding="utf-8", newline="\n")
    print("CITATION.cff: doi written")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
