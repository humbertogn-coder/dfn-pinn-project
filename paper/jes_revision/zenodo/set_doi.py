#!/usr/bin/env python
"""Write the DOI of the Zenodo record into the files that announce it.

    python paper/jes_revision/zenodo/set_doi.py 10.5281/zenodo.1234567

Run it once, after reserving the DOI in the Zenodo draft and before the release commit.  It replaces the words
"DOI to be added" in README.md, paper/jes_revision/README.md and paper/jes_revision/zenodo/README_DEPOSIT.md, and adds
the `doi` field to CITATION.cff.  Standard library only.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
FILES = ("README.md", "paper/jes_revision/README.md", "paper/jes_revision/zenodo/README_DEPOSIT.md")
PLACEHOLDER = "DOI to be added"


def main(argv):
    if len(argv) != 2 or not re.fullmatch(r"10\.\d{4,9}/[^\s]+", argv[1]):
        raise SystemExit("usage: set_doi.py 10.5281/zenodo.<number>")
    doi = argv[1]
    for name in FILES:
        p = REPO / name
        text = p.read_text(encoding="utf-8")
        n = text.count(PLACEHOLDER)
        if n == 0:
            print(f"{name}: no placeholder found (already set?)")
            continue
        p.write_text(text.replace(PLACEHOLDER, f"https://doi.org/{doi}"), encoding="utf-8", newline="\n")
        print(f"{name}: {n} replaced")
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
