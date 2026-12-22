#!/usr/bin/env python
"""Check the inputs of the analysis that are not in the repository, with SHA-256 checksums and package versions.

    export SPANDB=/path/to/spandb_final                       # database snapshot (db/*.csv and curves/*.csv)
    python paper/jes_revision/check_inputs.py                 # compare with inputs_sha256.json
    python paper/jes_revision/check_inputs.py --public        # only the inputs of the public deposit (no database)
    python paper/jes_revision/check_inputs.py --write         # record the checksums (refused when an input is missing)

Levels of reproduction (README.md):
1. From the frozen results in paper/jes_revision/results/: tables, manifest and most figures. Needs only the repository.
2. With the public deposit (trained weights, simulated test, fits without the digitized points): the surrogate itself
   and the tests against the finite-volume solver.
3. From the database snapshot and the complete fits: every analysis script. The snapshot and the digitized curves are
   not public.
A missing input, an input that differs from the ledger and an input without an entry in the ledger are errors (exit
code 1); each is reported with the path where it is expected.  Nothing is downloaded.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib
import json
import os
import platform
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
LEDGER = HERE / "inputs_sha256.json"
RUNS = ("geo_v5_warm_s0", "geo_v5_warm_s1", "geo_v5_s0", "geo_v5_s1")


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def tree_sha(files) -> str:
    """Checksum of a set of files: SHA-256 over the sorted 'relative path  sha256' lines."""
    h = hashlib.sha256()
    for rel, p in sorted(files):
        h.update(f"{rel}  {sha(p)}\n".encode())
    return h.hexdigest()


def inputs():
    sp = os.environ.get("SPANDB")
    out = {}
    if sp:
        root = Path(sp)
        out["spandb/db"] = ("tree", [(p.name, p) for p in sorted((root / "db").glob("*.csv"))], root / "db")
        out["spandb/curves"] = ("tree", [(p.name, p) for p in sorted((root / "curves").glob("*.csv"))], root / "curves")
    else:
        out["spandb/db"] = ("missing", [], "environment variable SPANDB (database snapshot) not set")
        out["spandb/curves"] = ("missing", [], "environment variable SPANDB (database snapshot) not set")
    for r in RUNS:
        p = REPO / "results" / "lispan_geo_runs" / r / "best.pt"
        out[f"weights/{r}/best.pt"] = ("file", [(p.name, p)], p)
        m = REPO / "results" / "lispan_geo_runs" / r / "best_metrics.json"
        out[f"weights/{r}/best_metrics.json"] = ("file", [(m.name, m)], m)
    d = REPO / "results" / "lispan" / "spandb_v5_rt"
    out["rate_fits/spandb_v5_rt"] = ("tree", [(p.name, p) for p in sorted(d.glob("*.json"))], d)
    p = REPO / "results" / "lispan" / "geometry" / "known_truth_v5_0.2+2.json"
    out["known_truth_v5_0.2+2.json"] = ("file", [(p.name, p)], p)
    d = REPO / "results" / "lispan" / "cycles" / "spandb_v5_cycles_all"
    out["cycle_fits/spandb_v5_cycles_all"] = ("tree", [(p.name, p) for p in sorted(d.glob("*.json"))], d)
    return out


def versions():
    v = {"python": platform.python_version()}
    for m in ("numpy", "scipy", "pandas", "statsmodels", "matplotlib", "torch"):
        try:
            v[m] = importlib.import_module(m).__version__
        except Exception:                                          # noqa: BLE001
            v[m] = "not installed"
    return v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true", help="record the checksums of the inputs at hand in inputs_sha256.json")
    ap.add_argument("--public", action="store_true",
                    help="check only the inputs of the public deposit: weights and the simulated test (the fits of the deposit carry "
                         "no digitized points and have their own checksums in SHA256SUMS)")
    a = ap.parse_args()
    found, missing = {}, []
    todo = inputs()
    if a.public:
        todo = {k: v for k, v in todo.items() if k.startswith("weights/") or k.startswith("known_truth")}
    for name, (kind, files, where) in todo.items():
        present = [(rel, p) for rel, p in files if p.exists()]
        if kind == "missing" or not present or (kind == "file" and len(present) != len(files)):
            missing.append((name, str(where)))
            continue
        found[name] = {"files": len(present), "sha256": sha(present[0][1]) if kind == "file" else tree_sha(present)}
    ver = versions()
    print("versions:", ", ".join(f"{k} {v}" for k, v in ver.items()))
    if a.write:
        if missing or a.public:
            for name, where in missing:
                print(f"{'MISSING':12s} {name}: expected at {where}")
            print(f"{LEDGER.name} not written: the ledger is recorded only with every input at hand")
            return 1
        LEDGER.write_text(json.dumps({"inputs": found, "versions_when_written": ver}, indent=1) + "\n", encoding="utf-8", newline="\n")
        print(f"written {LEDGER.name}: {len(found)} inputs")
        return 0
    ref = json.loads(LEDGER.read_text(encoding="utf-8"))["inputs"] if LEDGER.exists() else {}
    bad = unknown = 0
    for name, rec in found.items():
        exp = ref.get(name)
        state = "NO REFERENCE" if exp is None else ("ok" if exp["sha256"] == rec["sha256"] and exp["files"] == rec["files"] else "DIFFERENT")
        bad += state == "DIFFERENT"
        unknown += state == "NO REFERENCE"
        print(f"{state:12s} {name} ({rec['files']} files)")
    for name, where in missing:
        print(f"{'MISSING':12s} {name}: expected at {where}")
    print(f"{len(found)} inputs found, {len(missing)} missing, {bad} different from {LEDGER.name}, {unknown} without a reference")
    return 1 if (missing or bad or unknown) else 0


if __name__ == "__main__":
    sys.exit(main())
