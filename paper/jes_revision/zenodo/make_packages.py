#!/usr/bin/env python
"""Build the files of the Zenodo deposit that are not in the Git repository.

    python paper/jes_revision/zenodo/make_packages.py [--out zenodo_packages] [--restricted] [--code]
    python paper/jes_revision/zenodo/make_packages.py --finalize <folder with the public files> --tag lispan-jes-v1.1.1 [--split-mib 20]

The second form needs only Git: it adds the code archive of the tagged commit to a folder of public files written
earlier, writes the commit into README.md and PUBLIC_MANIFEST.json and rewrites SHA256SUMS.  With --split-mib N the
code archive is written as parts of at most N MiB (LiSPAN_code_and_results.zip.001, .002, ...), for uploads that fail
with one large file; README.md then explains how to join them and gives the checksum of the joined file.

Public packages (written to <out>/public/):
    LiSPAN_weights.zip                trained surrogates: best.pt, metrics, configuration and training history of the four
                                      runs of the geometry-dependent surrogate, and the fixed-geometry surrogate when present
    LiSPAN_fits_without_curves.zip    stored rate fits and cycle fits of the continuum model, one JSON per cell, WITHOUT the
                                      digitized points (keys q, V, V_data) and without the model curves sampled on them (V_fit)
    LiSPAN_simulated_tests.zip        simulated tests of the parameter recovery and of the cycle fits (finite-volume data,
                                      no published curve)
    LiSPAN_code_and_results.zip       `git archive` of HEAD (with --code; needs a clean working tree)
    README.md, RESULTS_MAP.md, DATA_DICTIONARY.md, LICENSE, LICENSE-DATA, SHA256SUMS, PUBLIC_MANIFEST.json

Restricted packages (with --restricted, written to <out>/restricted/; NOT for upload unless their release is approved):
    LiSPAN_database_tables.zip        $SPANDB/db/*.csv
    LiSPAN_curves.zip                 $SPANDB/curves/*.csv (digitized published curves)
    LiSPAN_fits_complete.zip          the fits with their points, as used by the analysis scripts

The weights and the simulated test are stored under their paths in the repository, so that unpacking the two archives
at the repository root puts every file where the scripts read it.  The fits without points are stored under
fits_without_curves/ and are not read by any script.
The archives are written with fixed timestamps and sorted entries, so that the same inputs give the same checksums.
The script uses the standard library only and changes nothing outside <out>.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
RUNS = ("geo_v5_warm_s0", "geo_v5_warm_s1", "geo_v5_s0", "geo_v5_s1")
RUN_FILES = ("best.pt", "best_metrics.json", "config.json", "final_metrics.json", "history.json")
FIXED = ("results/lispan_chem_runs/chem_v4_warm_salt_s0", ("final.pt", "config.json", "final_metrics.json"))
POINT_KEYS = ("q", "V", "V_data", "V_fit")
STAMP = (2026, 1, 1, 0, 0, 0)
# files leave Git with the line endings stored in the repository (LF), also on Windows
LF = ("-c", "core.autocrlf=false", "-c", "core.eol=lf")
DOCUMENTS = (("paper/jes_revision/zenodo/README_DEPOSIT.md", "README.md"), ("paper/jes_revision/RESULTS_MAP.md", "RESULTS_MAP.md"),
             ("paper/jes_revision/DATA_DICTIONARY.md", "DATA_DICTIONARY.md"), ("LICENSE", "LICENSE"), ("LICENSE-DATA", "LICENSE-DATA"))
# paths that .gitattributes keeps out of `git archive` (third-party digitized curves, internal notes, drafts)
EXCLUDED_FROM_ARCHIVE = ("data/literature_span/", "data/span_natmater2026/", "results/lispan/paper_digitized/", "paper/manuscript/",
                         "docs/PROJECT_STATE_snapshot.md", "AGENTS.md")


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def strip_points(obj, counts):
    """Copy of a fit record without the arrays of points; the number of points of each curve is kept."""
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            if k in POINT_KEYS and isinstance(v, list) and all(isinstance(x, (int, float)) or x is None for x in v):
                counts[k] = counts.get(k, 0) + 1
                if k == "q":
                    out["n_points"] = len(v)
                continue
            out[k] = strip_points(v, counts)
        return out
    if isinstance(obj, list):
        return [strip_points(x, counts) for x in obj]
    return obj


def has_points(obj):
    if isinstance(obj, dict):
        return any((k in POINT_KEYS and isinstance(v, list) and len(v) > 0 and all(isinstance(x, (int, float)) or x is None for x in v))
                   or has_points(v) for k, v in obj.items())
    if isinstance(obj, list):
        return any(has_points(x) for x in obj)
    return False


def write_zip(path: Path, members):
    """members: iterable of (name in the archive, bytes)."""
    listing = []
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for name, data in sorted(members):
            info = zipfile.ZipInfo(name, date_time=STAMP)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            z.writestr(info, data)
            listing.append({"path": name, "bytes": len(data), "sha256": sha(data)})
    return listing


def weights():
    out, missing = [], []
    for r in RUNS:
        for f in RUN_FILES:
            p = REPO / "results" / "lispan_geo_runs" / r / f
            (out if p.exists() else missing).append((f"results/lispan_geo_runs/{r}/{f}", p))
    d, files = FIXED
    for f in files:
        p = REPO / d / f
        if p.exists():
            out.append((f"{d}/{f}", p))
    need = [n for n, p in missing if n.endswith(("best.pt", "best_metrics.json"))]
    if need:
        raise SystemExit("missing weights: " + ", ".join(need))
    return [(n, p.read_bytes()) for n, p in out]


def fits(strip=True):
    out, counts = [], {}
    for sub, d in (("rate_fits", REPO / "results/lispan/spandb_v5_rt"), ("cycle_fits", REPO / "results/lispan/cycles/spandb_v5_cycles_all")):
        files = sorted(d.glob("*.json"))
        if not files:
            raise SystemExit(f"no fit files in {d}")
        for p in files:
            if strip:
                rec = strip_points(json.loads(p.read_text(encoding="utf-8")), counts)
                assert not has_points(rec), p
                out.append((f"fits_without_curves/{sub}/{p.name}", (json.dumps(rec, indent=1, ensure_ascii=False) + "\n").encode()))
            else:
                out.append((f"fits_complete/{sub}/{p.name}", p.read_bytes()))
    return out, counts


def write_sums(folder: Path):
    sums = [f"{sha(p.read_bytes())}  {p.name}" for p in sorted(folder.iterdir()) if p.is_file() and p.name != "SHA256SUMS"]
    (folder / "SHA256SUMS").write_text("\n".join(sums) + "\n", encoding="utf-8", newline="\n")


CODE = "LiSPAN_code_and_results.zip"


def split_section(n, size, digest, mib):
    """Text added to README.md of the deposit when the code archive is stored in parts."""
    parts = [f"{CODE}.{k:03d}" for k in range(1, n + 1)]
    return (f"## The code archive is stored in {n} parts\n\n"
            f"`{CODE}` ({size:,d} bytes) is stored in this record as {n} parts of at most {mib} MiB,\n"
            f"`{parts[0]}` to `{parts[-1]}`. Download all parts into one folder and join them before unzipping:\n\n"
            "```bash\n# Linux and macOS\n"
            f"cat {CODE}.??? > {CODE}\n```\n\n"
            "```bat\nrem Windows (Command Prompt)\n"
            f"copy /b {'+'.join(parts)} {CODE}\n```\n\n"
            "The joined file is the archive that `git archive` writes for the tagged commit. Its SHA-256 checksum is\n"
            f"`{digest}`. `SHA256SUMS` lists the parts. Programs that read split archives\n"
            "(7-Zip, for example) can also open the file ending in `.001` directly.\n\n")


def finalize(folder: Path, tag, split_mib=0):
    """Add the code archive of the tagged commit to a folder of public files and record the commit."""
    if not tag:
        raise SystemExit("--finalize needs --tag")
    for name in ("LiSPAN_weights.zip", "LiSPAN_fits_without_curves.zip", "LiSPAN_simulated_tests.zip", "PUBLIC_MANIFEST.json"):
        if not (folder / name).exists():
            raise SystemExit(f"{folder} does not contain {name}")
    r = subprocess.run(["git", "-C", str(REPO), "rev-parse", f"{tag}^{{commit}}"], capture_output=True, text=True)
    if r.returncode:
        raise SystemExit(f"tag {tag} not found: create it first (git tag -a {tag} -m ...)")
    commit = r.stdout.strip()
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(["git", "-C", str(REPO), *LF, "archive", "--format=zip", "--prefix=dfn-pinn-project/", "-o",
                        str(Path(tmp) / CODE), tag], check=True)
        with zipfile.ZipFile(Path(tmp) / CODE) as z:
            names = z.namelist()
        data = (Path(tmp) / CODE).read_bytes()
    left = [n for n in names if n.split("/", 1)[-1].startswith(EXCLUDED_FROM_ARCHIVE)]
    if left:
        raise SystemExit("the code archive contains paths that .gitattributes should exclude: " + ", ".join(left[:5]))
    # an earlier run may have left the archive in the other form (whole or in parts)
    for old in [folder / CODE, *sorted(folder.glob(CODE + ".[0-9][0-9][0-9]"))]:
        if old.exists():
            old.unlink()
    parts = []
    if split_mib:
        step = split_mib * 1024 * 1024
        for k, i in enumerate(range(0, len(data), step), 1):
            parts.append(f"{CODE}.{k:03d}")
            (folder / parts[-1]).write_bytes(data[i:i + step])
    else:
        (folder / CODE).write_bytes(data)
    # the documents of the deposit are those of the tagged commit
    for src, name in DOCUMENTS:
        r = subprocess.run(["git", "-C", str(REPO), *LF, "show", f"{tag}:{src}"], capture_output=True)
        if r.returncode:
            raise SystemExit(f"{src} is not in {tag}")
        text = r.stdout.decode("utf-8")
        if name == "README.md":
            text = text.replace("{{COMMIT}}", commit).replace("{{TAG}}", tag)
            if "DOI to be added" in text:
                print("NOTE: README.md still says 'DOI to be added' (zenodo/set_doi.py was not run before the commit)")
            if parts:
                if text.count("## Files\n") != 1:
                    raise SystemExit("README_DEPOSIT.md: the heading '## Files' was expected once")
                text = text.replace("## Files\n", split_section(len(parts), len(data), sha(data), split_mib) + "## Files\n")
        (folder / name).write_text(text, encoding="utf-8", newline="\n")
    manifest = json.loads((folder / "PUBLIC_MANIFEST.json").read_text(encoding="utf-8"))
    manifest["git"] = {"commit": commit, "tag": tag, "code_archive": CODE, "files_in_code_archive": len(names),
                       "code_archive_bytes": len(data), "code_archive_sha256": sha(data)}
    if parts:
        manifest["git"]["code_archive_parts"] = parts
    (folder / "PUBLIC_MANIFEST.json").write_text(json.dumps(manifest, indent=1) + "\n", encoding="utf-8", newline="\n")
    write_sums(folder)
    print(f"commit {commit} ({tag}); {len(names)} entries in the code archive")
    for p in sorted(folder.iterdir()):
        if p.is_file():
            print(f"  {p.stat().st_size:>11,d}  {p.name}")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default=str(REPO / "zenodo_packages"))
    ap.add_argument("--restricted", action="store_true", help="also write the restricted packages (database tables, curves, complete fits)")
    ap.add_argument("--code", action="store_true", help="also write LiSPAN_code_and_results.zip with `git archive` of HEAD")
    ap.add_argument("--finalize", metavar="FOLDER", help="add the code archive of --tag to FOLDER and rewrite README.md, the manifest and SHA256SUMS")
    ap.add_argument("--tag", help="tag of the release (with --finalize)")
    ap.add_argument("--split-mib", type=int, default=0, metavar="N",
                    help="with --finalize: store the code archive as parts of at most N MiB (0: one file)")
    a = ap.parse_args()
    if a.split_mib < 0 or (a.split_mib and not a.finalize):
        raise SystemExit("--split-mib needs --finalize and a positive size")
    if a.finalize:
        return finalize(Path(a.finalize), a.tag, a.split_mib)
    out = Path(a.out)
    pub = out / "public"
    pub.mkdir(parents=True, exist_ok=True)
    manifest = {"packages": {}}

    manifest["packages"]["LiSPAN_weights.zip"] = write_zip(pub / "LiSPAN_weights.zip", weights())
    members, counts = fits(strip=True)
    manifest["packages"]["LiSPAN_fits_without_curves.zip"] = write_zip(pub / "LiSPAN_fits_without_curves.zip", members)
    manifest["arrays_removed_from_the_fits"] = counts
    kt = REPO / "results/lispan/geometry/known_truth_v5_0.2+2.json"
    sim = [("results/lispan/geometry/known_truth_v5_0.2+2.json", kt.read_bytes())]
    kc = REPO / "results/lispan/cycles/known_truth_cycles.json"      # simulated cycling test (Table S11)
    if kc.exists():
        sim.append(("results/lispan/cycles/known_truth_cycles.json", kc.read_bytes()))
    manifest["packages"]["LiSPAN_simulated_tests.zip"] = write_zip(pub / "LiSPAN_simulated_tests.zip", sim)
    head = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    tags = subprocess.run(["git", "-C", str(REPO), "tag", "--points-at", "HEAD"], capture_output=True, text=True).stdout.split()
    dirty = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain", "--untracked-files=no"], capture_output=True, text=True).stdout.strip()
    manifest["git"] = {"commit": head, "tags": tags, "working_tree_clean": not dirty}
    if a.code:
        if dirty:
            raise SystemExit("--code needs a clean working tree: commit first, then tag, then run again")
        subprocess.run(["git", "-C", str(REPO), *LF, "archive", "--format=zip", "--prefix=dfn-pinn-project/", "-o",
                        str(pub / "LiSPAN_code_and_results.zip"), "HEAD"], check=True)
        manifest["git"]["code_archive"] = "LiSPAN_code_and_results.zip"
    for rel, name in DOCUMENTS:
        src = REPO / rel
        if src.exists():
            text = src.read_text(encoding="utf-8")
            if name == "README.md" and a.code:
                text = text.replace("{{COMMIT}}", head).replace("{{TAG}}", ", ".join(tags) or "not tagged")
            (pub / name).write_text(text, encoding="utf-8", newline="\n")
    if not a.code:
        manifest["git"]["note"] = "written before the release commit; --finalize records the commit of the code archive"
    (pub / "PUBLIC_MANIFEST.json").write_text(json.dumps(manifest, indent=1) + "\n", encoding="utf-8", newline="\n")
    write_sums(pub)
    print(f"public packages in {pub}:")
    for p in sorted(pub.iterdir()):
        print(f"  {p.stat().st_size:>10,d}  {p.name}")
    print("arrays removed from the fits:", counts)

    if a.restricted:
        res = out / "restricted"
        res.mkdir(exist_ok=True)
        sp = os.environ.get("SPANDB")
        if not sp:
            raise SystemExit("--restricted needs the SPANDB environment variable (database snapshot)")
        write_zip(res / "LiSPAN_database_tables.zip", [(f"spandb/db/{p.name}", p.read_bytes()) for p in sorted((Path(sp) / "db").glob("*.csv"))])
        write_zip(res / "LiSPAN_curves.zip", [(f"spandb/curves/{p.name}", p.read_bytes()) for p in sorted((Path(sp) / "curves").glob("*.csv"))])
        write_zip(res / "LiSPAN_fits_complete.zip", fits(strip=False)[0])
        shutil.copy(HERE.parent / "inputs_sha256.json", res / "inputs_sha256.json")
        write_sums(res)
        (res / "DO_NOT_UPLOAD.txt").write_text("These archives contain the database tables and the digitized curves of published figures.\n"
                                               "They are kept for the records of the group and are not part of the public deposit.\n")
        print(f"restricted packages in {res} (not for upload):")
        for p in sorted(res.iterdir()):
            print(f"  {p.stat().st_size:>10,d}  {p.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
