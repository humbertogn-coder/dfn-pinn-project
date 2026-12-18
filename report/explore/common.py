"""Shared loaders for the robustness checks and the exploration of SPAN-DB (2026-11-27).

Everything here is model-free bookkeeping: SPAN-DB tables as pandas frames, one metadata row per cell (electrolyte
class as in report/spandb, salt, separator, anode, loading, S content, dopant, ...), and every digitized curve
(discharge AND charge) with its cycle number and current.  The fitted results are read from the saved JSON/CSV files
of report/spandb and report/cycles; nothing is refitted here.

SPAN-DB location: --spandb on the command line of each script, or the environment variable SPANDB.
"""
import csv
import math
import os
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "report" / "spandb"))
sys.path.insert(0, str(ROOT / "scripts"))
from make_spandb_figures import el_class  # noqa: E402
from analyze_spandb import anode_reference, dopant_of, salt_of, separator_class  # noqa: E402

FIG = HERE / "figures"
CLASS_ORDER = ["carbonate", "ether (dilute)", "LHCE", "HCE", "fluorinated", "other liquid", "polymer / solid"]
MAR, GRY, DGRY, BLU, ORG = "#5C0000", "#A6A6A6", "#595959", "#1F5F8B", "#C8641E"


def spandb_path(arg=None):
    p = arg or os.environ.get("SPANDB")
    if not p or not (Path(p) / "db" / "cells.csv").exists():
        raise SystemExit("SPAN-DB not found: pass --spandb <folder with db/ and curves/> or set SPANDB")
    return Path(p)


def num(v):
    s = str(v if v is not None else "").strip()
    if not s or s.lower() == "nan" or s.upper().startswith(("NR", "NA", "N/A")):
        return None
    m = re.search(r"[-+]?\d+(?:\.\d+)?", s.replace(",", "."))
    return float(m.group(0)) if m else None


def basis_key(b):
    """Capacity / current basis of a curve (same rules as scripts/lispan_spandb_fit.py)."""
    b = (b or "").strip().lower()
    if b in ("", "nr", "na", "n/a", "nan"):
        return "NR"
    if b.startswith("span"):
        return "SPAN"
    if b.startswith("ses2"):
        return "S+Se"
    parts = sorted(x.strip() for x in b.replace(" ", "").split("+"))
    if len(parts) == 2 and "s" in parts and parts[0 if parts[1] == "s" else 1] in ("se", "te"):
        return "S+" + ("Se" if "se" in parts else "Te")
    if b == "s" or b.startswith("s ") or b.startswith("s("):
        return "S"
    if b.startswith("electrode"):
        return "electrode" if "tap" not in b else None
    return None


def tables(spandb):
    db = Path(spandb) / "db"
    return {n: pd.read_csv(db / f"{n}.csv", dtype=str, keep_default_na=False)
            for n in ("cells", "electrodes", "materials", "tests", "curves", "scalars", "papers")}


def paper_of(cell_id):
    return re.sub(r"_C\d+.*$", "", cell_id)


def cell_meta(spandb, T=None):
    """One row per cell with the covariates used in the checks."""
    T = T or tables(spandb)
    els = T["electrodes"].set_index("electrode_id").to_dict("index")
    mats = T["materials"].set_index("material_id").to_dict("index")
    papers = T["papers"].set_index("paper_id").to_dict("index")
    rows = []
    for c in T["cells"].to_dict("records"):
        e = els.get(c["electrode_id"], {})
        m = mats.get(e.get("material_id", ""), {})
        paper = m.get("paper_id") or paper_of(c["cell_id"])
        pp = papers.get(paper, {})
        txt = f"{c['electrolyte_salts']} in {c['electrolyte_solvents']}"
        sfrac = num(m.get("s_content_wt"))
        sfrac = sfrac / 100.0 if sfrac and sfrac > 1.0 else sfrac
        act = num(e.get("active_wt"))
        act = act / 100.0 if act and act > 1.0 else act
        ld_s, ld_p = num(e.get("loading_s_mg_cm2")), num(e.get("loading_span_mg_cm2"))
        if ld_s is None and ld_p is not None and sfrac:
            ld_s = ld_p * sfrac
        anode = (c.get("anode") or "").strip()
        fmt = (c.get("cell_format") or "").lower()
        rows.append({
            "cell": c["cell_id"], "paper": paper, "year": num(pp.get("year")), "relevance": pp.get("relevance"),
            "class": el_class({"electrolyte_family": c["electrolyte_family"], "electrolyte": txt}),
            "family_raw": c["electrolyte_family"], "electrolyte": txt, "salt": salt_of(c),
            "separator": separator_class(c.get("separator")), "additives": (c.get("electrolyte_additives") or "").strip(),
            "anode": anode, "li_metal": anode.lower().startswith("li") or "lithium" in anode.lower(),
            "anode_reference": anode_reference(anode),     # "Li-In": voltage about 0.6 V below the lithium scale
            "li_thickness_um": num(c.get("li_thickness_um")), "es_ratio": num(c.get("es_ratio_uL_mg")),
            "temperature_C": num(c.get("temperature_C")),
            "format": "pouch" if "pouch" in fmt else ("coin" if "coin" in fmt or "cr20" in fmt or "20" in fmt else
                                                       ("NR" if fmt in ("", "nr") else "other")),
            "s_frac": sfrac, "active_frac": act, "synthesis_T_C": num(m.get("synthesis_T_C")),
            "dopant": dopant_of(m, txt), "loading_S_mg_cm2": ld_s, "thickness_um": num(e.get("thickness_um")),
            "area_cm2": num(e.get("area_cm2")), "electrode": c["electrode_id"], "material": e.get("material_id"),
        })
    return pd.DataFrame(rows).set_index("cell", drop=False)


def curves(spandb, T=None, min_points=10):
    """Every digitized specific-capacity curve with a points file: list of dicts (cell, test, type, direction, cycle,
    current [mA/g on the capacity basis, None if unknown], basis, q, V, qc, notes, T_test [degC or None], room_T)."""
    T = T or tables(spandb)
    tests = T["tests"].set_index("test_id").to_dict("index")
    cells = T["cells"].set_index("cell_id").to_dict("index")
    els = T["electrodes"].set_index("electrode_id").to_dict("index")
    mats = T["materials"].set_index("material_id").to_dict("index")
    import lispan_spandb_fit as F                      # the test-temperature rule of the fits (scripts/)
    db = {"tests": {k: {**v, "test_id": k} for k, v in tests.items()}, "cells": cells}
    T_test = {t: F.test_temperature(db, t) for t in tests}
    out = []
    for k in T["curves"].to_dict("records"):
        t = tests.get(k["test_id"])
        if not t or k["qc_status"] == "rejected" or k["x_quantity"] != "specific_capacity":
            continue
        cell = cells.get(t["cell_id"], {})
        e = els.get(cell.get("electrode_id", ""), {})
        m = mats.get(e.get("material_id", ""), {})
        sfrac = num(m.get("s_content_wt"))
        sfrac = sfrac / 100.0 if sfrac and sfrac > 1.0 else sfrac
        act = num(e.get("active_wt"))
        act = act / 100.0 if act and act > 1.0 else act
        per_span = {"SPAN": 1.0, "S": sfrac, "electrode": (1.0 / act) if act else None}
        xb, cb = basis_key(k["x_basis"]), basis_key(t["c_rate_basis"])
        i = num(k["current_specific_mA_g"])
        notes = []
        if xb is None or cb is None:
            continue
        if xb.startswith("S+") and cb in ("S", "NR"):
            cb = xb
        if xb == "NR" and cb == "NR":
            xb = cb = "unknown"
        elif xb == "NR":
            xb = cb
        elif cb == "NR":
            cb = xb
        if i is not None and i > 0 and cb != xb:
            fa, fb = per_span.get(cb), per_span.get(xb)
            i = i * fa / fb if fa and fb else None
            notes.append("current_converted")
        if i is not None and i <= 0:
            i = None
        p = Path(spandb) / (k["points_file"] or f"curves/{k['curve_id']}.csv")
        if not p.exists():
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            d = np.loadtxt(p, delimiter=",", skiprows=1, ndmin=2)
        if d.shape[0] < min_points:
            continue
        # current per g of sulfur (for comparisons across cells)
        g_s = {"S": 1.0, "SPAN": sfrac, "electrode": (sfrac * act) if sfrac and act else None}.get(xb)
        out.append({"curve": k["curve_id"], "cell": t["cell_id"], "test": k["test_id"], "type": t["test_type"],
                    "direction": k["direction"], "cycle": num(k["cycle_number"]), "i": i, "basis": xb,
                    "i_per_gS": (i / g_s) if (i and g_s) else None, "g_s_per_g_basis": g_s,
                    "q": d[:, 0], "V": d[:, 1], "qc": k["qc_status"], "label": k["legend_label"] or k["rate_reported"],
                    "figure": k["figure"], "notes": notes, "T_test": T_test.get(k["test_id"]),
                    "room_T": F.is_room_temperature(T_test.get(k["test_id"]))})
    return out


# ------------------------------------------------------------------ small statistics helpers
def cluster_boot(df, stat, cluster="paper", n=4000, seed=0):
    """Percentile CI of stat(df) from resampling whole papers."""
    rng = np.random.default_rng(seed)
    ids = df[cluster].unique()
    groups = {k: g for k, g in df.groupby(cluster)}
    vals = []
    for _ in range(n):
        pick = rng.choice(ids, size=len(ids), replace=True)
        b = pd.concat([groups[k] for k in pick], ignore_index=True)
        try:
            v = stat(b)
        except Exception:                                              # noqa: BLE001
            v = np.nan
        vals.append(v)
    vals = np.asarray(vals, float)
    vals = vals[np.isfinite(vals)]
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))] if len(vals) > 50 else [np.nan, np.nan]


def cluster_perm(df, stat, label, cluster="paper", n=10000, seed=0):
    """Two-sided permutation p-value of stat(df) when the group label is shuffled BETWEEN papers: every paper keeps its
    rows together, and papers exchange their label pattern only with papers of the same number of rows when the label
    varies within a paper (simple version: the label vector is permuted over papers when each paper has one label,
    otherwise over rows within the set of papers of equal size)."""
    rng = np.random.default_rng(seed)
    obs = stat(df)
    per = df.groupby(cluster)[label].agg(lambda s: tuple(s))
    single = all(len(set(v)) == 1 for v in per.values)
    cnt = 0
    tot = 0
    if single:
        papers = per.index.to_numpy()
        labs = np.array([v[0] for v in per.values])
        for _ in range(n):
            m = dict(zip(papers, rng.permutation(labs)))
            b = df.assign(**{label: df[cluster].map(m)})
            v = stat(b)
            if np.isfinite(v):
                tot += 1
                cnt += abs(v) >= abs(obs) - 1e-12
    else:
        # mixed papers: permute the paper-level label of single-label papers, keep mixed papers as they are
        mixed = {k for k, v in per.items() if len(set(v)) > 1}
        papers = np.array([k for k in per.index if k not in mixed])
        labs = np.array([per[k][0] for k in papers])
        for _ in range(n):
            m = dict(zip(papers, rng.permutation(labs)))
            new = [m.get(p, lab) for p, lab in zip(df[cluster], df[label])]
            v = stat(df.assign(**{label: new}))
            if np.isfinite(v):
                tot += 1
                cnt += abs(v) >= abs(obs) - 1e-12
    return {"stat": float(obs), "p": float((cnt + 1) / (tot + 1)), "n_perm": int(tot), "mixed_papers": 0 if single else len(mixed)}


def wilson(k, n, z=1.96):
    if n == 0:
        return [float("nan")] * 3
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return [p, max(0.0, c - h), min(1.0, c + h)]


def jdump(obj, path):
    import json

    def enc(o):
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.bool_,)):
            return bool(o)
        raise TypeError(type(o))
    Path(path).write_text(json.dumps(obj, indent=1, default=enc))


def read_csv_rows(path):
    return list(csv.DictReader(open(path, encoding="utf-8")))
