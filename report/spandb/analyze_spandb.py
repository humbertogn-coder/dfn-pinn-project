"""In-depth analysis of the SPAN-DB two-curve fits (docs/SPANDB_FITS.md, "Final database"; Track C of the report).

    python report/spandb/analyze_spandb.py --spandb <span_db> --results spandb_v4ws_final --tag v4_final

Reads the per-cell fit JSONs (scripts/lispan_spandb_fit.py) and the SPAN-DB tables, builds one analysis row per fitted
cell (parameters, sd_total, misfit, described flag, covariates: electrolyte class, salt, S content, synthesis
temperature, dopants, loading, separator, year, ...), and writes
  report/spandb/analysis_<tag>.json   all numbers below
  report/spandb/analysis_<tag>.csv    the analysis table (one row per fitted cell)
  report/spandb/figures/<tag>/sdb_family_rates.png, sdb_params_family.png, sdb_trends.png, sdb_contrasts.png
Analyses:
  A  how often the continuum model describes a cell, by electrolyte class (Wilson 95 % intervals) and by covariate
     (logistic GEE with the paper as cluster: cells of one paper are not independent);
  B  parameters of the described cells by electrolyte class: linear mixed model value ~ class + (1 | paper), with the
     between-paper and within-paper standard deviations (how much of the spread is paper / lab / geometry);
  C  trends with the material: step potentials vs synthesis temperature (H3), utilization w_S / S content vs loading
     (H4), Se / Te doping (H5), real-cell resistance vs loading;
  D  within-paper contrasts: every pair of described cells of one paper that share the electrode (electrolyte effect) or
     the electrolyte (material effect), difference / combined sd_total;
  E  out-of-sample check of the fixed fitting rules on the papers added after the 120-paper run.
Step potentials: U0_m = nominal + offsets + d; their sd adds the sd of the offsets and of d in quadrature (the fit
JSONs store no correlations, so this is approximate).
"""

import argparse
import csv
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
import sys
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))
from make_spandb_figures import GOOD_MV, described, el_class, fv_err, load, paper_name, short, z_cell_table  # noqa: E402
from lispan_spandb_geometry import separator_class  # noqa: E402
from lispan_spandb_fit import anode_reference  # noqa: E402

INK, INK2, GRID = "#1B2A3A", "#52514E", "#E4E2DC"
BLUE, ORANGE, AQUA, VIOLET, GREY = "#2A78D6", "#EB6834", "#1BAF7A", "#6250D6", "#9A988F"
plt.rcParams.update({"font.size": 14, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 160, "savefig.bbox": "tight",
                     "axes.axisbelow": True, "axes.titleweight": "bold", "axes.titlelocation": "left",
                     "axes.titlesize": 15, "text.color": INK})
CLASS_ORDER = ["carbonate", "ether (dilute)", "LHCE", "HCE", "fluorinated", "other liquid", "polymer / solid"]
U0_NOM = (2.2, 1.9, 1.66)


def num(v):
    import re
    s = str(v or "").strip()
    if not s or s.upper().startswith(("NR", "NA", "N/A")):
        return None
    m = re.search(r"[-+]?\d+(?:\.\d+)?", s.replace(",", "."))
    return float(m.group(0)) if m else None


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"),) * 3
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return p, max(0.0, c - h), min(1.0, c + h)


def salt_of(cell):
    t = (cell.get("electrolyte_salts") or "").lower()
    for k in ("lifsi", "litfsi", "lipf6", "liclo4", "libob", "lidfob", "libf4", "lino3"):
        if k in t:
            return k.upper().replace("LI", "Li", 1)
    return "other / NR"


_NONE_RE = re.compile(r"^(none|no|nr|na|n/a|not)\b", re.I)
_MODIFIER_RE = re.compile(r"cnt|nanotube|graphene|\bgns\b|rgo|carbon (shell|host)|coating|cross-?link|accelerator|filler|"
                          r"conductive additive", re.I)
_SE_RE = re.compile(r"(?<![A-Za-z])Se(?![a-z])|selen")
_TE_RE = re.compile(r"(?<![A-Za-z])Te(?![a-z])|tellur")


def dopant_of(m, cell_text=""):
    """Modifier of the SPAN material, read from the `dopants` field of the materials table: "Se", "Te", "other" (any
    other reported dopant, catalyst, carbon filler, coating, co-monomer or synthesis additive) or "none".

    Rule of 2026-11-28 (docs/SPANDB_EXPLORATION.md 3.14).  The earlier rule searched the dopants field, the label and
    the electrolyte text in lower case and took "none" only for an exact "none" / "NR" / "NA".  It labelled 7 cells as
    Se / Te from words such as "carbonate-based" or "Se-free", and it labelled undoped controls written as
    "none (Te 0 wt%, x = 0)" or "none reported" as "other", i.e. as doped.  Now: an entry that starts with none / NR /
    NA is "none" unless its text names a component kept in the material (CNT, graphene, coating, cross-linker,
    accelerator); Se and Te are matched as element symbols in the dopants field; the label is used only when the
    dopants field is empty or NR and its first word carries the symbol (for example "SePAN").  `cell_text` is ignored
    and kept for the callers."""
    d = (m.get("dopants") or "").strip()
    if not d or d.lower() == "nr":
        lab = (m.get("label_in_paper") or "").strip()
        head = lab.split()[0] if lab else ""
        return "Se" if _SE_RE.search(head) else ("Te" if _TE_RE.search(head) else "none")
    if re.match(r"^0(\.0+)?\s*(wt|at|mol)?\s*%", d):            # "0 wt% MWCNTs": the blank of a loading series
        return "none"
    if _NONE_RE.match(d):
        if re.match(r"^no\b", d, re.I):                           # "no MWCNTs", "no Fe, no MBS"
            return "none"
        return "other" if _MODIFIER_RE.search(d) else "none"
    if re.search(r"[A-Z][a-z]?(Se|Te)\d", d):                    # a metal selenide or telluride (CoSe2): a catalyst
        return "other"
    if _SE_RE.search(d):
        return "Se"
    if _TE_RE.search(d):
        return "Te"
    return "other"


def build_table(spandb, res):
    db = Path(spandb) / "db"
    rd = lambda f, k: {r[k]: r for r in csv.DictReader(open(db / f, encoding="utf-8"))}       # noqa: E731
    cells, els, mats, papers = (rd("cells.csv", "cell_id"), rd("electrodes.csv", "electrode_id"),
                                rd("materials.csv", "material_id"), rd("papers.csv", "paper_id"))
    fitted = [r for r in res if r["status"] == "fitted"]
    zc = z_cell_table(spandb, fitted)
    rows = []
    for r in fitted:
        c = cells.get(r["cell"], {})
        e = els.get(c.get("electrode_id", ""), {})
        m = mats.get(e.get("material_id", ""), {})
        pp = papers.get(r["paper"], {})
        P, sd = r["fit"]["params"], r["fit"].get("sd_total_geo") or r["fit"]["sd_total"]   # v5: with the geometry spread
        d, sd_d = 1e3 * P["d"], sd.get("d", np.nan)
        U = [U0_NOM[0] * 1e3 + d, U0_NOM[1] * 1e3 + 1e3 * P["dU0_2"] + d,
             U0_NOM[2] * 1e3 + 1e3 * (P["dU0_2"] + P["dU0_3rel2"]) + d]
        sdU = [sd_d, math.hypot(sd.get("dU0_2", 0), sd_d), math.sqrt(sd.get("dU0_2", 0) ** 2 + sd.get("dU0_3rel2", 0) ** 2 + sd_d ** 2)]
        # within-paper contrasts: the geometry prior (v5) is common to both cells of a paper -> sd_total without it
        sc = r["fit"]["sd_total"]
        scd = sc.get("d", np.nan)
        sdc = {"sdc_d": scd, "sdc_U0_2": math.hypot(sc.get("dU0_2", 0), scd),
               "sdc_U0_3": math.sqrt(sc.get("dU0_2", 0) ** 2 + sc.get("dU0_3rel2", 0) ** 2 + scd ** 2),
               "sdc_Z": sc.get("Z_CC"), "sdc_k0_1_pct": sc.get("k0_1")}
        sfrac = r.get("s_frac")
        basis = r["x_bases"][0] if r["x_bases"] else None
        ld_s = num(e.get("loading_s_mg_cm2"))
        ld_p = num(e.get("loading_span_mg_cm2"))
        if ld_s is None and ld_p is not None and sfrac:
            ld_s = ld_p * sfrac
        flags = [f["flag"] for f in r["fit"]["flags"] if f.get("level") != "info"]
        preds = [p for p in r["predictions"] if "rms_mV" in p]
        rows.append({
            "cell": r["cell"], "paper": r["paper"], "paper_name": paper_name(r["paper"]), "short": short(r["cell"]),
            "electrode": c.get("electrode_id"), "material": e.get("material_id"),
            "year": num(pp.get("year")), "relevance": pp.get("relevance"),
            "test_temperature_C": (";".join(str(x) for x in r["test_temperature_C"]) if isinstance(r.get("test_temperature_C"), list)
                                   else r.get("test_temperature_C")),
            "room_temperature": r.get("room_temperature") is not False,
            "class": el_class(r), "family_raw": r.get("electrolyte_family"), "electrolyte": r.get("electrolyte"),
            "salt": salt_of(c), "separator": separator_class(c.get("separator")),
            "additives": (c.get("electrolyte_additives") or "").strip(), "anode": (c.get("anode") or "").strip(),
            "anode_reference": anode_reference(c.get("anode")),
            "temperature_C": num(c.get("temperature_C")), "es_ratio": num(c.get("es_ratio_uL_mg")),
            "s_content_wt": num(m.get("s_content_wt")), "synthesis_T_C": num(m.get("synthesis_T_C")),
            "dopant": dopant_of(m, (r.get("electrolyte") or "") + " " + " ".join(r.get("basis_notes") or [])),
            "loading_S_mg_cm2": ld_s, "active_wt": num(e.get("active_wt")), "thickness_um": num(e.get("thickness_um")),
            "basis": basis, "info_level": r.get("info_level"),
            "rms_mV": r["fit"]["rms_mV"], "fv_err_mV": fv_err(r), "described": described(r),
            "good": r["fit"]["rms_mV"] <= GOOD_MV, "flags": flags,
            "n_pred_between": sum(1 for p in preds if p.get("between")),
            "pred_between_max_mV": max((p["rms_mV"] for p in preds if p.get("between")), default=None),
            "w_S": P["w_S"], "sd_w_S_pct": sd.get("w_S"), "util_S": (P["w_S"] if basis == "S" else (P["w_S"] / sfrac if basis == "SPAN" and sfrac else None)),
            "dU0_2_mV": 1e3 * P["dU0_2"], "sd_dU0_2": sd.get("dU0_2"), "dU0_3rel2_mV": 1e3 * P["dU0_3rel2"],
            "sd_dU0_3rel2": sd.get("dU0_3rel2"), "d_mV": d, "sd_d": sd_d,
            "U0_1_mV": U[0], "U0_2_mV": U[1], "U0_3_mV": U[2], "sd_U0_1": sdU[0], "sd_U0_2": sdU[1], "sd_U0_3": sdU[2],
            "b_12": P["b_12"], "sd_b_12_pct": sd.get("b_12"), "b_3": P["b_3"], "sd_b_3_pct": sd.get("b_3"),
            "ln_k0_1": math.log(P["k0_1"]), "sd_k0_1_pct": sd.get("k0_1"),
            "Z_fit_ohm_cm2": 1e4 * P["Z_CC"], "sd_Z": sd.get("Z_CC"),
            "Z_cell_ohm_cm2": zc.get(r["cell"], {}).get("Z_cell_ohm_cm2"),
            "box_edge": "box_edge" in flags, **sdc,
        })
    return rows


# ------------------------------------------------------------------ A: description rates
def analysis_A(rows):
    out = {"by_class": {}, "by_salt": {}, "by_separator": {}, "by_dopant": {}}
    for key, field, order in (("by_class", "class", CLASS_ORDER), ("by_salt", "salt", None),
                              ("by_separator", "separator", None), ("by_dopant", "dopant", None)):
        groups = defaultdict(list)
        for r in rows:
            groups[r[field]].append(r)
        for g in (order or sorted(groups)):
            if g not in groups:
                continue
            rs = groups[g]
            n, kd, kg = len(rs), sum(r["described"] for r in rs), sum(r["good"] for r in rs)
            pd_, lo, hi = wilson(kd, n)
            out[key][g] = {"n": n, "papers": len({r["paper"] for r in rs}), "good": kg, "described": kd,
                           "frac_described": pd_, "ci95": [lo, hi], "frac_good": kg / n}
    # GEE logistic (paper clusters): described ~ class (carbonate reference) + log loading + S content
    try:
        import pandas as pd
        import statsmodels.api as sm
        import statsmodels.formula.api as smf
        df = pd.DataFrame([{k: r[k] for k in ("described", "class", "paper", "loading_S_mg_cm2", "s_content_wt")} for r in rows])
        df["described"] = df["described"].astype(int)
        df = df[df["class"].isin(CLASS_ORDER)]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m = smf.gee("described ~ C(Q('class'), Treatment('carbonate'))", "paper", df,
                        family=sm.families.Binomial()).fit()
        out["gee_class"] = {"n": int(len(df)), "papers": int(df["paper"].nunique()),
                            "odds_ratio": {k.split("T.")[-1].rstrip("]"): [float(np.exp(v)), float(np.exp(m.conf_int().loc[k, 0])),
                                           float(np.exp(m.conf_int().loc[k, 1])), float(m.pvalues[k])]
                                           for k, v in m.params.items() if k != "Intercept"}}
        d2 = df.dropna(subset=["loading_S_mg_cm2"]).copy()
        d2["lnload"] = np.log(d2["loading_S_mg_cm2"].clip(lower=0.05))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m2 = smf.gee("described ~ lnload", "paper", d2, family=sm.families.Binomial()).fit()
        out["gee_loading"] = {"n": int(len(d2)), "odds_ratio_per_e_fold": [float(np.exp(m2.params["lnload"])),
                              float(np.exp(m2.conf_int().loc["lnload", 0])), float(np.exp(m2.conf_int().loc["lnload", 1])),
                              float(m2.pvalues["lnload"])]}
    except Exception as exc:                                       # noqa: BLE001 - statsmodels optional
        out["gee_error"] = repr(exc)
    return out


# ------------------------------------------------------------------ B: parameters by class (mixed model)
PARAMS_B = [("U0_1_mV", "step-1 potential U0_1 [mV]"), ("U0_2_mV", "step-2 potential U0_2 [mV]"),
            ("U0_3_mV", "step-3 potential U0_3 [mV]"), ("b_12", "OCV slope factor b_12"),
            ("ln_k0_1", "ln k0_1 multiplier"), ("Z_cell_ohm_cm2", "real-cell resistance [Ω cm²]"),
            ("util_S", "utilization w_S per S")]


def analysis_B(rows):
    import pandas as pd
    import statsmodels.formula.api as smf
    D = [r for r in rows if r["described"] and r["class"] in CLASS_ORDER]
    out = {"n_described": len(D), "papers": len({r["paper"] for r in D}), "params": {}}
    for p, _ in PARAMS_B:
        df = pd.DataFrame([{"y": r[p], "cls": r["class"], "paper": r["paper"]} for r in D if r[p] is not None])
        if df.empty:
            continue
        summ = {c: {"n": int((df.cls == c).sum()), "median": float(df[df.cls == c].y.median()),
                    "q25": float(df[df.cls == c].y.quantile(0.25)), "q75": float(df[df.cls == c].y.quantile(0.75))}
                for c in CLASS_ORDER if (df.cls == c).sum()}
        res = {"by_class": summ, "n": int(len(df)), "papers": int(df.paper.nunique())}
        try:
            keep = [c for c in CLASS_ORDER if (df.cls == c).sum() >= 3]
            dfm = df[df.cls.isin(keep)]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                m = smf.mixedlm("y ~ C(cls, Treatment('carbonate'))", dfm, groups=dfm["paper"]).fit(reml=True)
            ci = m.conf_int()
            res["mixed"] = {"classes": keep, "intercept_carbonate": float(m.params["Intercept"]),
                            "effects": {k.split("T.")[-1].rstrip("]"): [float(m.params[k]), float(ci.loc[k, 0]), float(ci.loc[k, 1]),
                                        float(m.pvalues[k])] for k in m.params.index if k.startswith("C(cls")},
                            "sd_between_papers": float(np.sqrt(max(m.cov_re.iloc[0, 0], 0.0))),
                            "sd_within_paper": float(np.sqrt(m.scale))}
        except Exception as exc:                                   # noqa: BLE001
            res["mixed_error"] = repr(exc)
        out["params"][p] = res
    return out


# ------------------------------------------------------------------ C: trends with material / electrode
def mixed_slope(rows, y, x, xtrans=None, filt=None):
    import pandas as pd
    import statsmodels.formula.api as smf
    R = [r for r in rows if r[y] is not None and r[x] is not None and (filt is None or filt(r))]
    if len(R) < 6 or len({r["paper"] for r in R}) < 3:
        return {"n": len(R), "note": "too few"}
    df = pd.DataFrame([{"y": r[y], "x": (xtrans(r[x]) if xtrans else r[x]), "paper": r["paper"]} for r in R])
    out = {"n": int(len(df)), "papers": int(df.paper.nunique()), "x_range": [float(df.x.min()), float(df.x.max())]}
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m = smf.mixedlm("y ~ x", df, groups=df["paper"]).fit(reml=True)
        ci = m.conf_int()
        out.update({"slope": float(m.params["x"]), "ci95": [float(ci.loc["x", 0]), float(ci.loc["x", 1])],
                    "p": float(m.pvalues["x"])})
    except Exception as exc:                                        # noqa: BLE001
        out["error"] = repr(exc)
    # within-paper slope only (papers with >= 2 x values): demeaned regression
    g = df.groupby("paper")
    dx = df.x - g.x.transform("mean"); dy = df.y - g.y.transform("mean")
    if float((dx ** 2).sum()) > 0 and (g.x.nunique() > 1).sum() >= 2:
        b = float((dx * dy).sum() / (dx ** 2).sum())
        res = dy - b * dx
        dof = max(len(df) - df.paper.nunique() - 1, 1)
        se = float(np.sqrt((res ** 2).sum() / dof / (dx ** 2).sum()))
        out["within_paper"] = {"slope": b, "se": se, "papers_with_variation": int((g.x.nunique() > 1).sum())}
    return out


def analysis_C(rows):
    D = [r for r in rows if r["described"]]
    liq = lambda r: r["class"] != "polymer / solid"                    # noqa: E731
    out = {
        "U0_1_vs_synthesis_T": mixed_slope(D, "U0_1_mV", "synthesis_T_C", filt=liq),
        "U0_2_vs_synthesis_T": mixed_slope(D, "U0_2_mV", "synthesis_T_C", filt=liq),
        "U0_3_vs_synthesis_T": mixed_slope(D, "U0_3_mV", "synthesis_T_C", filt=liq),
        "util_S_vs_ln_loading": mixed_slope(D, "util_S", "loading_S_mg_cm2", xtrans=math.log, filt=liq),
        "util_S_vs_S_content": mixed_slope(D, "util_S", "s_content_wt", filt=liq),
        "Z_cell_vs_ln_loading": mixed_slope(D, "Z_cell_ohm_cm2", "loading_S_mg_cm2", xtrans=math.log, filt=liq),
        "ln_k0_1_vs_ln_loading": mixed_slope(D, "ln_k0_1", "loading_S_mg_cm2", xtrans=math.log, filt=liq),
        "U0_2_vs_ln_loading": mixed_slope(D, "U0_2_mV", "loading_S_mg_cm2", xtrans=math.log, filt=liq),
    }
    dop = defaultdict(list)
    for r in D:
        dop[r["dopant"]].append(r)
    out["dopant_medians"] = {k: {"n": len(v), "U0_1": float(np.median([r["U0_1_mV"] for r in v])),
                                 "U0_2": float(np.median([r["U0_2_mV"] for r in v])),
                                 "U0_3": float(np.median([r["U0_3_mV"] for r in v])),
                                 "ln_k0_1": float(np.median([r["ln_k0_1"] for r in v]))} for k, v in dop.items()}
    return out


# ------------------------------------------------------------------ D: within-paper contrasts
CONTRAST_PARAMS = [("d_mV", "sdc_d", "d [mV]", 1.0), ("U0_2_mV", "sdc_U0_2", "U0_2 [mV]", 1.0),
                   ("U0_3_mV", "sdc_U0_3", "U0_3 [mV]", 1.0), ("Z_fit_ohm_cm2", "sdc_Z", "Z [Ω cm²]", 1.0),
                   ("ln_k0_1", "sdc_k0_1_pct", "ln k0_1", 0.01)]


def analysis_D(rows):
    D = [r for r in rows if r["described"]]
    byp = defaultdict(list)
    for r in D:
        byp[r["paper"]].append(r)
    pairs = []
    for p, rs in byp.items():
        rs = sorted(rs, key=lambda r: r["cell"])
        for i in range(len(rs)):
            for j in range(i + 1, len(rs)):
                a, b = rs[i], rs[j]
                low = lambda x: (x or "").strip().lower()                       # noqa: E731
                diff = [k for k, f in (("material", "material"), ("electrode", "electrode"), ("electrolyte", "electrolyte"),
                                       ("additive", "additives"), ("anode", "anode")) if low(a[f]) != low(b[f])]
                if "material" in diff and "electrode" in diff:
                    diff.remove("electrode")                                # another material implies another electrode
                kind = diff[0] if len(diff) == 1 else ("replicate" if not diff else "+".join(diff))
                row = {"paper": p, "paper_name": paper_name(p), "a": a["cell"], "b": b["cell"], "kind": kind,
                       "class_a": a["class"], "class_b": b["class"], "electrolyte_a": a["electrolyte"],
                       "electrolyte_b": b["electrolyte"], "material_a": a["material"], "material_b": b["material"],
                       "additives_a": a["additives"], "additives_b": b["additives"], "anode_a": a["anode"], "anode_b": b["anode"],
                       "diffs": {}}
                for p_, s_, lab, sc in CONTRAST_PARAMS:
                    dv = b[p_] - a[p_]
                    se = math.hypot((a[s_] or 0) * sc, (b[s_] or 0) * sc)
                    row["diffs"][p_] = {"diff": dv, "sd": se, "z": dv / se if se > 0 else float("nan")}
                pairs.append(row)
    sig = [q for q in pairs if any(abs(v["z"]) > 2 for v in q["diffs"].values())]
    counts = Counter(q["kind"] for q in pairs)
    return {"papers_with_two_described": sum(1 for v in byp.values() if len(v) >= 2), "pairs": pairs,
            "n_pairs": len(pairs), "kinds": dict(counts), "n_pairs_any_z_gt_2": len(sig)}


# ------------------------------------------------------------------ E: out-of-sample (papers after the 120 run)
def analysis_E(rows, earlier):
    old = {r["cell"] for r in earlier if r["status"] == "fitted"}
    new = [r for r in rows if r["cell"] not in old]
    prev = [r for r in rows if r["cell"] in old]
    f = lambda rs: {"n": len(rs), "papers": len({r["paper"] for r in rs}), "good": sum(r["good"] for r in rs),   # noqa: E731
                    "described": sum(r["described"] for r in rs),
                    "frac_good": (sum(r["good"] for r in rs) / len(rs)) if rs else float("nan"),
                    "median_misfit": float(np.median([r["rms_mV"] for r in rs])) if rs else float("nan")}
    return {"cells_in_120_run": f(prev), "new_cells": f(new)}


# ------------------------------------------------------------------ figures
def fig_family_rates(A, out):
    cls = [c for c in CLASS_ORDER if c in A["by_class"]]
    y = np.arange(len(cls))
    fig, ax = plt.subplots(figsize=(10.5, 5.6))
    for k, c in enumerate(cls):
        s = A["by_class"][c]
        ax.barh(k, 100 * s["frac_good"], color="#CFE0F6", height=0.6)
        ax.barh(k, 100 * s["frac_described"], color=BLUE, height=0.6)
        lo, hi = s["ci95"]
        ax.plot([100 * lo, 100 * hi], [k, k], color=INK, lw=1.6)
        ax.text(101, k, f"{s['described']} / {s['n']} cells ({s['papers']} papers)", va="center", fontsize=12.5, color=INK2)
    ax.set_yticks(y, cls)
    ax.set_ylim(len(cls) - 0.5, -0.6)
    ax.set_xlim(0, 100)
    ax.set_xlabel("share of fitted cells [%]")
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=BLUE, label="described (fit and blind predictions ≤ 25 mV)"),
                       Patch(color="#CFE0F6", label="fit misfit ≤ 25 mV"),
                       Line2D([], [], color=INK, lw=1.6, label="95 % interval of 'described'")],
              loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3, fontsize=11.5)
    fig.savefig(out / "sdb_family_rates.png")
    plt.close(fig)


def fig_params_family(rows, B, out):
    D = [r for r in rows if r["described"] and r["class"] in CLASS_ORDER]
    cls = [c for c in CLASS_ORDER if any(r["class"] == c for r in D)]
    panels = [("U0_1_mV", "step-1 potential U0_1 [mV]"), ("U0_2_mV", "step-2 potential U0_2 [mV]"),
              ("Z_cell_ohm_cm2", "real-cell resistance [Ω cm²]"), ("ln_k0_1", "ln k0_1 (step-1 kinetics)")]
    fig, axs = plt.subplots(1, 4, figsize=(22, 6))
    rng = np.random.default_rng(0)
    for ax, (p, lab) in zip(axs, panels):
        for k, c in enumerate(cls):
            v = [r[p] for r in D if r["class"] == c and r[p] is not None]
            if not v:
                continue
            x = k + rng.uniform(-0.18, 0.18, len(v))
            ax.plot(x, v, "o", ms=7, color=BLUE, alpha=0.75, mew=0)
            ax.plot([k - 0.3, k + 0.3], [np.median(v)] * 2, color=ORANGE, lw=3)
        abbr = {"carbonate": "carb.", "ether (dilute)": "ether", "LHCE": "LHCE", "HCE": "HCE", "fluorinated": "fluor.",
                "other liquid": "other", "polymer / solid": "solid"}
        ax.set_xticks(range(len(cls)), [abbr[c] for c in cls], fontsize=12, rotation=35, ha="right")
        ax.set_title(lab, fontsize=14)
        mx = B["params"].get(p, {}).get("mixed")
        if mx:
            ax.set_xlabel(f"sd between papers {mx['sd_between_papers']:.3g}, within a paper {mx['sd_within_paper']:.3g}",
                          fontsize=11.5, color=INK2)
        ax.grid(axis="x", visible=False)
    axs[2].set_yscale("symlog", linthresh=10)
    axs[2].set_ylim(-1, None)
    fig.tight_layout(w_pad=2)
    fig.savefig(out / "sdb_params_family.png")
    plt.close(fig)


def fig_trends(rows, C, out):
    D = [r for r in rows if r["described"] and r["class"] != "polymer / solid"]
    fig, axs = plt.subplots(1, 3, figsize=(20, 5.8))
    ax = axs[0]
    for m, col, lab in ((1, BLUE, "U0_1"), (2, ORANGE, "U0_2"), (3, AQUA, "U0_3")):
        pts = [(r["synthesis_T_C"], r[f"U0_{m}_mV"]) for r in D if r["synthesis_T_C"]]
        if pts:
            x, y = zip(*pts)
            ax.plot(x, y, "o", ms=7, color=col, alpha=0.75, mew=0, label=lab)
            s = C.get(f"U0_{m}_vs_synthesis_T", {})
            if "slope" in s:
                xx = np.array([min(x), max(x)])
                ax.plot(xx, np.median(y) + s["slope"] * (xx - np.median(x)), "-", color=col, lw=1.5)
    ax.set_xlabel("synthesis temperature [°C]"); ax.set_ylabel("step potential [mV]")
    ax.set_title("a  Step potentials vs synthesis temperature"); ax.legend(fontsize=11, loc="lower left")
    ax = axs[1]
    pts = [(r["loading_S_mg_cm2"], r["util_S"]) for r in D if r["loading_S_mg_cm2"] and r["util_S"]]
    if pts:
        x, y = zip(*pts)
        ax.plot(x, y, "o", ms=7, color=BLUE, alpha=0.8, mew=0)
    ax.axhline(1.0, color=INK2, ls=":", lw=1.2)
    ax.text(0.98, 1.01, "model chain capacity (1254 mAh/g S)", transform=ax.get_yaxis_transform(), ha="right", va="bottom",
            fontsize=11, color=INK2)
    ax.set_xscale("log"); ax.set_xlabel("sulfur loading [mg S/cm²]"); ax.set_ylabel("utilization w_S per S")
    ax.set_title("b  Utilization vs loading")
    ax = axs[2]
    pts = [(r["loading_S_mg_cm2"], r["Z_cell_ohm_cm2"]) for r in D if r["loading_S_mg_cm2"] and r["Z_cell_ohm_cm2"] is not None]
    if pts:
        x, y = zip(*pts)
        ax.plot(x, y, "o", ms=7, color=ORANGE, alpha=0.8, mew=0)
    ax.set_xscale("log"); ax.set_yscale("symlog", linthresh=10)
    ax.set_xlabel("sulfur loading [mg S/cm²]"); ax.set_ylabel("real-cell resistance [Ω cm²]")
    ax.set_title("c  Series resistance vs loading")
    from matplotlib.ticker import FixedLocator, NullFormatter, ScalarFormatter
    for ax in (axs[1], axs[2]):
        ax.xaxis.set_major_locator(FixedLocator([0.3, 0.5, 1.0, 2.0]))
        ax.xaxis.set_major_formatter(ScalarFormatter())
        ax.xaxis.set_minor_formatter(NullFormatter())
    axs[2].set_ylim(-1, None)
    fig.tight_layout(w_pad=2.5)
    fig.savefig(out / "sdb_trends.png")
    plt.close(fig)


def fig_contrasts(Dres, out, top=16):
    pairs = [q for q in Dres["pairs"] if "+" not in q["kind"] and q["kind"] != "replicate"
             and q["diffs"]["U0_2_mV"]["sd"] < 100 and q["diffs"]["d_mV"]["sd"] < 100]   # unresolved pairs left out
    pairs.sort(key=lambda q: -max(abs(v["z"]) for v in q["diffs"].values() if np.isfinite(v["z"])))
    pairs = pairs[:top]
    if not pairs:
        return
    fig, axs = plt.subplots(1, 3, figsize=(20, 0.5 * len(pairs) + 2.2), sharey=True, gridspec_kw={"wspace": 0.08})
    labels = [f"{q['paper_name']}: C{q['a'].rsplit('_C', 1)[1]} → C{q['b'].rsplit('_C', 1)[1]} ({q['kind']})" for q in pairs]
    for ax, (p, lab) in zip(axs, (("U0_2_mV", "Δ step-2 potential [mV]"), ("d_mV", "Δ common shift d [mV]"),
                                  ("Z_fit_ohm_cm2", "Δ series resistance [Ω cm²]"))):
        for k, q in enumerate(pairs):
            v = q["diffs"][p]
            col = {"electrolyte": ORANGE, "additive": AQUA, "material": VIOLET, "electrode": BLUE, "anode": GREY}.get(q["kind"], INK)
            ax.errorbar(v["diff"], k, xerr=2 * v["sd"], fmt="o", color=col, ms=7, capsize=3,
                        mfc=col if abs(v["z"]) > 2 else "white")
        ax.axvline(0, color=INK2, lw=1)
        ax.set_title(lab, fontsize=14)
        ax.grid(axis="y", visible=False)
    axs[0].set_yticks(range(len(pairs)), labels, fontsize=11)
    axs[0].set_ylim(len(pairs) - 0.5, -0.5)
    for k_, c_ in (("electrolyte", ORANGE), ("additive", AQUA), ("material", VIOLET), ("electrode", BLUE), ("anode", GREY)):
        if any(q["kind"] == k_ for q in pairs):
            axs[0].errorbar([], [], xerr=[], fmt="o", color=c_, label=f"only the {k_} differs")
    axs[0].legend(loc="lower left", fontsize=11.5, bbox_to_anchor=(0, 1.07), ncol=5)
    fig.text(0.5, 0.0, "bars: ± 2 sd (sd_total of both cells); filled: |difference| > 2 sd; pairs with sd > 100 mV left out",
             ha="center", fontsize=12, color=INK2)
    fig.savefig(out / "sdb_contrasts.png")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spandb", required=True)
    ap.add_argument("--results", default="spandb_v4ws_final")
    ap.add_argument("--tag", default="v4_final")
    ap.add_argument("--earlier", default="spandb_v4ws_120", help="earlier run for the out-of-sample check")
    ap.add_argument("--all-temperatures", action="store_true",
                    help="keep the cells whose rate test was not at room temperature in the statistics (the analyses before 2026-11-27)")
    ap.add_argument("--all-anodes", action="store_true",
                    help="keep the cells with a Li-In alloy anode (voltage about 0.6 V below the Li scale) in the statistics")
    a = ap.parse_args()
    res = load(a.results)
    rows_all = build_table(a.spandb, res)
    not_rt = [r for r in rows_all if not r["room_temperature"]]
    not_li = [r for r in rows_all if r["anode_reference"] != "Li"]
    rows = [r for r in rows_all if (a.all_temperatures or r["room_temperature"]) and (a.all_anodes or r["anode_reference"] == "Li")]
    out = HERE / "figures" / a.tag
    out.mkdir(parents=True, exist_ok=True)
    A = analysis_A(rows)
    B = analysis_B(rows)
    C = analysis_C(rows)
    Dres = analysis_D(rows)
    E = analysis_E(rows, load(a.earlier))
    fig_family_rates(A, out)
    fig_params_family(rows, B, out)
    fig_trends(rows, C, out)
    fig_contrasts(Dres, out)
    keys = list(rows[0].keys())
    with open(HERE / f"analysis_{a.tag}.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows_all:                              # every fitted cell; room_temperature and anode_reference mark the excluded ones
            w.writerow({k: (";".join(v) if isinstance(v, list) else v) for k, v in r.items()})
    summary = {"results": a.results, "n_fitted_all_temperatures": len(rows_all),
               "not_room_temperature": {r["cell"]: r["test_temperature_C"] for r in not_rt},
               "room_temperature_only": not a.all_temperatures,
               "other_reference_anode": {r["cell"]: r["anode_reference"] for r in not_li},
               "lithium_reference_only": not a.all_anodes,
               "n_fitted": len(rows), "n_described": sum(r["described"] for r in rows),
               "A_description": A, "B_params_by_class": B, "C_trends": C,
               "D_within_paper": {k: v for k, v in Dres.items() if k != "pairs"},
               "D_pairs": Dres["pairs"], "E_out_of_sample": E}
    (HERE / f"analysis_{a.tag}.json").write_text(json.dumps(summary, indent=1, default=float))
    print(json.dumps({k: v for k, v in summary.items() if k not in ("D_pairs", "B_params_by_class")}, indent=1, default=float)[:6000])
    print("written", HERE / f"analysis_{a.tag}.json")


if __name__ == "__main__":
    main()
