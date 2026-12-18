#!/usr/bin/env python
"""Figures of the SPAN-DB test manuscript (paper/spandb/README.md).

No new analysis: Figure 1 is drawn from the counts in the derived JSON / CSV files, and every other figure is
assembled from panels that the report scripts already produce (report/findings_deck/make_charts.py,
report/cycles_deck/make_charts.py, report/explore/explore_spandb.py, report/geometry/make_v5_figures.py,
report/spandb/make_spandb_figures.py).  Run those scripts first when their inputs change.

    python paper/spandb/make_figures.py        # -> paper/spandb/figures/*.png + figures.json

No SPAN-DB access is needed.
"""
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from PIL import Image, ImageDraw, ImageFont

REPO = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent / "figures"
EXT = Path(__file__).resolve().parent / "external"
FD = REPO / "report/findings_deck/figures"
CD = REPO / "report/cycles_deck/figures"
EX = REPO / "report/explore/figures"
GEO = REPO / "report/geometry/figures"
SDB = REPO / "report/spandb/figures/v5_rt"

MAR, INK, SOFT, GRY, PALE = "#500000", "#1f1f1f", "#4a4a4a", "#707373", "#f2f0ea"
FONT = "Inter" if any(f.name == "Inter" for f in fm.fontManager.ttflist) else "DejaVu Sans"
LOG = {}


def _font(size, bold=True):
    path = fm.findfont(fm.FontProperties(family=FONT, weight="bold" if bold else "normal"))
    return ImageFont.truetype(path, size)


def _load(path, crop=None):
    """Image on a white background (the deck charts are saved with a transparent background)."""
    im = Image.open(path).convert("RGBA")
    im = Image.alpha_composite(Image.new("RGBA", im.size, "white"), im).convert("RGB")
    return im.crop(crop) if crop else im


def split_two_panels(path):
    """Left and right half of a two-panel chart, cut in the widest white band of the middle third."""
    im = Image.open(path).convert("L")
    a = np.asarray(im)
    white = a.min(axis=0) > 250
    w = a.shape[1]
    best, run0, best_len = None, None, 0
    for x in range(w // 3, 2 * w // 3):
        if white[x]:
            run0 = x if run0 is None else run0
            if x - run0 + 1 > best_len:
                best_len, best = x - run0 + 1, (run0 + x) // 2
        else:
            run0 = None
    if best is None:
        raise RuntimeError(f"no white band between the panels of {path}")
    h = a.shape[0]
    return (0, 0, best, h), (best, 0, w, h)


def compose(name, rows, height=900, pad=40, label_h=70):
    """rows = [[(path, crop or None), ...], ...]; panels of a row get the same height, rows the same width."""
    letters = iter("abcdefgh")
    built = []
    for row in rows:
        ims = []
        for path, crop in row:
            im = _load(path, crop)
            w = round(im.size[0] * height / im.size[1])
            im = im.resize((w, height), Image.LANCZOS)
            canvas = Image.new("RGB", (w, height + label_h), "white")
            canvas.paste(im, (0, label_h))
            ImageDraw.Draw(canvas).text((8, 6), f"({next(letters)})", fill=INK, font=_font(46))
            ims.append(canvas)
        W = sum(i.size[0] for i in ims) + pad * (len(ims) - 1)
        strip = Image.new("RGB", (W, height + label_h), "white")
        x = 0
        for i in ims:
            strip.paste(i, (x, 0))
            x += i.size[0] + pad
        built.append(strip)
    W = max(b.size[0] for b in built)
    scaled = []
    for b in built:
        if len(built) > 1 and b.size[0] != W:
            b = b.resize((W, round(b.size[1] * W / b.size[0])), Image.LANCZOS)
        scaled.append(b)
    H = sum(b.size[1] for b in scaled) + pad * (len(scaled) - 1)
    out = Image.new("RGB", (W, H), "white")
    y = 0
    for b in scaled:
        out.paste(b, ((W - b.size[0]) // 2, y))
        y += b.size[1] + pad
    out.save(OUT / f"{name}.png", optimize=True)
    LOG[name] = {"size": out.size, "panels": [[str(Path(p).relative_to(REPO)) for p, _ in row] for row in rows]}


def copy(name, src):
    im = _load(src)
    im.save(OUT / f"{name}.png", optimize=True)
    LOG[name] = {"size": im.size, "panels": [[str(Path(src).relative_to(REPO))]]}


def counts():
    num = json.loads((REPO / "report/spandb/numbers_v5_rt.json").read_text())
    ana = json.loads((REPO / "report/spandb/analysis_v5_rt.json").read_text())
    exp = json.loads((REPO / "report/explore/explore_spandb.json").read_text())
    rob = json.loads((REPO / "report/explore/robustness_cycles.json").read_text())
    cyc = json.loads((REPO / "report/cycles/cycles_v5_all.json").read_text())["summary"]
    rows = [r for r in csv.DictReader((REPO / "report/spandb/analysis_v5_rt.csv").open())
            if r["room_temperature"] == "True" and r["anode_reference"] == "Li"]
    ref10 = rob["all_series_model_free"]["reference_from_cycle_10"]
    mid = exp["midpoint_potential"]["all_tests_cycles_5_to_50"]
    both = exp["charge_curves"]["cycling"]
    c = {"screened": num["db"]["papers"], "extracted": num["db"]["papers_extracted"], "cells": num["db"]["cells"],
         "curves": num["db"]["curves"], "curves_rt": exp["data"]["curves_with_points"],
         "rate_cells": num["cells_two_or_more_currents"], "fitted": ana["n_fitted"],
         "fitted_papers": len({r["paper"] for r in rows}),
         "within_25": sum(r["good"] == "True" for r in rows), "described": ana["n_described"],
         "described_papers": ana["B_params_by_class"]["papers"],
         "cyc_series": rob["all_series_model_free"]["reference_from_cycle_2"]["series_found"],
         "cyc_trend": ref10["series_with_trend"], "cyc_papers": ref10["papers"],
         "pinn_series": cyc["n_series"], "pinn_usable": cyc["usable_series"],
         "both_cycles": both["cycles_with_both_branches"], "both_cells": both["cells"],
         "mid_cells": mid["cells"], "mid_papers": mid["papers"]}
    assert len(rows) == c["fitted"], (len(rows), c["fitted"])
    return c


def workflow(c):
    """Figure 1: from the publications to the three analyses."""
    plt.rcParams.update({"font.family": FONT})
    f, ax = plt.subplots(figsize=(13.2, 7.4), dpi=200)
    ax.set_xlim(0, 132)
    ax.set_ylim(0, 74)
    ax.axis("off")

    def box(x, y, w, h, text, fc="white", ec=GRY, col=INK, size=12.5, bold=False):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.2,rounding_size=1.2", fc=fc, ec=ec, lw=1.3))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=size, color=col,
                fontweight="bold" if bold else "normal", linespacing=1.35)

    def arrow(x0, y0, x1, y1):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=16, lw=1.4, color=GRY,
                                     shrinkA=0, shrinkB=0))

    n = lambda v: f"{v:,}"
    # top row: the database
    box(3, 62, 34, 9, f"{n(c['screened'])} publications screened", fc=PALE)
    box(45, 62, 42, 9, f"Database: {n(c['extracted'])} publications,\n{n(c['cells'])} cells, {n(c['curves'])} digitized curves",
        fc=PALE)
    box(95, 62, 34, 9, f"Room temperature,\nvoltage curves: {n(c['curves_rt'])}", fc=PALE)
    arrow(37.4, 66.5, 44.6, 66.5)
    arrow(87.4, 66.5, 94.6, 66.5)
    cols = [
        (3, "Rate tests",
         f"{n(c['rate_cells'])} cells with discharge curves\nat two or more currents",
         "PINN fit of two currents\n(8 parameters, cell geometry);\nother currents predicted blind",
         f"{n(c['fitted'])} cells fitted, {n(c['within_25'])} within 25 mV,\n{n(c['described'])} described "
         f"({n(c['described_papers'])} publications)",
         "Reaction potentials, kinetics,\ncell resistance"),
        (47, "Cycling tests",
         f"{n(c['cyc_series'])} series of discharge curves\nat one current",
         "Curve registration on a reference\ncycle (cycle 10 or later):\n" + r"$V_n(q) \approx V_{ref}(q/s) - \delta$",
         f"{n(c['cyc_trend'])} series, {n(c['cyc_papers'])} publications\n(PINN cycle fit: {n(c['pinn_usable'])} of "
         f"{n(c['pinn_series'])} series)",
         "Active material left (s),\nadditional voltage loss (δ)"),
        (91, "Charge and discharge",
         f"{n(c['both_cycles'])} cycles with both branches,\n{n(c['both_cells'])} cells",
         "Mean voltage of each branch:\nmidpoint and gap",
         f"{n(c['mid_cells'])} cells, {n(c['mid_papers'])} publications\n(cycles 5 to 50)",
         "Potential of the material,\npolarization"),
    ]
    for x, head, data, method, result, out in cols:
        w = 38
        arrow(x + w / 2, 61.6, x + w / 2, 57.4) if head == "Cycling tests" else None
        box(x, 50, w, 7, head, fc=MAR, ec=MAR, col="white", size=14, bold=True)
        box(x, 39, w, 9, data)
        box(x, 25, w, 12, method)
        box(x, 13, w, 10, result)
        box(x, 2, w, 9, out, fc="#ead6d6", ec=MAR, col=MAR, bold=True)
        for y0, y1 in ((38.8, 37.4), (24.8, 23.4), (12.8, 11.4)):
            arrow(x + w / 2, y0, x + w / 2, y1)
    # the database feeds the three analyses
    ax.plot([22, 110], [59.5, 59.5], color=GRY, lw=1.4)
    ax.plot([66, 66], [61.6, 59.5], color=GRY, lw=1.4)
    for x in (22, 110):
        arrow(x, 59.5, x, 57.4)
    arrow(66, 59.5, 66, 57.4)
    f.savefig(OUT / "fig1_workflow.png", facecolor="white", bbox_inches="tight", pad_inches=0.15)
    plt.close(f)
    LOG["fig1_workflow"] = {"size": Image.open(OUT / "fig1_workflow.png").size, "counts": c}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    c = counts()
    workflow(c)
    left, right = split_two_panels(CD / "c11_charge_curves.png")
    compose("fig2_pinn_accuracy", [[(FD / "a1_theta.png", None), (FD / "f1_known_truth.png", None)]])
    compose("fig3_rate_fits", [[(CD / "c1_rate_example.png", None), (FD / "f2_loading.png", None)]])
    compose("fig4_resistance", [[(CD / "c11_charge_curves.png", right), (FD / "f4_pairs.png", None)]])
    compose("fig5_potentials", [[(FD / "f3_class_effects.png", None), (FD / "f5_sulfur_content.png", None)]])
    compose("fig6_cycle_analysis", [[(FD / "f6_cycle_example.png", None), (CD / "c10_register_vs_network.png", None)]])
    compose("fig7_fade", [[(CD / "c6_capacity_vs_material.png", None), (CD / "c11_charge_curves.png", left)]])
    copy("fig8_fade_factors", FD / "f7_fade.png")
    copy("figS1_pinn_errors", GEO / "v5_errors.png")
    copy("figS2_known_truth", GEO / "v5_known_truth.png")
    copy("figS3_example_fits", SDB / "sdb_examples.png")
    copy("figS4_blind_predictions", SDB / "sdb_predictions.png")
    copy("figS5_registration_schematic", EXT / "registration_schematic.png")
    copy("figS6_cycle_known_truth", FD / "a2_cycles_truth.png")
    copy("figS7_first_cycle", EX / "exp_first_cycle.png")
    copy("figS8_rate_tests_model_free", EX / "exp_rate.png")
    copy("figS9_network_subset", CD / "c7_network_vs_all.png")
    copy("figS10_same_publication_carbonate", EX / "rob_within_paper.png")
    copy("figS11_doped_pairs", CD / "c12_doped.png")
    (OUT / "figures.json").write_text(json.dumps(LOG, indent=1, default=str))
    for k, v in LOG.items():
        print(f"{k:36s} {v['size']}")


if __name__ == "__main__":
    main()
