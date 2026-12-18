"""Label of the SPAN material (report/spandb/analyze_spandb.dopant_of, rule of 2026-11-28).

The strings are entries of the `dopants` field of the SPAN-DB materials table.  The earlier rule labelled undoped
controls such as "none (Te 0 wt%, x = 0)" as doped and found Se / Te inside words such as "carbonate-based"."""
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "report" / "spandb"))
sys.path.insert(0, str(REPO / "scripts"))

from analyze_spandb import dopant_of  # noqa: E402


def label(dopants, name="SPAN", cell_text=""):
    return dopant_of({"dopants": dopants, "label_in_paper": name}, cell_text)


def test_unmodified_entries():
    for d in ("", "NR", "NA", "none", "none reported", "none declared", "none (control)", "none (Te 0 wt%, x = 0)",
              "none (Se/Te = 0 wt%, x = 0 in Table S1)", "none (EDS/Raman/FT-IR show no Cl doping)",
              "none (absence of TiO2)", "NA (N from PAN backbone; no added dopant)", "no MWCNTs (functional-group series)",
              "0 wt% MWCNTs (pristine), loading series"):
        assert label(d) == "none", d


def test_selenium_and_tellurium_are_element_symbols():
    assert label("Se 6.315 wt% (S/Se molar 1/0.06); S+Se 47.25 wt%") == "Se"
    assert label("Se (from SeS2); Se content NR") == "Se"
    assert label("Te 9.435 wt% (Table S1), x = 0.052 in TexS1-xPAN") == "Te"
    assert label("Te (nominal Te0.05S0.95) + Li7P3S11 coating + CNT") == "Te"
    # the electrolyte text and words that contain the letters are not a dopant
    assert label("NA", "SPAN-350", "NR (carbonate-solvent based)") == "none"
    assert label("NR", "SPAN (Se-free; only in Fig. S10e)") == "none"
    assert label("NR", "SePAN") == "Se"                      # the label is used only when the field is empty or NR


def test_other_modifiers():
    for d in ("TiO2 anatase, 14.7 wt% (TGA in O2)", "iodine (4.65 at% I by XPS)", "CoS2 (Co 1.18 wt% by EA)",
              "multiwalled CNT, mass ratio CNT:PAN = 12 wt%", "none (CNT filler)", "NA (PDA surface coating ~1.2 wt%)",
              "none (contains ca. 8 wt% GNS, graphene nanosheets)", "NR (DG used as vulcanization accelerator)",
              "none reported (PBD used as cross-linking agent)",
              "CoSe2 10 wt% (nominal); ICP-OES Co 3.94 wt%, Se 6.97 wt% (Table S3)"):
        assert label(d) == "other", d
