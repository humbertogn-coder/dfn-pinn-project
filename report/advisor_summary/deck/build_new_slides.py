"""Fill the two new SPAN-chemistry slides (slide12.xml, slide13.xml) and apply small fixes to slides 3, 9 and 11.

Style copied from the existing deck: Arial, text 1F1F1F, Texas A&M maroon 500000, rounded white cards with a
1.5 pt maroon outline, maroon rounded bar at the bottom. Numbers from report/advisor_summary/numbers.json.
"""
import re
from pathlib import Path
from xml.sax.saxutils import escape

D = Path(__file__).resolve().parent / "unpacked" / "ppt" / "slides"
FONT = ('<a:latin typeface="Arial" pitchFamily="34" charset="0"/><a:ea typeface="Arial" pitchFamily="34" charset="-122"/>'
        '<a:cs typeface="Arial" pitchFamily="34" charset="-120"/>')


def run(text, sz=1400, b=False, color="1F1F1F", u=False):
    return (f'<a:r><a:rPr lang="en-US" sz="{sz}"{" b=\"1\"" if b else ""}{" u=\"sng\"" if u else ""} dirty="0">'
            f'<a:solidFill><a:srgbClr val="{color}"/></a:solidFill>{FONT}</a:rPr><a:t>{escape(text)}</a:t></a:r>')


def para(runs, sz=1400, algn="l", bullet=False, ln=2100, before=0):
    ppr = (f'<a:pPr marL="156718" indent="-156718" algn="{algn}"><a:lnSpc><a:spcPts val="{ln}"/></a:lnSpc>'
           + (f'<a:spcBef><a:spcPts val="{before}"/></a:spcBef>' if before else "")
           + '<a:buSzPct val="100000"/><a:buChar char="•"/></a:pPr>') if bullet else \
          (f'<a:pPr marL="0" indent="0" algn="{algn}"><a:lnSpc><a:spcPts val="{ln}"/></a:lnSpc>'
           + (f'<a:spcBef><a:spcPts val="{before}"/></a:spcBef>' if before else "") + '<a:buNone/></a:pPr>')
    return f'<a:p>{ppr}{"".join(runs)}<a:endParaRPr lang="en-US" sz="{sz}" dirty="0"/></a:p>'


def textbox(sid, name, x, y, w, h, paras, anchor="t"):
    return (f'<p:sp><p:nvSpPr><p:cNvPr id="{sid}" name="{name}"/><p:cNvSpPr txBox="1"/><p:nvPr/></p:nvSpPr><p:spPr>'
            f'<a:xfrm><a:off x="{x}" y="{y}"/><a:ext cx="{w}" cy="{h}"/></a:xfrm><a:prstGeom prst="rect"><a:avLst/>'
            f'</a:prstGeom><a:noFill/><a:ln/></p:spPr><p:txBody><a:bodyPr wrap="square" lIns="0" tIns="0" rIns="0" '
            f'bIns="0" rtlCol="0" anchor="{anchor}"><a:normAutofit/></a:bodyPr><a:lstStyle/>{"".join(paras)}</p:txBody></p:sp>')


def card(sid, name, x, y, w, h):
    return (f'<p:sp><p:nvSpPr><p:cNvPr id="{sid}" name="{name}"/><p:cNvSpPr/><p:nvPr/></p:nvSpPr><p:spPr>'
            f'<a:xfrm><a:off x="{x}" y="{y}"/><a:ext cx="{w}" cy="{h}"/></a:xfrm><a:prstGeom prst="roundRect">'
            f'<a:avLst><a:gd name="adj" fmla="val 9350"/></a:avLst></a:prstGeom><a:solidFill><a:srgbClr val="FFFFFF"/>'
            f'</a:solidFill><a:ln w="19050"><a:solidFill><a:srgbClr val="500000"/></a:solidFill><a:prstDash val="solid"/>'
            f'</a:ln></p:spPr><p:txBody><a:bodyPr/><a:lstStyle/><a:p><a:endParaRPr lang="en-US"/></a:p></p:txBody></p:sp>')


def bar(sid, name, x, y, w, h, runs):
    return (f'<p:sp><p:nvSpPr><p:cNvPr id="{sid}" name="{name}"/><p:cNvSpPr/><p:nvPr/></p:nvSpPr><p:spPr>'
            f'<a:xfrm><a:off x="{x}" y="{y}"/><a:ext cx="{w}" cy="{h}"/></a:xfrm><a:prstGeom prst="roundRect">'
            f'<a:avLst><a:gd name="adj" fmla="val 29271"/></a:avLst></a:prstGeom><a:solidFill><a:srgbClr val="500000"/>'
            f'</a:solidFill><a:ln/></p:spPr><p:txBody><a:bodyPr wrap="square" lIns="183964" tIns="82364" rIns="91440" '
            f'bIns="56964" rtlCol="0" anchor="t"><a:normAutofit/></a:bodyPr><a:lstStyle/>'
            f'{para(runs, sz=1400, ln=2000)}</p:txBody></p:sp>')


def header(xml, title):
    """Everything up to and including the 'Texas A&M' text box, with the new title."""
    end = xml.index('</p:sp>', xml.index('name="Text 2"')) + len('</p:sp>')
    head = xml[:end]
    head = re.sub(r'(<p:cNvPr id="3" name="Text 1"/>.*?<a:t>)[^<]*(</a:t>)', lambda m: m.group(1) + escape(title) + m.group(2),
                  head, count=1, flags=re.S)
    return head


TAIL = '</p:spTree></p:cSld><p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr></p:sld>'
W = 12192000
X0, CW = 609600, 10972801            # content left edge and width used by the deck

# ------------------------------------------------------------------ slide 12: figure + two short blocks
s12 = (D / "slide12.xml").read_text(encoding="utf-8")
pic = re.search(r'<p:pic>.*?</p:pic>', s12, re.S).group(0)
fig_w = 6959581
fig_h = round(fig_w / 1.9604166666666667)
fig_y = 1384300
pic = re.sub(r'descr="[^"]*"', 'descr="SPAN500 cycles 1-3 and SPAN300, SPAN320, SPAN500 (cycle 2) at C/10: measured discharge '
             'curves with the PINN-calibrated model, and the fitted potential of each of the three reduction steps"', pic)
pic = re.sub(r'<a:srcRect[^/]*/>', '', pic)
pic = re.sub(r'<a:off x="\d+" y="\d+"/><a:ext cx="\d+" cy="\d+"/>',
             f'<a:off x="622300" y="{fig_y}"/><a:ext cx="{fig_w}" cy="{fig_h}"/>', pic)
frame = (f'<p:sp><p:nvSpPr><p:cNvPr id="6" name="Figure frame"/><p:cNvSpPr/><p:nvPr/></p:nvSpPr><p:spPr><a:xfrm>'
         f'<a:off x="615950" y="{fig_y - 6350}"/><a:ext cx="{fig_w + 12700}" cy="{fig_h + 12700}"/></a:xfrm>'
         f'<a:prstGeom prst="rect"><a:avLst/></a:prstGeom><a:noFill/><a:ln w="12700"><a:solidFill><a:srgbClr val="500000"/>'
         f'</a:solidFill><a:prstDash val="solid"/></a:ln></p:spPr><p:txBody><a:bodyPr/><a:lstStyle/><a:p>'
         f'<a:endParaRPr lang="en-US"/></a:p></p:txBody></p:sp>')
cap_y = fig_y + fig_h + 90000
caption = textbox(7, "Figure caption", 504825, cap_y, 7194530, 480000, [para([
    run("Figure 8.", 1200, b=True),
    run(" SPAN500 cycles 1–3 (a, b) and SPAN300 / 320 / 500, cycle 2 (c, d), C/10. Thick: measured; dashed: model "
        "calibrated by the inverse PINN (S: effective sulfur). Bars: potential of each step; black: Simanjuntak values. "
        "Data: Wang et al., Nat. Mater. 2026.", 1200)], sz=1200, algn="ctr", ln=1500)])
RX, RW = 7848541, 3845875
blocks = [
    textbox(8, "Block 1 title", RX, 1371600, RW, 274300, [para([run("SPAN500, cycles 1–3 (a, b):", u=True)], ln=1960)]),
    textbox(9, "Block 1 text", RX + 97282, 1696703, RW - 104902, 1400000, [
        para([run("Cycle 1: all steps 92–470 mV lower")], bullet=True),
        para([run("Extra capacity reads as +28 % sulfur, close to the 26 % first-cycle loss")], bullet=True),
        para([run("Cycle 3: step 3 still rising (+139 mV)")], bullet=True)]),
    textbox(10, "Block 2 title", RX, 3200000, RW, 274300, [para([run("SPAN300 / 320 / 500 (c, d):", u=True)], ln=1960)]),
    textbox(11, "Block 2 text", RX + 97282, 3525103, RW - 104902, 1400000, [
        para([run("SPAN500 steps 68–234 mV below SPAN300 (step 3 most)")], bullet=True),
        para([run("Active sulfur 52 → 45 → 40 wt%")], bullet=True),
        para([run("Plateau shift and sulfur loss separated")], bullet=True)]),
]
bar_y = cap_y + 480000 + 120000
s12_new = (header(s12, "Nat. Mater. SPAN Results") + pic + frame + caption + "".join(blocks)
           + bar(12, "Takeaway bar", X0, bar_y, CW, 520660,
                 [run("Effective S₄-model parameters: they size the shifts; the mechanisms come from the Nat. Mater. "
                      "structure data", 1400, color="FFFFFF")]) + TAIL)
(D / "slide12.xml").write_text(s12_new, encoding="utf-8")

# ------------------------------------------------------------------ slide 13: four conclusion cards
s13 = (D / "slide13.xml").read_text(encoding="utf-8")
gap_x, gap_y = 290000, 228600
cw = (CW - gap_x) // 2
ch = 1749900
cards = [
    ("344 of 470 mV", "At 1 C, contact resistance costs most of the voltage",
     "Kinetics 136 mV, electrolyte 32 mV (Simanjuntak cell): a better electrode–collector contact helps more than "
     "faster SPAN chemistry."),
    ("60 %", "The capacity lost at 1 C is the third reduction step",
     "At the 1.0 V cut-off most chains are still PAN-S₂Li; Li₂S forms evenly through the electrode, so ion transport "
     "is not the limit."),
    ("92–470 mV", "SPAN500's first discharge runs much lower",
     "Its extra capacity appears as +28 % 'sulfur', close to the 26 % first-cycle loss (CE 74 %), in line with Li "
     "trapping (Nat. Mater.)."),
    ("52 → 40 wt%", "Hotter synthesis: lower steps, less sulfur",
     "SPAN300 → SPAN500: all three step potentials drop 68–234 mV (step 3 most); chain length and sulfur content "
     "are separated."),
]
shapes, sid = [], 5
for i, (num, head, body) in enumerate(cards):
    r, c = divmod(i, 2)
    x = X0 + c * (cw + gap_x)
    y = 1371600 + r * (ch + gap_y)
    shapes.append(card(sid, f"Card {i + 1}", x, y, cw, ch)); sid += 1
    shapes.append(textbox(sid, f"Card {i + 1} text", x + 228600, y + 160000, cw - 457200, ch - 260000, [
        para([run(num, 2800, b=True, color="500000")], sz=2800, ln=3200),
        para([run(head, 1500, b=True)], sz=1500, ln=1900, before=300),
        para([run(body, 1300)], sz=1300, ln=1700, before=300)])); sid += 1
bar_y13 = 1371600 + 2 * ch + gap_y + 228600
s13_new = (header(s13, "SPAN Chemistry: Conclusions") + "".join(shapes)
           + bar(sid, "Next-step bar", X0, bar_y13, CW, 520660,
                 [run("Next: ", 1400, b=True, color="FFFFFF"),
                  run("one 1 C discharge of the same SPAN cell would fix the kinetics (C/10-only fits differ by 135 mV "
                      "at 1 C)", 1400, color="FFFFFF")]) + TAIL)
(D / "slide13.xml").write_text(s13_new, encoding="utf-8")

# ------------------------------------------------------------------ small fixes
# slide 9: the Nat. Mater. results are now plotted on the next slide
s9 = (D / "slide9.xml").read_text(encoding="utf-8")
if "Nat. Mater. SPANs (not plotted):" in s9:
        (D / "slide9.xml").write_text(s9.replace("Nat. Mater. SPANs (not plotted):", "Nat. Mater. SPANs (Figure 8):"), encoding="utf-8")
# slide 3: the table frame was shorter than the table (last row cut, bar overlapping)
s3 = (D / "slide3.xml").read_text(encoding="utf-8")
n = s3.count('<a:off x="609600" y="1371600"/><a:ext cx="10972801" cy="2598420"/>')
assert n in (0, 2), n
s3 = s3.replace('<a:off x="609600" y="1371600"/><a:ext cx="10972801" cy="2598420"/>',
                '<a:off x="609600" y="1371600"/><a:ext cx="10972801" cy="3017520"/>')
assert s3.count('<a:off x="609600" y="4173201"/>') in (0, 1)
s3 = s3.replace('<a:off x="609600" y="4173201"/>', '<a:off x="609600" y="4617720"/>')
(D / "slide3.xml").write_text(s3, encoding="utf-8")
# slide 11: key point 4 mentions the new chemistry results
s11 = (D / "slide11.xml").read_text(encoding="utf-8")
old = "Reveals chemistry: contact resistance dominates at 1 C; synthesis temperature shifts the step potentials"
if old in s11:
    s11 = s11.replace(old, "Reveals chemistry: contact resistance dominates at 1 C; first-cycle activation and "
                           "synthesis-temperature shifts quantified")
    (D / "slide11.xml").write_text(s11, encoding="utf-8")
print("ok", fig_h, cap_y, bar_y, bar_y13)
