"""Diagram of what the benchmark adds and how the mismatch test differs (README, 'How the
benchmark works').

Hand-laid SVG in the same style as ambient_problem.svg and benchmark_pipeline.svg. The only
numbers are the README's class B results at 10% added soup (Phase 4 report, Table 19).

Usage: python3 make_soup_mix_fig.py <output folder>
"""
import sys
from xml.sax.saxutils import escape

OUT = sys.argv[1]
INK, INK2, BOX, EDGE, CELL = "#1F2328", "#555B66", "#F3F5F8", "#8A8F98", "#3B6FB6"
RBC, OWN = "#D1495B", "#D9932B"          # soup from burst red blood cells; soup like the sample's own
GOOD_BG, GOOD_EDGE, GOOD_INK = "#E8F4EC", "#3F8F5A", "#1E6B3A"
BAD_BG, BAD_EDGE, BAD_INK = "#FBEAEA", "#C0394B", "#A3262F"
W, H = 960, 600

out = []
a = out.append
a(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Helvetica, Arial, sans-serif">')
a('  <title>What the benchmark adds to group B, and the same-mix and different-mix cases</title>')
a('  <desc>The added soup is half soup like the sample\'s own and half soup from burst red blood cells. '
  'It goes into the empty droplets and into the droplets with a cell. Correction tools learn the soup '
  'from empty droplets and subtract it. With the same mix in both, 2 or fewer class B false differences '
  'are left at 10% added soup; when the cells get no red-blood-cell soup, 160 to 182 are left, against 205 '
  'without correction.</desc>')
a('  <defs><marker id="arr" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="8" markerHeight="8" orient="auto-start-reverse">'
  f'<path d="M0,0 L10,5 L0,10 z" fill="{INK2}"/></marker></defs>')
a(f'  <rect x="0" y="0" width="{W}" height="{H}" rx="14" fill="#FFFFFF"/>')

OFFS = [(-24, -14), (22, -18), (26, 12), (-20, 20), (0, -28), (4, 27)]


def text(x, y, s, size=13, fill=INK2, bold=False, anchor="start"):
    w = ' font-weight="bold"' if bold else ""
    a(f'  <text x="{x}" y="{y}" font-size="{size}" fill="{fill}"{w} text-anchor="{anchor}">{escape(s)}</text>')


def own(x, y, s=8):
    a(f'  <rect x="{x - s / 2}" y="{y - s / 2}" width="{s}" height="{s}" fill="{OWN}"/>')


def rbc(x, y, r=4.5):
    a(f'  <circle cx="{x}" cy="{y}" r="{r}" fill="{RBC}"/>')


def droplet(cx, cy, r, cell, mix):
    """mix: list of 'o' (own) / 'r' (red blood cell), placed at OFFS scaled to r."""
    a(f'  <circle cx="{cx}" cy="{cy}" r="{r}" fill="{BOX}" stroke="{EDGE}" stroke-width="2"/>')
    if cell:
        a(f'  <circle cx="{cx}" cy="{cy}" r="{r * 0.4:.1f}" fill="{CELL}"/>')
    k = r / 40
    for (dx, dy), m in zip(OFFS, mix):
        (own if m == "o" else rbc)(cx + dx * k, cy + dy * k)


def arrow(x1, y1, x2, y2):
    a(f'  <line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{INK2}" stroke-width="2" marker-end="url(#arr)"/>')


HALF = ["o", "r", "o", "r", "o", "r"]
NO_RBC = ["o"] * 6

# ---- Row 1: what is added -------------------------------------------------------
text(35, 40, "What the benchmark adds to group B", 20, INK, True)
a(f'  <rect x="35" y="74" width="270" height="124" rx="10" fill="{BOX}" stroke="{EDGE}" stroke-width="1.5"/>')
text(51, 101, "Added soup", 15, INK, True)
own(59, 125)
text(75, 130, "Soup like the sample's own")
rbc(59, 152)
text(75, 157, "Soup from burst red blood cells")
text(51, 184, "Mixed half and half")

arrow(306, 136, 377, 136)
droplet(430, 136, 48, False, HALF)
a(f'  <path d="M270,74 V60 H640 V82" fill="none" stroke="{INK2}" stroke-width="2" marker-end="url(#arr)"/>')
droplet(640, 136, 48, True, HALF)
text(430, 208, "Empty droplet: soup only", 13, INK, anchor="middle")
text(430, 226, "Tools learn the soup here", 13, INK2, anchor="middle")
text(640, 208, "Droplet with a cell", 13, INK, anchor="middle")
text(640, 226, "Cell's own RNA plus soup", 13, INK2, anchor="middle")
text(730, 116, "Correction tools assume", 13, INK, True)
text(730, 136, "the soup in cells has the")
text(730, 156, "same mix as the soup in")
text(730, 176, "empty droplets.")

# ---- Row 2: same mix vs different mix ------------------------------------------
text(35, 282, "Same mix, or a different one (both at 10% added soup)", 20, INK, True)


def panel(px, title, cell_mix, lines, result, bg, edge, ink):
    a(f'  <rect x="{px}" y="302" width="435" height="248" rx="10" fill="#FFFFFF" stroke="{edge}" stroke-width="1.5"/>')
    text(px + 16, 330, title, 15, ink, True)
    droplet(px + 80, 392, 40, False, HALF)
    droplet(px + 200, 392, 40, True, cell_mix)
    text(px + 80, 452, "Empty droplet", 12, INK2, anchor="middle")
    text(px + 200, 452, "Droplet with a cell", 12, INK2, anchor="middle")
    for i, ln in enumerate(lines):
        text(px + 262, 372 + 20 * i, ln, 13, INK if i == 0 else INK2, i == 0)
    a(f'  <rect x="{px + 16}" y="472" width="403" height="60" rx="8" fill="{bg}" stroke="{edge}" stroke-width="1"/>')
    text(px + 32, 497, result[0], 14, ink, True)
    text(px + 32, 518, result[1], 13, ink)


panel(35, "Same mix (main benchmark)", HALF,
      ["Tools subtract", "the 50:50 mix they", "learned: it matches", "the cells' soup."],
      ("2 or fewer left", "class B false differences, after correction"),
      GOOD_BG, GOOD_EDGE, GOOD_INK)
panel(490, "Different mix (mismatch test)", NO_RBC,
      ["Tools subtract", "the 50:50 mix they", "learned: wrong for", "these cells."],
      ("160–182 left", "class B false differences, against 205 without correction"),
      BAD_BG, BAD_EDGE, BAD_INK)

text(925, 580, "Schematic, not data. The original soup, in every droplet of both groups, is not drawn.",
     12, EDGE, anchor="end")
a('</svg>')

open(f"{OUT}/soup_mix.svg", "w").write("\n".join(out) + "\n")
print("done")
