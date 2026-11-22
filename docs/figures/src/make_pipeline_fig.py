"""Diagram of how the benchmark works (README approach section; Phase 0 report, Figure 2).

Hand-laid SVG in the same style as ambient_problem.svg. No data values beyond the design
facts stated in the README approach section.

Usage: python3 make_pipeline_fig.py <output folder>
"""
import sys
from xml.sax.saxutils import escape

OUT = sys.argv[1]
INK, INK2, BOX, EDGE, CELL, SOUP = "#1F2328", "#555B66", "#F3F5F8", "#8A8F98", "#3B6FB6", "#D1495B"
W, H = 960, 530

row1 = [
    ("1", "Real data", ["11 healthy mouse embryo", "samples (E8.0–E8.5),", "empty droplets included"]),
    ("2", "Two fake groups", ["A and B (5 and 6 samples),", "balanced for age and batch;", "5 random splits"]),
    ("3", "Plant real changes", ["540 genes in 4 cell types:", "half made higher in B,", "half made lower"]),
    ("4", "Add extra soup to B", ["0–20% of a typical cell's", "counts; half of it from", "red blood cells"]),
]
row2 = [
    ("5", "Handle the soup", ["No correction · OSCA filters (2)", "OSCA subtraction · SoupX (2 modes)", "DecontX · FastCAR (stress tests)"]),
    ("6", "One shared comparison", ["The same pseudobulk test (edgeR)", "for every method, at a 5%", "false-discovery rate"]),
    ("7", "Score against the known answer", ["False differences in no-change", "ambient genes (class B); real", "changes kept (class C); error rate"]),
]

out = []
a = out.append
a(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Helvetica, Arial, sans-serif">')
a('  <title>How the benchmark works: build test data with a known answer, then test every method the same way</title>')
a('  <defs><marker id="arr" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="8" markerHeight="8" orient="auto-start-reverse">'
  f'<path d="M0,0 L10,5 L0,10 z" fill="{INK2}"/></marker></defs>')
a(f'  <rect x="0" y="0" width="{W}" height="{H}" rx="14" fill="#FFFFFF"/>')


def box(x, y, w, h, num, head, lines, accent):
    a(f'  <rect x="{x}" y="{y}" width="{w}" height="{h}" rx="10" fill="{BOX}" stroke="{EDGE}" stroke-width="1.5"/>')
    a(f'  <circle cx="{x + 22}" cy="{y + 24}" r="12" fill="{accent}"/>')
    a(f'  <text x="{x + 22}" y="{y + 29}" font-size="13" font-weight="bold" fill="#FFFFFF" text-anchor="middle">{num}</text>')
    a(f'  <text x="{x + 42}" y="{y + 29}" font-size="15" font-weight="bold" fill="{INK}">{escape(head)}</text>')
    for i, ln in enumerate(lines):
        a(f'  <text x="{x + 14}" y="{y + 58 + 19 * i}" font-size="13" fill="{INK2}">{escape(ln)}</text>')


def arrow(x1, y1, x2, y2):
    a(f'  <line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{INK2}" stroke-width="2" marker-end="url(#arr)"/>')


# Row 1: build the test data
a(f'  <text x="35" y="40" font-size="20" font-weight="bold" fill="{INK}">Build test data with a known answer</text>')
bw, gap, y1, h1 = 200, 30, 58, 124
for i, (n, hd, ls) in enumerate(row1):
    x = 35 + i * (bw + gap)
    box(x, y1, bw, h1, n, hd, ls, SOUP if n == "4" else CELL)
    if i:
        arrow(x - gap + 2, y1 + h1 / 2, x - 3, y1 + h1 / 2)

# connector row 1 -> row 2
x4 = 35 + 3 * (bw + gap) + bw / 2
y2, h2, gap2 = 272, 124, 40
widths2 = [260, 260, 290]
a(f'  <text x="35" y="{y1 + h1 + 44}" font-size="20" font-weight="bold" fill="{INK}">Test every method the same way</text>')
a(f'  <path d="M{x4},{y1 + h1} V{y1 + h1 + 58} H160 V{y2 + 7}" fill="none" stroke="{INK2}" stroke-width="2" marker-end="url(#arr)"/>')

# Row 2: test every method the same way
x = 35
for i, (n, hd, ls) in enumerate(row2):
    if i:
        arrow(x - gap2 + 2, y2 + 10 + h2 / 2, x - 3, y2 + 10 + h2 / 2)
    box(x, y2 + 10, widths2[i], h2, n, hd, ls, CELL)
    x += widths2[i] + gap2

# Stress-test band
yb = y2 + h2 + 34
a(f'  <rect x="35" y="{yb}" width="890" height="76" rx="10" fill="#FFFFFF" stroke="{EDGE}" stroke-width="1.5" stroke-dasharray="6 4"/>')
a(f'  <text x="51" y="{yb + 28}" font-size="14" font-weight="bold" fill="{INK}">Stress tests rerun steps 4–7 with:</text>')
a(f'  <text x="290" y="{yb + 28}" font-size="13" fill="{INK2}">soup in cells that differs from soup in empty droplets · the same amount of extra soup</text>')
a(f'  <text x="51" y="{yb + 52}" font-size="13" fill="{INK2}">in both groups · cell clusters found from the data · FastCAR. A diagnostic (Phase 5) then tried to detect a mismatched soup from real-data signals.</text>')
a('</svg>')

open(f"{OUT}/benchmark_pipeline.svg", "w").write("\n".join(out) + "\n")
print("done")
