"""Phase 5 report figure: out-of-fold sensitivity of the best single signals and the four candidates.

Values are copied from docs/reports/numbers/phase5_diagnostic_numbers.md, tables "3b: overall"
(S1 bimodality; (ii) tools' auto - Hb) and "3c: overall" (C1-C4): sensitivity, cluster-bootstrap
interval and specificity on contaminated matched negatives.

Usage: python3 make_phase5_fig.py <output folder>
"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

OUT = sys.argv[1]

SURF = "#fcfcfb"; INK = "#0b0b0b"; INK2 = "#52514e"; MUTED = "#8a8985"; GRID = "#e4e3df"
SIG = "#52514e"; CAND = "#2a78d6"; STOP = "#eb6834"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11, "axes.edgecolor": GRID,
    "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none",
    "svg.hashsalt": "phase5",
})

# (label, sensitivity, CI low, CI high, specificity, kind)
rows = [
    ("S1 bimodality\n(single signal)", 0.516, 0.324, 0.778, 0.879, "signal"),
    ("Tools' automatic minus\nhemoglobin-guided (single signal)", 0.238, 0.183, 0.308, 0.875, "signal"),
    ("C1: bimodality OR\ntools' disagreement", 0.659, 0.477, 0.892, 0.923, "cand"),
    ("C2: bimodality OR\nresidual soup", 0.595, 0.394, 0.850, 0.863, "cand"),
    ("C3: C1 OR\nresidual soup", 0.659, 0.477, 0.892, 0.907, "cand"),
    ("C4: ridge logistic\nmodel", 0.579, 0.397, 0.817, 0.871, "cand"),
]

fig, ax = plt.subplots(figsize=(9, 5.6))
fig.patch.set_facecolor(SURF)
fig.patches.append(FancyBboxPatch((0, 0), 1, 1, boxstyle="round,pad=0,rounding_size=0.02",
                                  transform=fig.transFigure, fc=SURF, ec=GRID, lw=1, zorder=-10))
ax.set_facecolor(SURF)
ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
ax.spines["left"].set_visible(False); ax.tick_params(length=0)
fig.subplots_adjust(left=0.30, right=0.84, top=0.76, bottom=0.14)

n = len(rows)
for i, (lab, s, lo, hi, spec, kind) in enumerate(rows):
    y = n - 1 - i
    col = CAND if kind == "cand" else SIG
    ax.plot([lo, hi], [y, y], color=col, lw=2.5, solid_capstyle="round")
    ax.plot(s, y, "o", color=col, ms=9, mec=SURF, mew=2, zorder=3)
    ax.text(s, y + 0.28, f"{s + 1e-9:.2f}", ha="center", fontsize=9.5, color=INK)
    ax.text(1.03, y, f"{spec + 1e-9:.2f}", va="center", fontsize=10, color=INK2, transform=ax.get_yaxis_transform())

ax.text(1.03, n - 0.35, "Specificity", va="bottom", fontsize=9.5, color=INK2, transform=ax.get_yaxis_transform())
for x, lab, ha in [(0.70, "early stop 0.70 ", "right"), (0.80, " 0.80 target", "left")]:
    ax.axvline(x, color=STOP if x == 0.70 else MUTED, lw=1.2, ls=(0, (3, 2)))
    ax.text(x, n - 0.35, lab, ha=ha, va="bottom", fontsize=9.5, color=STOP if x == 0.70 else INK2)

ax.set_yticks(range(n)); ax.set_yticklabels([r[0] for r in rows][::-1], color=INK, fontsize=9.5)
ax.set_xlim(0, 1); ax.set_ylim(-0.6, n - 0.2)
ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0]); ax.set_xticklabels(["0", "0.25", "0.50", "0.75", "1"])
ax.set_xlabel("Out-of-fold sensitivity (dot) with cluster-bootstrap interval (line)")

fig.text(0.04, 0.95, "No candidate reached the 0.70 needed to continue", fontsize=14, fontweight="bold", color=INK, va="top")
fig.text(0.04, 0.885, "Sample-level detection of a mismatched soup, development data (leave one physical sample out).\n"
         "Grey: best single signals. Blue: candidates. Specificity on contaminated matched samples at right.",
         fontsize=10, color=INK2, va="top")

fig.savefig(f"{OUT}/fig_phase5_candidates.svg", facecolor=SURF, metadata={"Date": None})
plt.close(fig)
print("done")
