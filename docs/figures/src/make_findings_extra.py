"""Two more findings figures, drawn from the source-numbers files.

  fig_equal_contamination : Phase 4 report Table 20 (runs with any call, of 40), i.e.
                            phase4b_stress_test_numbers.md section 5 (e1_control.csv).
  fig_false_call_kinds    : Phase 4 report Table 9 (false calls by kind at f = 0.20, seed means),
                            i.e. phase4_benchmark_numbers.md section 5b. Shares are of seed-mean totals.

Usage: python3 make_findings_extra.py <output folder>
"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Patch

OUT = sys.argv[1]
SURF = "#fcfcfb"; INK = "#0b0b0b"; INK2 = "#52514e"; MUTED = "#8a8985"; GRID = "#e4e3df"
BLUE, ORANGE, AQUA, MAGENTA, NEUTRAL = "#2a78d6", "#eb6834", "#1baf7a", "#e87ba4", "#dcdbd6"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11, "axes.edgecolor": GRID,
    "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none",
    "svg.hashsalt": "findings-extra",
})


def frame(fig):
    fig.patch.set_facecolor(SURF)
    fig.patches.append(FancyBboxPatch((0, 0), 1, 1, boxstyle="round,pad=0,rounding_size=0.02",
                                      transform=fig.transFigure, fc=SURF, ec=GRID, lw=1, zorder=-10))


def title(fig, t, s):
    fig.text(0.04, 0.95, t, fontsize=14, fontweight="bold", color=INK, va="top")
    fig.text(0.04, 0.885, s, fontsize=10.5, color=INK2, va="top")


def save(fig, name):
    fig.savefig(f"{OUT}/{name}.svg", facecolor=SURF, metadata={"Date": None})
    plt.close(fig)


# ---------- Equal contamination: runs with any false call, of 40 ----------
methods = ["No correction", "OSCA filters", "OSCA\nsubtraction", "SoupX\nautomatic", "SoupX\nmarker-guided", "DecontX", "FastCAR"]
base = [1, 1, 1, 1, 1, 0, 0]
equal = [1, 0, 3, 1, 6, 7, 0]
control = [1, 0, 2, 3, 3, 2, 0]
series = [("No added soup", base, BLUE), ("Equal contamination", equal, ORANGE), ("Same added soup in every sample (control)", control, AQUA)]

fig, ax = plt.subplots(figsize=(9, 5.2)); frame(fig)
ax.set_facecolor(SURF); ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
ax.spines["left"].set_visible(False); ax.tick_params(length=0)
fig.subplots_adjust(left=0.08, right=0.97, top=0.70, bottom=0.17)
w = 0.26
for j, (lab, vals, col) in enumerate(series):
    for i, v in enumerate(vals):
        x = i + (j - 1) * (w + 0.02)
        ax.bar(x, max(v, 0.08), width=w, color=col, edgecolor=SURF, linewidth=1)
        ax.text(x, v + 0.12, str(v), ha="center", va="bottom", fontsize=9, color=INK)
for i in (4, 5):
    ax.text(i, 8.05, "fails", ha="center", fontsize=9.5, color=ORANGE, fontweight="bold")
ax.set_xticks(range(len(methods))); ax.set_xticklabels(methods, fontsize=9.5, color=INK)
ax.set_ylim(0, 8.6); ax.set_yticks(range(0, 9, 2))
ax.set_ylabel("Runs with any false call (of 40)")
ax.legend(handles=[Patch(color=c, label=l) for l, _, c in series], loc="lower left", bbox_to_anchor=(0.0, 1.0),
          ncol=3, frameon=False, fontsize=9.5)
title(fig, "Equal amounts of soup still produced false calls for two tools",
      "Null runs: no planted differences, both groups given extra soup at 5% (c = 6). A tool fails with 3 or more extra runs\nthan with no added soup. Giving every sample the same added soup removed most of the extra calls.")
save(fig, "fig_equal_contamination")

# ---------- What the false calls are, at 20% added soup ----------
rows = [  # label, total calls, ambient (class B + Hb + other r >= 1), diluted (r < 1), wrong sign
    ("No correction", 1632, 392 + 624, 190, 24),
    ("OSCA 10% filter", 214, 0.2, 165, 0),
    ("OSCA control-gene filter", 182, 0, 150, 0),
]
fig, ax = plt.subplots(figsize=(9, 4.4)); frame(fig)
ax.set_facecolor(SURF); ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
ax.spines["left"].set_visible(False); ax.tick_params(length=0)
fig.subplots_adjust(left=0.23, right=0.86, top=0.62, bottom=0.16)
cats = [("Genes more common in the soup (r ≥ 1)", ORANGE), ("Diluted genes (r < 1)", BLUE), ("Planted, wrong direction", MAGENTA), ("True calls", NEUTRAL)]
for i, (lab, tot, amb, dil, wrong) in enumerate(rows):
    y = len(rows) - 1 - i
    parts = [amb / tot, dil / tot, wrong / tot, 1 - (amb + dil + wrong) / tot]
    left = 0
    for (cname, col), p in zip(cats, parts):
        ax.barh(y, p, left=left, height=0.56, color=col, edgecolor=SURF, linewidth=2)
        if p >= 0.08:
            ax.text(left + p / 2, y, f"{p * 100:.0f}%", ha="center", va="center", fontsize=9.5,
                    color="#ffffff" if col in (ORANGE, BLUE) else INK)
        left += p
    ax.text(1.02, y, f"{tot:,.0f} calls", va="center", fontsize=9.5, color=INK2, transform=ax.get_yaxis_transform())
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows][::-1], color=INK)
ax.set_xlim(0, 1); ax.set_xticks([0, 0.25, 0.5, 0.75, 1]); ax.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
ax.set_xlabel("Share of all genes reported as different (seed-mean totals, four cell types)")
ax.legend(handles=[Patch(color=c, label=l) for l, c in cats], loc="lower left", bbox_to_anchor=(-0.02, 1.0),
          ncol=2, frameon=False, fontsize=9.5)
title(fig, "The filters remove ambient false calls, but diluted genes stay",
      "False and true calls at 20% added soup (c = 6; Table 9 of the main report).\nr: how much more common a gene is in the added soup than in the cells.")
save(fig, "fig_false_call_kinds")
print("done")
