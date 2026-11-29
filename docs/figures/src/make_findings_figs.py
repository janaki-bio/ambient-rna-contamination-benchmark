"""Findings figures for the README, drawn from tables in docs/reports/phase4_report.md.

All values are copied from the report (seed means). Sources:
  fig_false_positives : Table 22 (None and FastCAR class B excess, c = 6); corrections <= 5 and
                        filters 0 from section 4.1.
  fig_fdp             : Table 8 (observed FDP at FDR 0.05).
  fig_real_changes    : Table 7 (class C recovery by direction, c = 6); filters 0.00 at f = 0.20 (phase4_benchmark_numbers.md, section 4.4).
  fig_mismatch        : Table 19 (class B excess under composition mismatch, f = 0.10).
"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

OUT = sys.argv[1]

SURF = "#fcfcfb"; INK = "#0b0b0b"; INK2 = "#52514e"; MUTED = "#8a8985"; GRID = "#e4e3df"
NONE_C = "#52514e"; CORR = "#2a78d6"; FILT = "#eb6834"; FAST = "#1baf7a"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11, "axes.edgecolor": GRID,
    "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none",
})


def frame(fig):
    fig.patch.set_facecolor(SURF)
    fig.patches.append(FancyBboxPatch((0, 0), 1, 1, boxstyle="round,pad=0,rounding_size=0.02",
                                      transform=fig.transFigure, fc=SURF, ec=GRID, lw=1, zorder=-10))


def style(ax):
    ax.set_facecolor(SURF)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    ax.tick_params(length=0)


def title(fig, t, s):
    fig.text(0.04, 0.95, t, fontsize=14, fontweight="bold", color=INK, va="top")
    fig.text(0.04, 0.885, s, fontsize=10.5, color=INK2, va="top")


def save(fig, name):
    fig.savefig(f"{OUT}/{name}.svg", facecolor=SURF)
    fig.savefig(f"{OUT}/{name}.png", dpi=150, facecolor=SURF)
    plt.close(fig)


F = [0, 2, 5, 10, 20]

# ---------- 1. Class B false positives vs extra soup ----------
fig, ax = plt.subplots(figsize=(8, 4.6)); frame(fig); style(ax)
fig.subplots_adjust(left=0.12, right=0.70, top=0.76, bottom=0.14)
none = [0, 43.4, 155.0, 314.6, 363.8]
fast = [0, 23.4, 99.8, 211.6, 239.6]
ax.fill_between(F, 0, 5, color=CORR, alpha=0.18, lw=0)
ax.plot(F, [5] * 5, color=CORR, lw=2)
ax.plot(F, none, color=NONE_C, lw=2, marker="o", ms=7, mec=SURF, mew=2)
ax.plot(F, fast, color=FAST, lw=2, marker="o", ms=7, mec=SURF, mew=2)
ax.plot(F, [0] * 5, color=FILT, lw=2, ls=(0, (4, 3)))
ax.text(20.6, 363.8, "No correction\n(99%)", color=INK, va="center", fontsize=10.5)
ax.text(20.6, 239.6, "FastCAR", color=INK, va="center", fontsize=10.5)
ax.text(20.6, 30, "4 corrections: 5 or fewer", color=INK, va="center", fontsize=10.5)
ax.text(20.6, -12, "OSCA filters: 0", color=INK, va="center", fontsize=10.5)
ax.annotate("43 genes\n(about 1 in 8)", (2, 43.4), (0.0, 160), fontsize=10, color=INK2,
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=1))
ax.set_xticks(F); ax.set_xticklabels([f"{x}%" for x in F])
ax.set_xlim(-0.5, 20.4); ax.set_ylim(-35, 400)
ax.set_xlabel("Extra soup added to group B (f)")
ax.set_ylabel("Class B – false differences\ncaused by the added soup", fontsize=9.5)
title(fig, "Without correction, false differences pile up",
      "Class B: 351-382 pairs per split, counted above each method's own run without added soup.\nNo planted difference; common in the added soup. c = 6, mean of 5 splits.")
save(fig, "fig_false_positives")

# ---------- 2. Observed FDP vs extra soup ----------
fig, ax = plt.subplots(figsize=(8, 4.6)); frame(fig); style(ax)
fig.subplots_adjust(left=0.12, right=0.66, top=0.76, bottom=0.14)
fdp_none = [0.033, 0.140, 0.318, 0.520, 0.749]
fdp_f10 = [0.036, 0.042, 0.060, 0.121, 0.741]
fdp_fcg = [0.040, 0.055, 0.082, 0.155, 0.801]
corr = [[0.032, 0.026, 0.028, 0.024, 0.023], [0.032, 0.027, 0.030, 0.030, 0.038],
        [0.031, 0.022, 0.023, 0.030, 0.035], [0.027, 0.028, 0.030, 0.028, 0.030]]
lo = [min(c[i] for c in corr) for i in range(5)]; hi = [max(c[i] for c in corr) for i in range(5)]
ax.axhline(0.05, color=MUTED, lw=1, ls=(0, (2, 2)))
ax.text(13.5, 0.062, "5% target", color=INK2, fontsize=9.5)
ax.fill_between(F, lo, hi, color=CORR, alpha=0.45, lw=0)
ax.plot(F, [(a+b)/2 for a,b in zip(lo,hi)], color=CORR, lw=2)
ax.plot(F, fdp_none, color=NONE_C, lw=2, marker="o", ms=7, mec=SURF, mew=2)
ax.plot(F, fdp_f10, color=FILT, lw=2, marker="o", ms=7, mec=SURF, mew=2)
ax.plot(F, fdp_fcg, color=FILT, lw=2, ls=(0, (4, 3)), marker="o", ms=7, mec=SURF, mew=2)
ax.text(20.6, 0.82, "OSCA control-gene filter (80%)", color=INK, va="center", fontsize=10.5)
ax.text(20.6, 0.75, "No correction (75%)", color=INK, va="center", fontsize=10.5)
ax.text(20.6, 0.68, "OSCA 10% filter (74%)", color=INK, va="center", fontsize=10.5)
ax.text(20.6, 0.03, "4 corrections\n(range, 2-4%)", color=INK, va="center", fontsize=10.5)
ax.set_xticks(F); ax.set_xticklabels([f"{x}%" for x in F])
ax.set_xlim(-0.5, 20.4); ax.set_ylim(0, 0.85)
ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8]); ax.set_yticklabels(["0%", "20%", "40%", "60%", "80%"])
ax.set_xlabel("Extra soup added to group B (f)")
ax.set_ylabel("Share of reported genes\nthat are false")
title(fig, "Corrections keep false results on target; filters do not at 20%",
      "Share of all reported genes that were false (observed FDP, target 5%).\nc = 6, mean of 5 seeds.")
save(fig, "fig_fdp")

# ---------- 3. Real changes in soup-like genes, by direction, f = 20% ----------
fig, ax = plt.subplots(figsize=(8, 5.2)); frame(fig); style(ax)
ax.grid(axis="y", visible=False); ax.grid(axis="x", color=GRID, lw=0.8)
fig.subplots_adjust(left=0.25, right=0.95, top=0.70, bottom=0.12)
methods = ["No correction", "SoupX automatic", "OSCA subtraction", "SoupX marker-guided", "DecontX", "OSCA filters (both)"]
up = [1.00, 0.70, 0.49, 0.48, 0.59, None]
down = [0.00, 0.46, 0.43, 0.39, 0.32, None]
UPC, DNC = "#2a78d6", "#9ec5f4"
h = 0.36
for i, (m, u, d) in enumerate(zip(methods, up, down)):
    y = len(methods) - 1 - i
    if u is None:
        ax.text(0.01, y, "0.00 for both (genes removed)", va="center", color=INK2, fontsize=10)
        continue
    ax.barh(y + h / 2 + 0.01, u, height=h, color=UPC)
    ax.barh(y - h / 2 - 0.01, d, height=h, color=DNC)
    ax.text(u + 0.01, y + h / 2, f"{u:.2f}", va="center", fontsize=9.5, color=INK)
    ax.text(d + 0.01, y - h / 2, f"{d:.2f}", va="center", fontsize=9.5, color=INK)
ax.set_yticks(range(len(methods))); ax.set_yticklabels(methods[::-1], color=INK)
ax.set_xlim(0, 1.08); ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0]); ax.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
ax.set_xlabel("Planted differences still found")
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=UPC, label="Made higher in group B"), Patch(color=DNC, label="Made lower in group B")],
          loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, frameon=False, fontsize=10)
ax.set_ylim(-0.6, len(methods) - 0.4)
title(fig, "Soup hides genes made lower in group B",
      "Soup-rich genes with a planted difference (class C), 20% added soup.\nc = 6, mean of 5 splits.")
save(fig, "fig_real_changes")

# ---------- 4. Composition mismatch: small multiples ----------
fig, axes = plt.subplots(1, 6, figsize=(10, 5.2), sharey=True); frame(fig)
fig.subplots_adjust(left=0.10, right=0.98, top=0.68, bottom=0.24, wspace=0.18)
W = ["0%", "25%", "75%", "100%"]
data = [("No\ncorrection", [205.0, 285.0, 265.6, 195.0], NONE_C),
        ("SoupX\nautomatic", [182.2, 13.4, 117.0, 187.6], CORR),
        ("SoupX\nmarker-guided", [159.8, 35.6, 1.2, None], CORR),
        ("DecontX", [167.8, 19.2, 4.4, 45.4], CORR),
        ("OSCA\nsubtraction", [164.6, 43.8, 1.0, 1.6], CORR),
        ("OSCA\nfilters", [0, 0, 0, 1], FILT)]
for ax, (name, vals, col) in zip(axes, data):
    style(ax)
    for j, v in enumerate(vals):
        if v is None:
            ax.text(j, 10, "did not\ncomplete", ha="center", fontsize=7.5, color=INK2)
            continue
        ax.bar(j, max(v, 1.5), width=0.72, color=col)
    ax.set_xticks(range(4)); ax.set_xticklabels(W, fontsize=8.5)
    ax.set_title(name, fontsize=10, color=INK)
    ax.axhline(5, color=MUTED, lw=1, ls=(0, (2, 2)))
    if col == FILT:
        ax.text(1.5, 20, "0-2 at every level", ha="center", fontsize=8.5, color=INK2)
axes[0].set_ylabel("Class B – false differences\ncaused by the added soup", fontsize=9)
axes[0].set_ylim(0, 300)
fig.text(0.525, 0.09, "Red-blood-cell share of the soup that reached the cells (the soup in empty droplets was always 50% red-blood-cell RNA)",
         ha="center", color=INK2, fontsize=10)
fig.text(0.525, 0.04, "0% = cells got none of the red-cell RNA;  100% = cells got only red-cell RNA.  The amount of soup is fixed at 10%; only its make-up changes.",
         ha="center", color=INK2, fontsize=9.5)
title(fig, "When the soup in cells differs from the soup in empty droplets, corrections can fail",
      "Class B – false differences caused by the added soup. 10% added soup, c = 6, mean of 5 splits.\nDashed line: 5 genes. A 50% share would be matching soup (the main benchmark).")
save(fig, "fig_mismatch")
print("done")
