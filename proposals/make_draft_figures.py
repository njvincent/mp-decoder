"""Figures 1 and 2 of the Quad proposal draft (the two "(FIGURE)" markers in section 2), from the cached Autumn numbers.

    module load gcc/13.2.0 python/anaconda-2024.10 texlive/2022    # on Midway; run from the project root
    python3 proposals/make_draft_figures.py

Reads proposals/figures/fig1_autumn_numbers.json (written by make_autumn_figure.py from the drift notebook) and
writes proposals/figures/fig1_threshold.{pdf,png,svg} and fig2_storage_vs_gates.{pdf,png,svg}. Each is 3.05 in wide,
so the two fit side by side in a two-cell table between 1 in margins at 100% scale (figure text 8-8.5 pt).

Fig. 1: failure rate against the hardware error rate p in the repeated-CNOT test (hub target, either sector, k = 5,
        N = L, decoder memory Z = ceil(0.75 L)) for L = 13, 19, 27, 39; shaded: the band of the 13/19, 19/27 and
        27/39 crossings.
Fig. 2: threshold estimates (crossings of successive sizes, 68% intervals) for storage (memory, T = 2d) and the
        repeated-CNOT test, both with Z = ceil(0.75 L), on a zero-based axis; above each gate bar, its ratio to the
        storage bar.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True  # importing the sibling script must not leave a __pycache__ in proposals/
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

import make_autumn_figure as base  # noqa: E402  (style, palette, sizes; sets the Agg backend)
from make_autumn_figure import BAND, CNOT, IDLE, INK, MUTED, OUT_DIR, PAIRS, RAMP, SIZES  # noqa: E402

WIDTH, HEIGHT = 3.05, 1.95           # in; both figures share the axes' vertical extent so they align side by side
BOTTOM, TOP = 0.40, 0.24             # in, from the bottom and top edges


def setup(left, right):
    """A figure with one axes placed by margins in inches; proposal style at 8 pt."""
    base.style("proposal")
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8.5, "xtick.labelsize": 8, "ytick.labelsize": 8,
                         "xtick.major.pad": 2.5, "ytick.major.pad": 2.5, "axes.labelpad": 3})
    fig, ax = plt.subplots(figsize=(WIDTH, HEIGHT))
    fig.subplots_adjust(left=left / WIDTH, right=1 - right / WIDTH, bottom=BOTTOM / HEIGHT, top=1 - TOP / HEIGHT)
    return fig, ax


def save(fig, stem):
    for ext in ("pdf", "png", "svg"):
        fig.savefig(OUT_DIR / f"{stem}.{ext}", facecolor="white")
    plt.close(fig)
    print("wrote", OUT_DIR / stem)


def fig_threshold(a):
    """Fig. 1: failure rate against the hardware error rate for four grid sizes; the crossing band."""
    fig, ax = setup(left=0.44, right=0.36)
    band = [c["crossing_pct"] for c in a["band_crossings"]]
    ax.axvspan(min(band), max(band), color=BAND, lw=0, zorder=0)
    ax.text(0.5 * (min(band) + max(band)), 88, "threshold", ha="center", va="bottom", color=INK)
    curves = {L: a["curves"][str(L)] for L in SIZES}          # JSON keys are strings
    # 20,000 trials per point: binomial errors are below 0.4 percentage points, smaller than the dots
    ends = base.spread([100 * curves[L]["fail"][-1] for L in SIZES], gap=7.5)
    x_label = curves[SIZES[0]]["p_pct"][-1] + 0.035
    for L, y_label in zip(SIZES, ends):
        c = curves[L]
        ax.plot(c["p_pct"], 100 * np.asarray(c["fail"]), "o-", color=RAMP[L], ms=2.6, lw=1.2, zorder=3)
        ax.text(x_label, y_label, rf"{L}", ha="left", va="center", color=INK)
    ax.text(x_label + 0.024, max(ends) + 7, "grid size", ha="center", va="bottom", color=MUTED)
    ax.text(1.775, 27, r"\shortstack[l]{larger grids\\fail less}", ha="left", va="bottom", color=MUTED)
    ax.text(2.555, 31, r"\shortstack[r]{larger grids\\fail more}", ha="right", va="top", color=MUTED)
    ax.set_xlim(1.73, 2.59)
    ax.set_ylim(0, 100)
    ax.set_xticks([1.8, 2.0, 2.2, 2.4])
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_xlabel(r"hardware error rate (\%)")
    ax.set_ylabel(r"failure rate (\%)")
    save(fig, "fig1_threshold")


def fig_storage_vs_gates(b):
    """Fig. 2: storage and repeated-gate thresholds side by side for each pair of grid sizes compared."""
    fig, ax = setup(left=0.40, right=0.04)
    storage, gates = b["idle_proportional"]["crossings"], b["cnot_proportional"]["crossings"]
    x = np.arange(len(PAIRS))
    width, gap = 0.36, 0.03                                     # bar width; white gap between a pair's bars
    for rows, colour, shift in ((storage, IDLE, -1), (gates, CNOT, +1)):
        y = np.array([r["crossing_pct"] for r in rows])
        err = np.array([y - [r["lo_pct"] for r in rows], [r["hi_pct"] for r in rows] - y])
        ax.bar(x + shift * (width + gap) / 2, y, width, color=colour, lw=0, zorder=2,
               yerr=err, error_kw=dict(ecolor=INK, elinewidth=0.7, capsize=1.6, capthick=0.7, zorder=3))
    for xi, s, g in zip(x, storage, gates):
        ratio = round(100 * g["crossing_pct"] / s["crossing_pct"])
        ax.text(xi + (width + gap) / 2, g["hi_pct"] + 0.07, rf"{ratio}\%", ha="center", va="bottom", color=INK)
    amp = r"\&"
    ax.set_xticks(x, [f"{lo} {amp} {hi}" for lo, hi in PAIRS])
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.55, len(PAIRS) - 0.45)
    ax.set_ylim(0, 3.3)
    ax.set_yticks([0, 1, 2, 3])
    ax.set_xlabel("grid sizes compared")
    ax.set_ylabel(r"threshold (\%)")
    handles = [Patch(facecolor=IDLE, lw=0, label="storage only"), Patch(facecolor=CNOT, lw=0, label="repeated gates")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5 + 0.18 / WIDTH, 1.0), ncol=2, frameon=False,
               handlelength=0.9, handleheight=0.9, handletextpad=0.45, columnspacing=1.4, borderaxespad=0.15)
    save(fig, "fig2_storage_vs_gates")


def main():
    numbers = json.loads((OUT_DIR / "fig1_autumn_numbers.json").read_text())
    fig_threshold(numbers["panel_a"])
    fig_storage_vs_gates(numbers["panel_b"])


if __name__ == "__main__":
    main()
