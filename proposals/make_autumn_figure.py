"""Figure 1 of the Quad proposal (Autumn results), from the drift notebook's own analysis cells.

    module load gcc/13.2.0 python/anaconda-2024.10 texlive/2022    # on Midway; run from the project root
    python3 proposals/make_autumn_figure.py [--style proposal|slides|both]

(a) Repeated-CNOT (hub) circuit, k = 5, N = L, decoder memory Z = max(ceil(log_1.5 L), ceil(0.75 L)):
    the hub target's failure probability (either sector) against p for L = 13, 19, 27, 39, with the band
    spanned by the 13/19, 19/27 and 27/39 crossings.
(b) Crossings of successive sizes (the notebook's large_crossing: saturation cut and resampled 68% intervals):
    memory (T = 2d) at the default depth and at a = 0.75, and the hub target at a = 0.75.

Every number comes from notebooks/cnot_primitive_xz_hub_drift_analysis.ipynb, executed here unchanged (its
plots are drawn off-screen and discarded; IPython is stubbed, since only its display() is used). Writes
proposals/figures/fig1_autumn[_slides_style].{pdf,png,svg} and proposals/figures/fig1_autumn_numbers.json.

Styles: "proposal" sets the text in TeX Gyre Heros (a Helvetica clone, close to the template's Aptos/Calibri)
with plain-language labels at the final print size (6.5 in wide); "slides" keeps the same content in the
Computer Modern, boxed style of slides/make_drift_figures.py.
"""
from __future__ import annotations

import argparse
import contextlib
import io
import json
import os
import sys
import types
from pathlib import Path

sys.dont_write_bytecode = True  # the notebook imports analysis_utils; leave its tracked __pycache__ alone

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

PROJECT_DIR = Path(__file__).resolve().parents[1]
OUT_DIR = PROJECT_DIR / "proposals" / "figures"
NOTEBOOK = PROJECT_DIR / "notebooks" / "cnot_primitive_xz_hub_drift_analysis.ipynb"

SIZES = (13, 19, 27, 39)                                   # panel (a)
PAIRS = ((7, 13), (13, 19), (19, 27), (27, 39))            # panel (b)
A_WINDOW = (1.76, 2.56)                                    # panel (a) p range (%)

# Colours (validated with the dataviz skill's validator, light mode): categorical slots 1-2 for the two
# systems; the ordinal blue ramp (steps 250, 400, 550, 700) for the code sizes of the CNOT circuit.
INK, MUTED, FAINT, BAND = "#191919", "#666666", "#c2c2c2", "#ececec"
CNOT, IDLE = "#257de0", "#f47230"
RAMP = dict(zip(SIZES, ("#84b9f3", "#338ced", "#1b64be", "#0e3d7e")))


# ---------------------------------------------------------------------------------------------
# Notebook
# ---------------------------------------------------------------------------------------------
def stub_ipython():
    """The notebook imports IPython.display only for display(Markdown(...)); a stub avoids IPython itself
    (whose sqlite3 import is broken in Midway's anaconda-2024.10)."""
    display = types.ModuleType("IPython.display")
    display.display = lambda *args, **kwargs: None
    display.Markdown = lambda *args, **kwargs: None
    ipython = types.ModuleType("IPython")
    ipython.display = display
    ipython.get_ipython = lambda: None
    ipython.version_info = (8, 99, 0)    # matplotlib skips its IPython GUI hook for >= 8.24
    sys.modules["IPython"], sys.modules["IPython.display"] = ipython, display


def run_notebook(path):
    """Execute every code cell of the notebook in one namespace (magics skipped) and return it."""
    stub_ipython()
    show = plt.show
    plt.show = lambda *args, **kwargs: plt.close("all")
    namespace = {"__name__": "notebook"}
    try:
        for index, cell in enumerate(json.loads(path.read_text())["cells"]):
            if cell["cell_type"] != "code":
                continue
            source = "".join(line for line in cell["source"] if not line.lstrip().startswith("%"))
            with contextlib.redirect_stdout(io.StringIO()):
                exec(compile(source, f"{path.name}[{index}]", "exec"), namespace)
    finally:
        plt.show = show
        plt.close("all")
    return namespace


def extract(d):
    """The plotted numbers, in percent where they are error rates."""
    scan = d["p2q_linear_scans"][0.75]
    rate = scan.rate("target")
    p = 100 * np.asarray(scan.p_values)
    keep = (p >= A_WINDOW[0] - 1e-9) & (p <= A_WINDOW[1] + 1e-9)
    curves = {}
    for L in SIZES:
        i = list(scan.L_values).index(L)
        ok = keep & np.isfinite(rate.values[i])
        curves[L] = {"p_pct": p[ok].round(4).tolist(), "fail": rate.values[i][ok].tolist(),
                     "err": rate.errors[i][ok].tolist(), "trials": scan.trials[i][ok].astype(int).tolist()}

    def crossings(table, rule, pairs):
        out = []
        for pair in pairs:
            c, lo, hi, (p_min, p_max) = table["target", rule, pair]
            assert np.isfinite(c), (rule, pair, c)
            out.append({"pair": f"{pair[0]}/{pair[1]}", "crossing_pct": 100 * c,
                        "lo_pct": 100 * max(lo, p_min), "hi_pct": 100 * min(hi, p_max)})
        return out

    mem, hub = d["p2q_memory_cross"], d["p2q_rule_cross"]
    depth_of, linear_depth_of = d["depth_of"], d["linear_depth_of"]
    return {
        "panel_a": {"system": "hub target (either sector), k = 5, N = L", "memory_rule": "a = 0.75",
                    "Z": {L: linear_depth_of(L, 0.75) for L in SIZES}, "curves": curves,
                    "band_crossings": crossings(hub, "a = 0.75", PAIRS[1:])},
        "panel_b": {
            "idle_proportional": {"system": "memory, T = 2d", "rule": "a = 0.75",
                                  "Z": {L: linear_depth_of(L, 0.75) for L in (7, *SIZES)},
                                  "crossings": crossings(mem, "a = 0.75", PAIRS)},
            "idle_logarithmic": {"system": "memory, T = 2d", "rule": "default depth",
                                 "Z": {L: depth_of(L, 1) for L in (7, *SIZES)},
                                 "crossings": crossings(mem, "default depth", PAIRS)},
            "cnot_proportional": {"system": "hub target, k = 5, N = L", "rule": "a = 0.75",
                                  "Z": {L: linear_depth_of(L, 0.75) for L in (7, *SIZES)},
                                  "crossings": crossings(hub, "a = 0.75", PAIRS)},
        },
    }


# ---------------------------------------------------------------------------------------------
# Style
# ---------------------------------------------------------------------------------------------
def style(kind):
    plt.rcParams.update(matplotlib.rcParamsDefault)
    common = {
        "text.usetex": True,
        "font.size": 8.5,
        "axes.labelsize": 9,
        "axes.titlesize": 9,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.linewidth": 0.8,
        "axes.edgecolor": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "lines.linewidth": 1.4,
        "errorbar.capsize": 1.8,
        "savefig.dpi": 600,
        "pdf.fonttype": 42,
        "svg.fonttype": "path",
    }
    if kind == "proposal":
        plt.rcParams.update({
            **common,
            "text.latex.preamble": r"\usepackage{amsmath}\usepackage[T1]{fontenc}\usepackage{tgheros}"
                                   r"\renewcommand{\familydefault}{\sfdefault}\usepackage{sansmath}\sansmath",
            "font.family": "sans-serif",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.major.size": 3,
            "ytick.major.size": 3,
        })
    else:
        plt.rcParams.update({
            **common,
            "text.latex.preamble": r"\usepackage{amsmath}",
            "font.family": "serif",
            "font.serif": ["Computer Modern Roman"],
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
            "xtick.major.size": 3.5,
            "ytick.major.size": 3.5,
        })


# ---------------------------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------------------------
def spread(values, gap):
    """Label positions: the values, pushed apart symmetrically until neighbours are at least `gap` apart."""
    order = np.argsort(values)
    pos = np.asarray(values, float)[order].copy()
    for _ in range(200):
        moved = False
        for i in range(1, len(pos)):
            short = gap - (pos[i] - pos[i - 1])
            if short > 1e-9:
                pos[i - 1] -= short / 2
                pos[i] += short / 2
                moved = True
        if not moved:
            break
    out = np.empty_like(pos)
    out[order] = pos
    return out


def panel_a(ax, a, kind):
    """Failure probability against the hardware error rate for four code sizes; the crossing band."""
    band = [c["crossing_pct"] for c in a["band_crossings"]]
    ax.axvspan(min(band), max(band), color=BAND, lw=0, zorder=0)
    ax.text(0.5 * (min(band) + max(band)), 0.83, "threshold", ha="center", va="bottom", color=INK, fontsize=8)
    curves = {L: a["curves"][str(L)] for L in SIZES}          # JSON keys
    ends = spread([curves[L]["fail"][-1] for L in SIZES], gap=0.068)
    x_label = curves[SIZES[0]]["p_pct"][-1] + 0.03
    for L, y_label in zip(SIZES, ends):
        c = curves[L]
        ax.errorbar(c["p_pct"], c["fail"], yerr=c["err"], fmt="o-", color=RAMP[L], mfc=RAMP[L], mec=RAMP[L],
                    ms=3.0, lw=1.3, elinewidth=0.8, capsize=0, zorder=3)
        ax.text(x_label, y_label, rf"{L}", ha="left", va="center", fontsize=8, color=INK)
    ax.text(x_label, max(ends) + 0.075, "size", ha="left", va="center", fontsize=8, color=MUTED)
    ax.text(1.785, 0.235, r"\shortstack[l]{larger codes\\fail less}", ha="left", va="bottom", fontsize=8,
            color=MUTED)
    ax.text(2.555, 0.30, r"\shortstack[r]{larger codes\\fail more}", ha="right", va="top", fontsize=8, color=MUTED)
    # open frame: the size labels sit past the last point; boxed frame: keep them inside the box
    ax.set_xlim(A_WINDOW[0] - 0.03, A_WINDOW[1] + (0.03 if kind == "proposal" else 0.15))
    ax.set_ylim(0, 0.9 if kind == "proposal" else 0.97)          # boxed: clear the top ticks
    ax.set_xticks([1.8, 2.0, 2.2, 2.4])
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8])
    ax.set_xlabel(r"hardware error rate (\%)")
    ax.set_ylabel("failure probability")
    ax.set_title("repeated-CNOT circuit", pad=4)


def panel_b(ax, b, kind):
    """Crossings of successive sizes for the idle qubit (two memory rules) and the CNOT circuit."""
    x = [np.sqrt(a * c) for a, c in PAIRS]
    ax.set_xscale("log")
    amp = r"\&"
    ax.set_xticks(x, [f"{a} {amp} {c}" for a, c in PAIRS])
    ax.minorticks_off()
    ax.set_xlim(x[0] / 1.17, x[-1] * 1.17)
    specs = {  # key: (colour, marker, filled, linestyle)
        "idle_proportional": (IDLE, "o", True, "-"),
        "idle_logarithmic": (IDLE, "o", False, "--"),
        "cnot_proportional": (CNOT, "s", True, "-"),
    }
    for key, (colour, marker, filled, ls) in specs.items():
        rows = b[key]["crossings"]
        y = np.array([r["crossing_pct"] for r in rows])
        err = np.array([[r["crossing_pct"] - r["lo_pct"] for r in rows], [r["hi_pct"] - r["crossing_pct"] for r in rows]])
        ax.errorbar(x, y, yerr=err, fmt=marker, ls=ls, color=colour, mfc=colour if filled else "white", mec=colour,
                    mew=1.1, ms=4.2, lw=1.4, elinewidth=0.8, zorder=3 if filled else 2)
    label = lambda first, second, align="l": rf"\shortstack[{align}]{{{first}\\{second}}}"
    ax.text(x[1] * 1.04, 3.0, label("idle qubit,", "proportional memory"), ha="left", va="bottom", fontsize=8,
            color=INK)
    ax.text(x[2] / 1.05, 2.50, label("idle qubit,", "logarithmic memory", "r"), ha="right", va="top", fontsize=8,
            color=INK)
    ax.text(x[0], 2.09, label("repeated-CNOT circuit,", "proportional memory"), ha="left", va="top", fontsize=8,
            color=INK)
    ax.set_ylim(1.75, 3.25)
    ax.set_yticks([1.8, 2.2, 2.6, 3.0])
    ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.1f"))
    ax.set_xlabel("code sizes compared")
    ax.set_ylabel(r"threshold estimate (\%)")
    ax.set_title("threshold as codes grow", pad=4)


def make_figure(numbers, kind):
    style(kind)
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.45))
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.19, top=0.88, wspace=0.30)
    panel_a(axes[0], numbers["panel_a"], kind)
    panel_b(axes[1], numbers["panel_b"], kind)
    for ax, letter in zip(axes, "ab"):
        ax.text(-0.19, 1.035, rf"\textbf{{({letter})}}", transform=ax.transAxes, ha="left", va="bottom", fontsize=9.5)
    stem = "fig1_autumn" if kind == "proposal" else "fig1_autumn_slides_style"
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png", "svg"):
        fig.savefig(OUT_DIR / f"{stem}.{ext}", facecolor="white")
    plt.close(fig)
    return stem


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--style", choices=("proposal", "slides", "both"), default="both")
    parser.add_argument("--cached", action="store_true", help="redraw from fig1_autumn_numbers.json without the notebook")
    args = parser.parse_args()
    os.chdir(PROJECT_DIR)
    cache = OUT_DIR / "fig1_autumn_numbers.json"
    if args.cached:
        numbers = json.loads(cache.read_text())
    else:
        OUT_DIR.mkdir(parents=True, exist_ok=True)
        cache.write_text(json.dumps(extract(run_notebook(NOTEBOOK)), indent=1, default=float))
        numbers = json.loads(cache.read_text())                # plot from exactly what was saved
    for kind in (("proposal", "slides") if args.style == "both" else (args.style,)):
        print("wrote", OUT_DIR / make_figure(numbers, kind))


if __name__ == "__main__":
    main()
