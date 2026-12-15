"""Figures for slides/xz_hub_drift_update.pptx (work since the 2026-11-17 meeting), typeset with LaTeX
(Computer Modern) in the style of slides/make_xz_hub_figures.py.

    /opt/anaconda3/bin/python3 slides/make_drift_figures.py      # run from projects/mp-decoder

Every number comes from the notebooks' own analysis cells, executed here unchanged (their plots are
drawn off-screen and discarded), so the figures match the notebooks:
    notebooks/cnot_primitive_xz_hub_analysis.ipynb        full scans, current and previous convention
    notebooks/cnot_primitive_xz_hub_drift_analysis.ipynb  larger sizes, buffer depth, linear depth,
                                                          cleanup time, memory
Writes slides/figures/drift_*.pdf / .png and slides/figures/drift_numbers.json (the values quoted on
the slides). Needs scipy and a LaTeX installation (text.usetex).
"""
from __future__ import annotations

import contextlib
import io
import json
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

PROJECT_DIR = Path(__file__).resolve().parents[1]
OUT_DIR = PROJECT_DIR / "slides" / "figures"
NOTEBOOKS = PROJECT_DIR / "notebooks"


# ---------------------------------------------------------------------------------------------
# Run the notebooks' analysis cells
# ---------------------------------------------------------------------------------------------
def run_notebook(name, markers=None):
    """Execute the code cells of notebooks/<name> in one namespace and return it. With `markers`, only
    the cells containing one of these strings run, in notebook order."""
    import IPython.display

    IPython.display.display = lambda *args, **kwargs: None      # tables are not needed here
    show = plt.show
    plt.show = lambda *args, **kwargs: plt.close("all")
    cells = json.loads((NOTEBOOKS / name).read_text())["cells"]
    namespace, found = {"__name__": "notebook"}, set()
    try:
        for index, cell in enumerate(cells):
            source = "".join(line for line in cell["source"] if not line.lstrip().startswith("%"))
            if cell["cell_type"] != "code":
                continue
            hits = [m for m in markers if m in source] if markers else [None]
            if not hits:
                continue
            found.update(hits)
            with contextlib.redirect_stdout(io.StringIO()):
                exec(compile(source, f"{name}[{index}]", "exec"), namespace)
    finally:
        plt.show = show
        plt.close("all")
    missing = set(markers or []) - found
    assert not missing, f"{name}: no cell contains {missing}"
    return namespace


MAIN_CELLS = [
    'DATA_DIR = PROJECT_DIR / "results/cnot_primitive_xz/hub"',   # setup
    "p2q_gaps = [0, 1, 2, 5, 10]",                                  # initial scans (gaps)
    "P2Q_FULL_PATTERNS = {",                                         # full scan, current convention
    "p2q_pairs = list(zip(",                                         # thresholds, current convention
    "full_gaps = [0, 1, 2, 5, 10]",                                  # full scan, previous convention
    "fit_L_values = [5, 7, 9, 13, 19]",                              # thresholds, previous convention
]


# ---------------------------------------------------------------------------------------------
# Style (as slides/make_xz_hub_figures.py)
# ---------------------------------------------------------------------------------------------
INK, MUTED, FAINT = "#0b0b0b", "#52514e", "#a9a8a0"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"           # deck theme accents 1-3
RAMP5 = ["#84b9f3", "#519ced", "#257de0", "#1b64be", "#0e3d7e"]  # ordinal blue, light end >= 2:1
RULES = {  # buffer-depth rule: (label, colour, marker); the same colours on every slide
    "default depth": (r"default ($c = 1$)", INK, "o"),
    "c = 2": (r"$c = 2$", ORANGE, "s"),
    "a = 0.5": (r"$a = 0.5$", BLUE, "D"),
    "a = 0.75": (r"$a = 0.75$", AQUA, "^"),
}
TWO_PANEL = (8.1, 4.95)                                            # slide size of the two-panel figures
TWO_PANEL_ADJUST = dict(left=0.105, right=0.985, bottom=0.155, top=0.91, wspace=0.07)


def style():
    plt.rcParams.update(matplotlib.rcParamsDefault)
    plt.rcParams.update({
        "text.usetex": True,
        "text.latex.preamble": r"\usepackage{amsmath}",
        "font.family": "serif",
        "font.serif": ["Computer Modern Roman"],
        "font.size": 16,
        "axes.labelsize": 17,
        "axes.titlesize": 16,
        "xtick.labelsize": 15,
        "ytick.labelsize": 15,
        "legend.fontsize": 13,
        "axes.linewidth": 1.0,
        "axes.edgecolor": INK,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.size": 6,
        "ytick.major.size": 6,
        "xtick.minor.size": 3,
        "ytick.minor.size": 3,
        "xtick.major.width": 1.0,
        "ytick.major.width": 1.0,
        "lines.linewidth": 1.5,
        "lines.markersize": 7.5,
        "errorbar.capsize": 2.5,
        "savefig.dpi": 400,
        "pdf.fonttype": 42,
    })


def save(fig, stem):
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"drift_{stem}.{ext}", transparent=False, facecolor="white")
    plt.close(fig)


PAIR_XLABEL = r"size pair $L_1/L_2$ (at $\sqrt{L_1 L_2}$, log scale)"


def pair_axis(ax, pairs, label=True):
    ticks = [np.sqrt(a * b) for a, b in pairs]
    ax.set_xscale("log")
    ax.set_xticks(ticks, [rf"${a}/{b}$" for a, b in pairs])
    ax.minorticks_off()
    ax.tick_params(axis="x", which="both", top=True)
    ax.set_xlim(ticks[0] / 1.18, ticks[-1] * 1.18)
    if label:
        ax.set_xlabel(PAIR_XLABEL)
    return ticks


def plot_crossings(ax, found, x, color, marker, label, filled=True, ls="-", scale=1.0, ref=None,
                   shift=1.0, arrows=True, zorder=3, arrow_len=0.055):
    """found[k] = (crossing, lo, hi, (p_min, p_max)) as the notebooks' large_crossing returns it.
    Finite crossings with their 68% intervals; off-grid ones as a bar at the grid edge and an arrow
    (`arrow_len` in data units). `ref`: divide by this crossing (relative plot); `scale` = 100 gives percent."""
    div = 1.0 if ref is None else ref
    xs, ys, lo_err, hi_err, edges = [], [], [], [], []
    for xk, (c, lo, hi, (p_min, p_max)) in zip(x, found):
        c = np.nan if c is None else c
        if np.isfinite(c):
            xs.append(xk)
            ys.append(scale * c / div)
            lo_err.append(scale * (c - max(lo, p_min)) / div)
            hi_err.append(scale * (min(hi, p_max) - c) / div)
        elif not np.isnan(c) and arrows:
            edges.append((xk * shift, scale * (p_min if c < 0 else p_max) / div, -1 if c < 0 else 1))
    face = color if filled else "white"
    ax.errorbar(xs, ys, yerr=[lo_err, hi_err], fmt=marker, ls=ls, color=color, mfc=face, mec=color,
                mew=1.4, ecolor=color, elinewidth=1.0, label=label, zorder=zorder)
    for xe, ye, sign in edges:
        ax.plot([xe], [ye], marker="_", ms=13, mew=2.0, color=color, zorder=zorder)
        ax.annotate("", xy=(xe, ye + sign * arrow_len), xytext=(xe, ye),
                    arrowprops=dict(arrowstyle="-|>", color=color, lw=1.3, mutation_scale=12), zorder=zorder)
    return edges


# ---------------------------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------------------------
def fig_threshold_vs_k(m, numbers):
    """Target X and Z thresholds vs gap k, current convention, fits over L = 13, 19 (N = L)."""
    gaps = m["p2q_gaps"]
    fig, ax = plt.subplots(figsize=(5.98, 4.25))
    fig.subplots_adjust(left=0.135, right=0.97, bottom=0.165, top=0.965)
    out = {}
    for rate, marker, label in (("target_z", "s", r"$Z$ sector"), ("target_x", "o", r"$X$ sector"),
                                ("target", "D", r"either sector")):
        fits = [m["p2q_fits"][gap, "N = L", rate, "L = 13, 19"] for gap in gaps]
        pc, err = [100 * f.pc for f in fits], [100 * f.pc_error for f in fits]
        out[rate] = {"pc": pc, "err": err}
        if rate == "target":
            continue
        ax.errorbar(gaps, pc, yerr=err, fmt="none", ecolor=INK, elinewidth=1.0, zorder=2)
        ax.plot(gaps, pc, marker + "-", color=INK, mfc=INK, mec=INK, ms=8, lw=1.5, zorder=3, label=label)
    numbers["threshold_vs_k"] = {"k": gaps, "fit_L": [13, 19], "N": "L", **out}
    ax.set_xlim(-0.5, 10.5)
    ax.set_ylim(1.0, 2.7)
    ax.set_xticks(range(0, 11))
    ax.set_yticks(np.arange(1.0, 2.61, 0.2))
    ax.set_yticks(np.arange(1.1, 2.71, 0.2), minor=True)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.1f"))
    ax.set_xlabel(r"gap $k$ (ordinary rounds between gates)")
    ax.set_ylabel(r"target threshold $p_c$ (\%)")
    ax.legend(loc="lower right", frameon=False, handlelength=2.2, borderaxespad=0.6,
              title=r"fit over $L = 13, 19$", title_fontsize=13)
    save(fig, "threshold_vs_k")


def fig_convention(m, numbers):
    """Target X crossings relative to their 5/7 crossing, previous vs current convention, per gap (N = L)."""
    rate = "target_x"
    pairs = [(5, 7), (7, 13), (13, 19)]
    gaps = m["p2q_gaps"]
    fig, axes = plt.subplots(1, 2, figsize=TWO_PANEL, sharey=True)
    fig.subplots_adjust(**TWO_PANEL_ADJUST)
    out = {}
    for ax, (key, scans, title) in zip(axes, (
            ("previous", m["full_scans"], r"previous: $p_1 = p,\ p_2 = 10p,\ q = p$"),
            ("current", m["p2q_full_scans"], r"current: $p_2 = p,\ p_1 = 0.1p,\ q = p$"))):
        x = pair_axis(ax, pairs, label=False)
        ax.axhline(1.0, color=FAINT, lw=0.9, zorder=1)
        out[key] = {}
        for gap, color, marker in zip(gaps, RAMP5, "osD^v"):
            scan = scans[gap, "N = L"]
            cross = m["crossings"](scan, rate, pairs)
            ci = [m["bootstrap_crossing"](scan, rate, a, b) for a, b in pairs]
            ref = cross[5, 7]
            found = [(cross[pair], lo, hi, (scan.p_values[0], scan.p_values[-1])) for pair, (lo, hi) in zip(pairs, ci)]
            assert all(cross[pair] is not None for pair in pairs), (key, gap, cross)
            plot_crossings(ax, found, x, color, marker, rf"$k = {gap}$", ref=ref)
            out[key][gap] = {f"{a}/{b}": [round(100 * v, 4) for v in (cross[a, b], lo, hi)]
                             for (a, b), (lo, hi) in zip(pairs, ci)}
        ax.set_title(title, fontsize=14, pad=7)
    axes[0].set_ylabel(r"crossing / its $5/7$ crossing")
    fig.supxlabel(PAIR_XLABEL, fontsize=17, y=0.012)
    axes[0].legend(loc="upper left", frameon=False, handlelength=1.6, borderaxespad=0.4, labelspacing=0.35)
    axes[0].set_ylim(0.66, 1.33)
    axes[0].set_yticks(np.arange(0.7, 1.31, 0.1))
    axes[0].yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.1f"))
    numbers["convention"] = {"rate": rate, **out}
    save(fig, "convention")


def fig_large_L(d, numbers):
    """Crossings at k = 5, N = L up to 27/39 (default depth), with the drift predicted from L <= 19."""
    pairs = d["p2q_large_pairs"]
    cross = d["p2q_large_cross"]
    fig, ax = plt.subplots(figsize=(7.45, 4.95))
    fig.subplots_adjust(left=0.115, right=0.975, bottom=0.155, top=0.97)
    x = pair_axis(ax, pairs)
    plot_crossings(ax, [cross["target_x", pair] for pair in pairs], x, INK, "o", r"target $X$ sector", scale=100)
    ax.set_ylim(1.62, 2.42)
    ax.set_yticks(np.arange(1.7, 2.41, 0.1))
    ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.1f"))
    ax.set_ylabel(r"target $X$ crossing $p$ (\%)")
    ax.text(x[-1] / 1.075, 1.705, r"$< 1.76\%$", ha="right", va="center", fontsize=13, color=MUTED)
    keep = {}
    for name in ("target", "target_x", "target_z", "control"):
        keep[name] = {f"{a}/{b}": [100 * v if np.isfinite(v) else (None if np.isnan(v) else float(np.sign(v)))
                                   for v in cross[name, (a, b)][:3]] for a, b in pairs}
    pred = {f"{a}/{b}": [100 * float(v) for v in d["predicted"]("target", d["p2q_leff"][a, b])] for a, b in pairs}
    numbers["large_L"] = {"crossings_pct": keep, "target_prediction_power_linear_pct": pred}
    save(fig, "large_L")


def fig_depth_best(d, numbers):
    """Target error rate over its lowest value at that size, against the buffer depth Z / L (k = 5, N = L)."""
    sizes = d["p2q_depth_L_values"]
    colours = dict(zip(sizes, ["#cfcec9", "#a9a8a0", "#7c7b76"] + RAMP5[1:]))
    markers = dict(zip(sizes, "ooosD^v"))
    fig, axes = plt.subplots(1, 2, figsize=TWO_PANEL, sharey=True)
    fig.subplots_adjust(**{**TWO_PANEL_ADJUST, "bottom": 0.14})
    best = {}
    for ax, p in zip(axes, (0.0176, 0.0196)):
        best[f"{100 * p:.2f}"] = {}
        for L in sizes:
            Zs = d["p2q_run_depths"][L]
            rates = np.array([d["target_rate"](L, Z, p) for Z in Zs])
            low = rates[:, 0].min()
            ax.errorbar(np.array(Zs) / L, rates[:, 0] / low, yerr=rates[:, 1] / low, fmt=markers[L] + "-",
                        color=colours[L], mfc=colours[L], mec=colours[L], ms=6.5, lw=1.4, elinewidth=1.0,
                        label=rf"$L = {L}$", zorder=3 if L >= 13 else 2)
            best[f"{100 * p:.2f}"][L] = int(Zs[int(np.argmin(rates[:, 0]))])
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(0.22, 2.7)
        ax.set_xticks([0.25, 0.5, 1, 2], [r"$0.25$", r"$0.5$", r"$1$", r"$2$"])
        ax.xaxis.set_minor_locator(plt.NullLocator())
        ax.set_yticks([1, 1.5, 2, 3, 4], [r"$1$", r"$1.5$", r"$2$", r"$3$", r"$4$"])
        ax.yaxis.set_minor_locator(plt.NullLocator())
        ax.axvline(0.5, color=FAINT, lw=0.9, ls=":", zorder=1)
        ax.set_title(rf"$p = {100 * p:.2f}\%$", fontsize=15, pad=6)
        ax.set_xlabel(r"buffer depth $Z/L$")
    axes[0].set_ylim(0.9, 4.6)
    axes[0].annotate(r"default depth", xy=(10 / 39 * 1.07, 4.2), xytext=(0.42, 3.1), fontsize=13, color=MUTED,
                     arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.0, mutation_scale=10))
    axes[0].set_ylabel(r"target error rate / lowest at that $L$")
    handles, labels = axes[1].get_legend_handles_labels()
    axes[1].legend(handles[::-1], labels[::-1], loc="upper right", frameon=False, handlelength=1.8,
                   borderaxespad=0.4, labelspacing=0.3, fontsize=12.5)
    numbers["depth_best_Z"] = best
    numbers["depths_run"] = {L: list(map(int, d["p2q_run_depths"][L])) for L in sizes}
    save(fig, "depth_best")


def fig_depth_rules(d, numbers):
    """Target and target-X crossings by depth rule (k = 5, N = L)."""
    pairs = d["p2q_depth_pairs"]
    cross = d["p2q_rule_cross"]
    fig, axes = plt.subplots(1, 2, figsize=TWO_PANEL, sharey=True)
    fig.subplots_adjust(**TWO_PANEL_ADJUST)
    out = {}
    for ax, (name, title) in zip(axes, (("target", r"target (either sector)"), ("target_x", r"target $X$ sector"))):
        x = pair_axis(ax, pairs, label=False)
        for n, (rule, (label, colour, marker)) in enumerate(RULES.items()):
            plot_crossings(ax, [cross[name, rule, pair] for pair in pairs], x, colour, marker, label,
                           scale=100, shift=0.955 + 0.03 * n, zorder=3 + n)
            out.setdefault(name, {})[rule] = [round(100 * cross[name, rule, pair][0], 3)
                                              if np.isfinite(cross[name, rule, pair][0]) else None for pair in pairs]
        ax.set_title(title, fontsize=15, pad=6)
    axes[0].set_ylim(1.66, 2.53)
    axes[0].set_yticks(np.arange(1.7, 2.51, 0.1))
    axes[0].yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.1f"))
    axes[0].set_ylabel(r"crossing $p$ (\%)")
    fig.supxlabel(PAIR_XLABEL, fontsize=17, y=0.012)
    axes[1].legend(loc="upper right", frameon=False, handlelength=1.4, borderaxespad=0.4, labelspacing=0.35)
    numbers["depth_rules_pct"] = {"pairs": [f"{a}/{b}" for a, b in pairs], **out}
    save(fig, "depth_rules")


def fig_memory(d, numbers):
    """Memory (no CNOT, T = 2d) against the hub (k = 5, N = L): crossings relative to 7/13, by depth rule."""
    pairs = d["p2q_depth_pairs"]
    ref = pairs.index((7, 13))
    fig, ax = plt.subplots(figsize=(7.45, 4.95))
    fig.subplots_adjust(left=0.115, right=0.975, bottom=0.155, top=0.97)
    x = pair_axis(ax, pairs)
    ax.axhline(1.0, color=FAINT, lw=0.9, zorder=1)
    out = {}
    for rule in ("default depth", "a = 0.5", "a = 0.75"):
        label, colour, _ = RULES[rule]
        for system, cross, name, marker, filled, ls in (
                ("hub target", d["p2q_rule_cross"], "target", "o", True, "-"),
                ("memory", d["p2q_memory_cross"], "target", "s", False, "--")):
            found = [cross[name, rule, pair] for pair in pairs]
            plot_crossings(ax, found, x, colour, marker, f"{system}, {label}", filled=filled, ls=ls,
                           ref=found[ref][0], arrows=False)
            out.setdefault(system, {})[rule] = [round(100 * f[0], 3) if np.isfinite(f[0]) else None for f in found]
    for rule in ("default depth", "a = 0.5", "a = 0.75"):
        out.setdefault("memory X", {})[rule] = [round(100 * d["p2q_memory_cross"]["target_x", rule, pair][0], 3)
                                                if np.isfinite(d["p2q_memory_cross"]["target_x", rule, pair][0])
                                                else None for pair in pairs]
        out.setdefault("hub X", {})[rule] = [round(100 * d["p2q_rule_cross"]["target_x", rule, pair][0], 3)
                                             if np.isfinite(d["p2q_rule_cross"]["target_x", rule, pair][0])
                                             else None for pair in pairs]
    ax.set_ylim(0.74, 1.16)
    ax.set_ylabel(r"crossing / its $7/13$ crossing")
    # two legends: colour = buffer depth, marker and line = system
    from matplotlib.lines import Line2D
    depth_handles = [Line2D([], [], color=RULES[r][1], lw=2.4, label=RULES[r][0])
                     for r in ("default depth", "a = 0.5", "a = 0.75")]
    system_handles = [Line2D([], [], color=MUTED, marker="o", mfc=MUTED, ls="-", label=r"hub target"),
                      Line2D([], [], color=MUTED, marker="s", mfc="white", mew=1.4, ls="--", label=r"memory (no CNOT)")]
    first = ax.legend(handles=depth_handles, loc="lower left", frameon=False, handlelength=1.6, borderaxespad=0.5,
                      labelspacing=0.3, title=r"buffer depth", title_fontsize=13, alignment="left")
    ax.add_artist(first)
    ax.legend(handles=system_handles, loc="lower left", bbox_to_anchor=(0.30, 0.0), frameon=False, handlelength=2.4,
              borderaxespad=0.5, labelspacing=0.3)
    numbers["memory_pct"] = {"pairs": [f"{a}/{b}" for a, b in pairs], **out}
    save(fig, "memory")


def fig_cleanup(d, numbers):
    """Target and control crossings by cleanup time (default depth, k = 5, N = L)."""
    pairs = d["p2q_cleanup_pairs"]
    cross = d["p2q_cleanup_cross"]
    styles = {2: (r"$2L$ (default)", INK, "o", True, "-"), 4: (r"$4L$", MUTED, "s", False, "--"),
              8: (r"$8L$", FAINT, "D", False, ":")}
    fig, axes = plt.subplots(1, 2, figsize=TWO_PANEL)
    fig.subplots_adjust(**{**TWO_PANEL_ADJUST, "wspace": 0.27})
    out = {}
    for ax, (name, title) in zip(axes, (("target", r"target (either sector)"), ("control", r"control (any partner)"))):
        x = pair_axis(ax, pairs, label=False)
        for n, (f, (label, colour, marker, filled, ls)) in enumerate(styles.items()):
            plot_crossings(ax, [cross[name, f, pair] for pair in pairs], x, colour, marker, label, filled=filled,
                           ls=ls, scale=100, shift=0.97 + 0.03 * n, zorder=5 - n)
            out.setdefault(name, {})[f"{f}L"] = [round(100 * cross[name, f, pair][0], 3) for pair in pairs]
        ax.set_title(title, fontsize=15, pad=6)
        ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.1f"))
    axes[0].set_ylim(1.7, 2.6)
    axes[1].set_ylim(1.95, 2.4)
    axes[0].set_ylabel(r"crossing $p$ (\%)")
    fig.supxlabel(PAIR_XLABEL, fontsize=17, y=0.012)
    axes[0].legend(loc="upper right", frameon=False, handlelength=2.2, borderaxespad=0.4, labelspacing=0.35,
                   title=r"cleanup", title_fontsize=13)
    counts, sizes = d["p2q_cleanup_counts"], d["p2q_cleanup_L_values"]
    unfinished = {}
    for f in d["P2Q_CLEANUP_FACTORS"]:
        for field in ("hub_cleanup", "any_cleanup"):
            unfinished.setdefault(f"{f}L", {})[field] = max(
                100 * counts[f, L, p][field] / counts[f, L, p]["trials"]
                for L in sizes for p in d["p2q_cleanup_p"] if (f, L, p) in counts)
    numbers["cleanup"] = {"pairs": [f"{a}/{b}" for a, b in pairs], **out, "unfinished_max_pct": unfinished}
    save(fig, "cleanup")


def fig_noise_drift(m, numbers):
    """Target X-sector failure probability vs p per size at k = 5, N = L (full scans): previous convention
    (left) against the current one (right), with the 5/7, 7/13, 13/19 crossings marked."""
    pairs = [(5, 7), (7, 13), (13, 19)]
    fig, axes = plt.subplots(1, 2, figsize=TWO_PANEL, sharey=True)
    fig.subplots_adjust(**{**TWO_PANEL_ADJUST, "bottom": 0.14, "wspace": 0.06})
    out = {}
    for ax, (key, scans, title, window) in zip(axes, (
            ("previous", m["full_scans"], r"previous: $p_1 = p,\ p_2 = 10p,\ q = p$", (0.43, 0.82)),
            ("current", m["p2q_full_scans"], r"current: $p_2 = p,\ p_1 = 0.1p,\ q = p$", (1.73, 2.59)))):
        scan = scans[5, "N = L"]
        rate = scan.rate("target_x")
        p = 100 * scan.p_values
        keep = (p >= window[0]) & (p <= window[1])
        for i, (L, colour) in enumerate(zip(scan.L_values, RAMP5)):
            ok = keep & np.isfinite(rate.values[i])
            ax.errorbar(p[ok], rate.values[i][ok], yerr=rate.errors[i][ok], fmt="o-", color=colour, mfc=colour,
                        mec=colour, ms=3.2 if ok.sum() > 20 else 4.5, lw=1.4, elinewidth=0.9, capsize=0,
                        label=rf"$L = {L}$", zorder=3)
        cross = m["crossings"](scan, "target_x", pairs)
        out[key] = {}
        last_x, level = None, 0
        for a, b in pairs:
            pc = cross[a, b]
            lo, hi = m["bootstrap_crossing"](scan, "target_x", a, b)
            i = list(scan.L_values).index(a)
            ok = np.isfinite(rate.values[i])
            y = np.interp(pc, scan.p_values[ok], rate.values[i][ok])
            ax.plot([100 * pc], [y], "o", ms=11, mfc="none", mec=INK, mew=1.5, zorder=5)
            ax.plot([100 * pc] * 2, [0, y], ":", color=MUTED, lw=1.0, zorder=1)
            frac = (100 * pc - window[0]) / (window[1] - window[0])
            level = level + 1 if last_x is not None and abs(frac - last_x) < 0.13 else 0
            last_x = frac
            ax.text(100 * pc, 0.012 + 0.05 * level, rf"${a}/{b}$", ha="center", va="bottom", fontsize=13,
                    color=INK, bbox=dict(facecolor="white", edgecolor="none", pad=1.0), zorder=4)
            out[key][f"{a}/{b}"] = [round(100 * v, 4) for v in (pc, lo, hi)]
        ax.set_xlim(*window)
        ax.set_title(title, fontsize=14, pad=7)
        ax.set_xlabel(r"$p$ (\%)")
    axes[0].set_ylim(0, 0.66)
    axes[0].yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.1f"))
    axes[0].set_ylabel(r"target $X$ failure probability")
    axes[0].legend(loc="upper left", frameon=False, handlelength=1.6, borderaxespad=0.5, labelspacing=0.3)
    numbers["noise_drift"] = {"k": 5, "N": "L", "rate": "target_x", "crossings_pct_lo_hi": out}
    save(fig, "noise_drift")


C_RAMP = {1: (r"default ($c = 1$)", INK, "o"), 1.5: (r"$c = 1.5$", "#f4a06c", "s"),
          2: (r"$c = 2$", ORANGE, "D"), 3: (r"$c = 3$", "#8f3511", "^")}


def fig_depth_cleanup_x(d, numbers):
    """Target X crossings: buffer depth Z = ceil(c log_1.5 L) (left) and cleanup time (right), k = 5, N = L."""
    fig, axes = plt.subplots(1, 2, figsize=TWO_PANEL, sharey=True)
    fig.subplots_adjust(**{**TWO_PANEL_ADJUST, "wspace": 0.06})
    out = {}
    pairs = d["p2q_depth_pairs"]
    x = pair_axis(axes[0], pairs, label=False)
    for n, (c, (label, colour, marker)) in enumerate(C_RAMP.items()):
        found = [d["p2q_depth_cross"]["target_x", c, pair] for pair in pairs]
        plot_crossings(axes[0], found, x, colour, marker, label, scale=100, shift=0.93 + 0.14 * n, zorder=6 - n)
        out.setdefault("depth", {})[f"c = {c}"] = [round(100 * f[0], 3) if np.isfinite(f[0]) else None for f in found]
    axes[0].set_title(r"buffer depth $Z = \lceil c \log_{1.5} L \rceil$", fontsize=15, pad=6)
    pairs_c = d["p2q_cleanup_pairs"]
    x = pair_axis(axes[1], pairs_c, label=False)
    styles = {2: (r"$2L$ (default)", INK, "o", True, "-"), 4: (r"$4L$", MUTED, "s", False, "--"),
              8: (r"$8L$", FAINT, "D", False, ":")}
    for n, (f, (label, colour, marker, filled, ls)) in enumerate(styles.items()):
        found = [d["p2q_cleanup_cross"]["target_x", f, pair] for pair in pairs_c]
        plot_crossings(axes[1], found, x, colour, marker, label, filled=filled, ls=ls, scale=100,
                       shift={2: 1.0, 4: 0.91, 8: 1.09}[f], zorder=5 - n)
        out.setdefault("cleanup", {})[f"{f}L"] = [round(100 * f_[0], 3) if np.isfinite(f_[0]) else None for f_ in found]
    axes[1].set_title(r"cleanup time (ideal rounds)", fontsize=15, pad=6)
    axes[0].set_ylim(1.64, 2.42)
    axes[0].set_yticks(np.arange(1.7, 2.41, 0.1))
    axes[0].yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.1f"))
    axes[0].set_ylabel(r"target $X$ crossing $p$ (\%)")
    fig.supxlabel(PAIR_XLABEL, fontsize=17, y=0.012)
    axes[0].legend(loc="upper right", frameon=False, handlelength=1.4, borderaxespad=0.4, labelspacing=0.3)
    axes[1].legend(loc="upper right", frameon=False, handlelength=2.2, borderaxespad=0.4, labelspacing=0.3)
    numbers["depth_cleanup_x_pct"] = {"depth_pairs": [f"{a}/{b}" for a, b in pairs],
                                      "cleanup_pairs": [f"{a}/{b}" for a, b in pairs_c], **out}
    save(fig, "depth_cleanup_x")


C2_FIT_SIZES = {"5-19": [5, 7, 9, 13, 19], "5-39": [5, 7, 9, 13, 19, 27, 39], "13-39": [13, 19, 27, 39],
                "19-39": [19, 27, 39]}
FIT_GRID_VALUES = 3  # fit region: this many grid values of p nearest the crossing of the fit's two largest sizes


def near_threshold_window(p_values, crossing, n=FIT_GRID_VALUES):
    # (lowest, highest) of the n grid values nearest `crossing`
    nearest = sorted(sorted(p_values, key=lambda p: abs(p - crossing))[:n])
    return float(nearest[0]), float(nearest[-1])


def fig_c2_scan(d, numbers):
    """Target X failure probability vs p at buffer depth c = 2 (k = 5, N = L, L = 5-39), crossings of consecutive
    sizes circled; degree-2 finite-size scaling fits for the size sets C2_FIT_SIZES, each over the FIT_GRID_VALUES
    grid values nearest the crossing of its two largest sizes."""
    sys.path.insert(0, str(NOTEBOOKS))
    from analysis_utils import RateEstimate, fit_finite_size_scaling, rates_as_scan

    scan = d["p2q_depth_scans"][2]
    rate = scan.rate("target_x")
    sizes = list(scan.L_values)
    fits = {}
    for name, Ls in C2_FIT_SIZES.items():
        idx = [sizes.index(L) for L in Ls]
        window = near_threshold_window(scan.p_values, d["p2q_depth_cross"]["target_x", 2, (Ls[-2], Ls[-1])][0])
        sub = rates_as_scan({"target_x": RateEstimate(rate.values[idx], rate.errors[idx])}, L_values=Ls,
                            p_values=scan.p_values, label=f"c = 2, L = {name}")
        f = fit_finite_size_scaling(sub, rate_name="target_x", label=f"c = 2, L = {name}", polynomial_degree=2,
                                    fit_p_range=window, min_L=min(Ls))
        (pc, nu), (pc_err, nu_err) = f.parameters[:2], f.parameter_errors[:2]
        assert min(abs(pc - bound) for bound in window) > 1e-6, name  # interior minimum
        fits[name] = {"window_pct": [100 * w for w in window], "pc_pct": 100 * pc, "pc_err_pct": 100 * pc_err,
                      "nu": nu, "nu_err": nu_err,
                      "chi2": f.chi2, "dof": f.dof, "p_value": f.p_value}
        print(f"c = 2 fit L = {name}, p = {100 * window[0]:.2f}-{100 * window[1]:.2f}%: p_c = {100 * pc:.3f} +- {100 * pc_err:.3f}%, nu = {nu:.2f} +- {nu_err:.2f}, "
              f"chi2/dof = {f.chi2:.0f}/{f.dof} = {f.chi2 / f.dof:.1f}")

    ramp = matplotlib.colors.LinearSegmentedColormap.from_list("blues", RAMP5 + ["#071f45"])
    colours = [ramp(t) for t in np.linspace(0, 1, len(sizes))]
    window = (1.72, 2.60)
    p = 100 * scan.p_values
    fig, ax = plt.subplots(figsize=(7.45, 4.95))
    fig.subplots_adjust(left=0.115, right=0.975, bottom=0.14, top=0.97)
    for i, (L, colour) in enumerate(zip(sizes, colours)):
        ok = (p <= window[1]) & np.isfinite(rate.values[i])
        ax.errorbar(p[ok], rate.values[i][ok], yerr=rate.errors[i][ok], fmt="o-", color=colour, mfc=colour,
                    mec=colour, ms=4.5, lw=1.4, elinewidth=0.9, capsize=0, label=rf"$L = {L}$", zorder=3)
    crossings, placed = {}, []
    for a, b in sorted(d["p2q_depth_pairs"], key=lambda pair: d["p2q_depth_cross"]["target_x", 2, pair][0]):
        pc, lo, hi, _ = d["p2q_depth_cross"]["target_x", 2, (a, b)]
        i = sizes.index(a)
        y = np.interp(pc, scan.p_values, rate.values[i])
        frac = (100 * pc - window[0]) / (window[1] - window[0])
        width = 0.016 * len(f"{a}/{b}")  # label width, axis fraction
        level = 0
        while any(abs(frac - f) < (width + w) / 2 + 0.01 and lv == level for f, w, lv in placed):  # else stack
            level += 1
        placed.append((frac, width, level))
        y_label = 0.012 + 0.058 * level
        ax.plot([100 * pc], [y], "o", ms=11, mfc="none", mec=INK, mew=1.5, zorder=5)
        ax.plot([100 * pc] * 2, [y_label + 0.04, y], ":", color=MUTED, lw=1.0, zorder=1)
        ax.text(100 * pc, y_label, rf"${a}/{b}$", ha="center", va="bottom", fontsize=13, color=INK,
                bbox=dict(facecolor="white", edgecolor="none", pad=1.0), zorder=4)
        crossings[f"{a}/{b}"] = [round(100 * v, 4) for v in (pc, lo, hi)]
    ax.set_xlim(*window)
    ax.set_ylim(0, 0.8)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.1f"))
    ax.set_xlabel(r"$p$ (\%)")
    ax.set_ylabel(r"target $X$ failure probability")
    ax.legend(loc="upper left", frameon=False, handlelength=1.6, borderaxespad=0.5, labelspacing=0.3)
    numbers["c2_scan"] = {"k": 5, "N": "L", "rate": "target_x", "depths": [d["depth_of"](L, 2) for L in sizes],
                          "trials_per_point": sorted({int(t) for t in scan.trials.ravel() if t > 0}),
                          "fit_grid_values": FIT_GRID_VALUES, "fit_degree": 2, "fits": fits,
                          "crossings_pct_lo_hi": crossings}
    save(fig, "c2_scan")


def correction_fit(rate, sizes, p_values, Ls, window, correction=True):
    """Weighted fit of P(L, p) = A + B x + C x^2 [+ b L^-omega], x = (p - p_c) L^(1/nu), over the sizes Ls and the
    grid values in `window`; the leading term matches analysis_utils.fit_finite_size_scaling (degree 2). Several
    starts for nu and omega; the lowest chi2 wins. Returns the parameters, errors, chi2, dof and the model."""
    import itertools
    from scipy.optimize import curve_fit
    from scipy.stats import chi2 as chi2_distribution

    def model(pL, pc, nu, A, B, C, *corr):
        p, L = pL
        x = (p - pc) * L ** (1 / nu)
        return A + B * x + C * x**2 + (L ** (-corr[0]) * corr[1] if corr else 0.0)

    idx = [list(sizes).index(L) for L in Ls]
    P, LL = np.meshgrid(p_values, np.array(Ls, float))
    v, e = rate.values[idx], rate.errors[idx]
    mask = (P >= window[0] - 1e-12) & (P <= window[1] + 1e-12) & np.isfinite(v) & (e > 0)
    p, L, y, s = P[mask], LL[mask], v[mask], e[mask]
    best = None
    for nu0, om0, b0 in itertools.product([0.8, 1.2, 2.0], [0.3, 1.0, 2.0, 4.0] if correction else [None], [-0.1, 0.1]):
        p0 = [np.mean(window), nu0, np.median(y), 5.0, 0.0]
        lower, upper = [window[0], 0.3] + [-np.inf] * 3, [window[1], 6.0] + [np.inf] * 3
        if correction:
            p0, lower, upper = p0 + [om0, b0], lower + [0.05, -np.inf], upper + [8.0, np.inf]
        try:
            par, cov = curve_fit(model, (p, L), y, p0=p0, sigma=s, absolute_sigma=True, bounds=(lower, upper),
                                 maxfev=100000)
        except RuntimeError:
            continue
        chi2 = float(np.sum(((y - model((p, L), *par)) / s) ** 2))
        if best is None or chi2 < best[0]:
            best = (chi2, par, np.sqrt(np.diag(cov)))
    chi2, par, err = best
    dof = int(y.size - par.size)
    assert min(abs(par[0] - bound) for bound in window) > 1e-7, (Ls, window)  # interior p_c
    return {"pc": par[0], "pc_err": err[0], "nu": par[1], "nu_err": err[1],
            "omega": par[5] if correction else None, "omega_err": err[5] if correction else None,
            "b": par[6] if correction else None, "chi2": chi2, "dof": dof,
            "p_value": float(chi2_distribution.sf(chi2, dof)), "model": lambda q, size: model((q, size), *par)}


def model_crossing(fit, a, b, window):
    # p where the fitted P(a, p) = P(b, p), nearest p_c; searched over the fit window widened by its width each side
    width = window[1] - window[0]
    q = np.linspace(window[0] - width, window[1] + width, 4001)
    diff = fit["model"](q, float(a)) - fit["model"](q, float(b))
    k = np.flatnonzero(np.sign(diff[:-1]) != np.sign(diff[1:]))
    if not k.size:
        return np.nan
    roots = q[k] - diff[k] * (q[k + 1] - q[k]) / (diff[k + 1] - diff[k])
    return float(roots[np.argmin(np.abs(roots - fit["pc"]))])


CORR_FITS = {  # name: (data, sizes); fit region near_threshold_window around the two largest sizes' crossing
    "previous": ("previous", [5, 7, 9, 13, 19]),
    "c2": ("c2", [5, 7, 9, 13, 19, 27, 39]),
    "c2_L13": ("c2", [13, 19, 27, 39]),
}


def fig_correction_fits(m, d, numbers):
    """Target X crossings of consecutive sizes against those of the fits with a finite-size correction b L^-omega:
    previous convention (k = 5, N = L, full scan, left) and buffer depth c = 2 (right)."""
    data = {"previous": m["full_scans"][5, "N = L"], "c2": d["p2q_depth_scans"][2]}
    largest = {"previous": m["crossings"](data["previous"], "target_x", [(13, 19)])[13, 19],
               "c2": d["p2q_depth_cross"]["target_x", 2, (27, 39)][0]}
    windows = {name: near_threshold_window(data[key].p_values, largest[key]) for name, (key, _) in CORR_FITS.items()}
    fits, out = {}, {}
    for name, (key, Ls) in CORR_FITS.items():
        scan, window = data[key], windows[name]
        rate = scan.rate("target_x")
        fits[name] = {tag: correction_fit(rate, scan.L_values, scan.p_values, Ls, window, correction=corr)
                      for tag, corr in (("plain", False), ("corrected", True))}
        out[name] = {"sizes": Ls, "window_pct": [100 * w for w in window]}
        for tag, f in fits[name].items():
            out[name][tag] = {k: (None if v is None else float(v) * (100 if k in ("pc", "pc_err") else 1))
                              for k, v in f.items() if k != "model"}
            print(f"correction fit {name} {tag}: p_c = {100 * f['pc']:.3f} +- {100 * f['pc_err']:.3f}%, "
                  f"nu = {f['nu']:.2f}, omega = {f['omega'] if f['omega'] is None else round(f['omega'], 2)}, "
                  f"chi2/dof = {f['chi2']:.0f}/{f['dof']} = {f['chi2'] / f['dof']:.1f}")

    fig, axes = plt.subplots(1, 2, figsize=(7.45, 4.95), gridspec_kw={"width_ratios": [1, 1.5]})
    fig.subplots_adjust(left=0.125, right=0.975, bottom=0.155, top=0.91, wspace=0.3)
    panels = (
        (axes[0], "previous", [(5, 7), (7, 13), (13, 19)], ["previous"], r"previous convention", (0.53, 0.73),
         np.arange(0.54, 0.73, 0.04), "lower right"),
        (axes[1], "c2", d["p2q_depth_pairs"], ["c2", "c2_L13"], r"buffer depth $c = 2$", (1.84, 2.31),
         np.arange(1.9, 2.31, 0.1), "upper right"),
    )
    styles = {"previous": (BLUE, r"fit, $L = 5$--$19$"), "c2": (BLUE, r"fit, $L = 5$--$39$"),
              "c2_L13": (ORANGE, r"fit, $L = 13$--$39$")}
    for ax, key, pairs, names, title, ylim, yticks, legend_loc in panels:
        scan = data[key]
        x = pair_axis(ax, pairs, label=False)
        if key == "previous":
            cross = m["crossings"](scan, "target_x", pairs)
            found = [(cross[a, b], *m["bootstrap_crossing"](scan, "target_x", a, b),
                      (scan.p_values[0], scan.p_values[-1])) for a, b in pairs]
        else:
            found = [d["p2q_depth_cross"]["target_x", 2, pair] for pair in pairs]
        window = windows[names[0]]
        ax.axhspan(100 * window[0], 100 * window[1], color="#ecebe6", lw=0, zorder=0, label=r"fit region")
        plot_crossings(ax, found, x, INK, "o", r"crossings", scale=100, zorder=6)
        out[key + "_crossings_pct"] = {f"{a}/{b}": round(100 * f[0], 4) for (a, b), f in zip(pairs, found)}
        for name in names:
            colour, label = styles[name]
            f, Ls, window = fits[name]["corrected"], CORR_FITS[name][1], windows[name]
            keep = [k for k, (a, b) in enumerate(pairs) if a in Ls and b in Ls]
            pred = [100 * model_crossing(f, *pairs[k], window) for k in keep]
            ax.plot([x[k] for k in keep], pred, "s-", color=colour, mfc="white", mec=colour, mew=1.4, ms=6.5,
                    lw=1.3, label=label, zorder=4)
            ax.axhline(100 * f["pc"], color=colour, ls="--", lw=1.0, zorder=2)
            ax.text(x[0] / 1.12, 100 * f["pc"] + 0.004 * (ylim[1] - ylim[0]) / 0.2, r"$p_c$", ha="left",
                    va="bottom", fontsize=13, color=colour)
            out[name]["corrected"]["predicted_crossings_pct"] = {f"{pairs[k][0]}/{pairs[k][1]}": round(v, 4)
                                                                 for k, v in zip(keep, pred)}
        ax.set_xlim(x[0] / 1.18, x[-1] * 1.22)
        ax.set_ylim(*ylim)
        ax.set_yticks(yticks)
        ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2f" if key == "previous" else "%.1f"))
        ax.set_title(title, fontsize=15, pad=6)
        ax.set_xlabel(r"size pair $L_1/L_2$")
        ax.legend(loc=legend_loc, frameon=False, handlelength=1.8, borderaxespad=0.4, labelspacing=0.3,
                  fontsize=11.5)
    axes[0].set_ylabel(r"target $X$ crossing $p$ (\%)")
    numbers["correction_fits"] = {"rate": "target_x", "k": 5, "N": "L",
                                  "model": "A + B x + C x^2 + b L^-omega, x = (p - p_c) L^(1/nu)", **out}
    save(fig, "correction_fits")


def main():
    os.chdir(PROJECT_DIR)
    m = run_notebook("cnot_primitive_xz_hub_analysis.ipynb", MAIN_CELLS)
    d = run_notebook("cnot_primitive_xz_hub_drift_analysis.ipynb")
    style()
    numbers = {}
    fig_noise_drift(m, numbers)
    fig_depth_cleanup_x(d, numbers)
    fig_c2_scan(d, numbers)
    fig_correction_fits(m, d, numbers)
    fig_threshold_vs_k(m, numbers)
    fig_convention(m, numbers)
    fig_large_L(d, numbers)
    fig_depth_best(d, numbers)
    fig_depth_rules(d, numbers)
    fig_memory(d, numbers)
    fig_cleanup(d, numbers)
    (OUT_DIR / "drift_numbers.json").write_text(json.dumps(numbers, indent=1, default=float))
    print("wrote", OUT_DIR)


if __name__ == "__main__":
    main()
