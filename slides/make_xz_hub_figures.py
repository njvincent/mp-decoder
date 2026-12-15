"""Figures for slides/xz_hub_discussion.pptx, typeset with LaTeX (Computer Modern).

    python3 slides/make_xz_hub_figures.py        # run from projects/mp-decoder

Writes slides/figures/:
    threshold_vs_k.pdf / .png   hub (target) threshold vs gap k at N = L, X and Z sectors;
                                filled = fit over L = 11, 13, 19, open = fit over L = 7, 11, 13
    threshold_vs_k.json         the thresholds (X, Z, and either sector) and fit errors (percent)
    hub_schedule.pdf / .png     the hub schedule for d = 5, k = 1, N = d (hub T, controls C_j)

The thresholds are recomputed from results/cnot_primitive_xz/hub with notebooks/analysis_utils.py,
using the same procedure as the "Thresholds" cell of notebooks/cnot_primitive_xz_hub_analysis.ipynb
(degree-2 finite-size fit over the five grid values of p nearest the 13/19 or 11/13 crossing).
Needs a LaTeX installation (text.usetex).
"""
from __future__ import annotations

import contextlib
import io
import json
import sys
import types
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

PROJECT_DIR = Path(__file__).resolve().parents[1]
OUT_DIR = PROJECT_DIR / "slides" / "figures"
sys.path.insert(0, str(PROJECT_DIR / "notebooks"))
try:
    import IPython.display  # noqa: F401  (analysis_utils imports it)
except ImportError:
    _disp = types.ModuleType("IPython.display")
    _disp.Markdown, _disp.display = str, print
    sys.modules["IPython"] = types.ModuleType("IPython")
    sys.modules["IPython.display"] = _disp
from analysis_utils import (  # noqa: E402
    RateEstimate,
    fit_finite_size_scaling,
    last_crossing,
    load_ft_scan,
    parse_result_file,
    rates_as_scan,
)

# ---------------------------------------------------------------------------------------------
# Thresholds (same procedure as the hub notebook)
# ---------------------------------------------------------------------------------------------
DATA_DIR = PROJECT_DIR / "results/cnot_primitive_xz/hub"
FULL_PATTERN = "2d_XZ_hub_*_trials*.txt"
FAILURE_FIELDS = {"target": "hub_failures", "target_x": "hub_x_failures", "target_z": "hub_z_failures"}
GAPS = [0, 1, 2, 5, 10]
L_ALL = [5, 7, 9, 11, 13, 19]
FIT_L, SMALL_L = [11, 13, 19], [7, 11, 13]
SECTORS = {"either": "target", "x": "target_x", "z": "target_z"}
MEMORY_PC = 1.79   # percent, memory full scan (T = d)

# Notebook values (percent), to check that this script reproduces them
NOTEBOOK = {
    "either": ([0.363, 0.521, 0.605, 0.703, 0.757], [0.374, 0.537, 0.618, 0.682, 0.693]),
    "x": ([0.351, 0.501, 0.581, 0.677, 0.722], [0.357, 0.517, 0.598, 0.664, 0.672]),
    "z": ([0.403, 0.567, 0.658, 0.755, 0.813], [0.412, 0.586, 0.672, 0.734, 0.744]),
}


def scan_p_values(gap, n_dir, pattern, L_values):
    by_L = {}
    for path in (DATA_DIR / f"k_{gap}" / n_dir).glob(pattern):
        record = parse_result_file(path)
        by_L.setdefault(int(record["L"]), set()).add(round(record["p"], 6))
    return sorted(set.intersection(*[by_L.get(L, set()) for L in L_values]))


def load_hub_scan(gap, n_dir, p_values, L_values, label):
    return load_ft_scan(DATA_DIR / f"k_{gap}" / n_dir, p_values=p_values, L_values=L_values,
                        expected_repeats=None, result_pattern=FULL_PATTERN, success_field="Ft",
                        failure_fields=FAILURE_FIELDS, scan_label=label)


def crossings(scan, rate_name, pairs):
    values = scan.rate(rate_name).values
    index = {L: i for i, L in enumerate(scan.L_values)}
    out = {}
    for a, b in pairs:
        va, vb = values[index[a]], values[index[b]]
        ok = np.isfinite(va) & np.isfinite(vb)
        out[a, b] = last_crossing(np.asarray(scan.p_values)[ok], va[ok], vb[ok])
    return out


def threshold_fit(scan, rate_name, L_values, center, label):
    nearest = sorted(sorted(scan.p_values, key=lambda p: abs(p - center))[:5])
    index = [list(scan.L_values).index(L) for L in L_values]
    estimate = scan.rate(rate_name)
    sub = rates_as_scan({rate_name: RateEstimate(estimate.values[index], estimate.errors[index])},
                        L_values=L_values, p_values=scan.p_values, label=label)
    return fit_finite_size_scaling(sub, rate_name=rate_name, label=label, polynomial_degree=2,
                                   fit_p_range=(nearest[0], nearest[-1]), min_L=min(L_values))


def compute_thresholds():
    out = {name: {"main": [], "main_err": [], "small": [], "small_err": []} for name in SECTORS}
    for gap in GAPS:
        p_values = scan_p_values(gap, "NL", FULL_PATTERN, [13, 19])
        with contextlib.redirect_stdout(io.StringIO()):
            scan = load_hub_scan(gap, "NL", p_values, L_ALL, f"XZ hub k = {gap}, N = L")
        for name, rate in SECTORS.items():
            cross = crossings(scan, rate, [(11, 13), (13, 19)])
            with contextlib.redirect_stdout(io.StringIO()):
                main = threshold_fit(scan, rate, FIT_L, cross[13, 19], f"{rate}, k = {gap}")
                small = threshold_fit(scan, rate, SMALL_L, cross[11, 13], f"{rate}, k = {gap}, L <= 13")
            out[name]["main"].append(100 * main.pc)
            out[name]["main_err"].append(100 * main.pc_error)
            out[name]["small"].append(100 * small.pc)
            out[name]["small_err"].append(100 * small.pc_error)
    for name, (main, small) in NOTEBOOK.items():
        assert np.allclose(out[name]["main"], main, atol=6e-4), (name, out[name]["main"], main)
        assert np.allclose(out[name]["small"], small, atol=6e-4), (name, out[name]["small"], small)
    return out


# ---------------------------------------------------------------------------------------------
# Style
# ---------------------------------------------------------------------------------------------
BLUE = "#2a78d6"                     # hub bar in the schedule figure
INK, MUTED = "#0b0b0b", "#52514e"
plt.rcParams.update({
    "text.usetex": True,
    "text.latex.preamble": r"\usepackage{amsmath}",
    "font.family": "serif",
    "font.serif": ["Computer Modern Roman"],
    "font.size": 16,
    "axes.labelsize": 17,
    "xtick.labelsize": 15,
    "ytick.labelsize": 15,
    "legend.fontsize": 14,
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
    "savefig.dpi": 400,
    "pdf.fonttype": 42,
})


def save(fig, stem):
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"{stem}.{ext}", transparent=False, facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------------------------------------
# Threshold vs gap k (slide size: 7.45 x 4.95 in)
# ---------------------------------------------------------------------------------------------
def plot_threshold(th):
    # black only: shape = sector (circle X, square Z); filled + solid = fit over L = 11, 13, 19,
    # open + dashed = fit over L = 7, 11, 13
    fig, ax = plt.subplots(figsize=(7.45, 4.95))
    fig.subplots_adjust(left=0.115, right=0.97, bottom=0.15, top=0.97)
    for key, marker, sector in (("x", "o", r"$X$ sector"), ("z", "s", r"$Z$ sector")):
        d = th[key]
        # error bars (smaller than the markers) drawn separately so the legend shows marker + line only
        ax.errorbar(GAPS, d["main"], yerr=d["main_err"], fmt="none", ecolor=INK, elinewidth=1.0, zorder=2)
        ax.errorbar(GAPS, d["small"], yerr=d["small_err"], fmt="none", ecolor=INK, elinewidth=1.0, zorder=2)
        ax.plot(GAPS, d["main"], marker + "-", color=INK, mfc=INK, mec=INK, ms=8, lw=1.5, zorder=3,
                label=rf"{sector}, fit over $L = 11, 13, 19$")
        ax.plot(GAPS, d["small"], marker + "--", color=INK, mfc="white", mec=INK, mew=1.4, ms=8, lw=1.2,
                zorder=4, label=rf"{sector}, fit over $L = 7, 11, 13$")
    ax.set_xlim(-0.5, 10.5)
    ax.set_ylim(0.3, 0.85)
    ax.set_xticks(range(0, 11))
    ax.set_yticks(np.arange(0.3, 0.81, 0.1))
    ax.set_yticks(np.arange(0.35, 0.86, 0.1), minor=True)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.1f"))
    ax.set_xlabel(r"gap $k$ (ordinary rounds between gates)")
    ax.set_ylabel(r"target threshold $p_c$ (\%)")
    ax.legend(loc="lower right", frameon=False, fontsize=14, handlelength=2.6, borderaxespad=0.6)
    save(fig, "threshold_vs_k")


# ---------------------------------------------------------------------------------------------
# Hub schedule (d = 5, k = 1, N = d), slide size: 5.98 x 3.2 in
# ---------------------------------------------------------------------------------------------
def plot_schedule():
    d, k, N = 5, 1, 5
    taus = [d + 1 + j * (k + 1) for j in range(N)]          # 6, 8, 10, 12, 14
    R = taus[-1] + d                                         # 19 rounds
    yA = 6.0
    yP = {j: 4.75 - 0.82 * (j - 1) for j in range(1, N + 1)}
    h = 0.46
    fig, ax = plt.subplots(figsize=(5.98, 3.2))
    fig.subplots_adjust(left=0.0, right=1.0, bottom=0.0, top=1.0)
    ax.set_xlim(-2.4, R + 1.0)          # room left of the bars for the row labels and "round"
    ax.set_ylim(-0.25, 7.3)
    ax.axis("off")

    ax.add_patch(Rectangle((0.5, yA - h / 2), R, h, facecolor=BLUE, alpha=0.30, lw=0, zorder=1))
    ax.text(-0.15, yA, r"$T$", ha="right", va="center", fontsize=16)
    for j, t in enumerate(taus, start=1):
        first, last = t - d, t + d
        ax.add_patch(Rectangle((first - 0.5, yP[j] - h / 2), last - first + 1, h, facecolor="#d9d8d3",
                               lw=0, zorder=1))
        ax.text(-0.15, yP[j], rf"$C_{j}$", ha="right", va="center", fontsize=16)
        ax.plot([last + 0.5], [yP[j]], marker="s", ms=6.5, color=INK, zorder=5, clip_on=False)
        ax.plot([t, t], [yA, yP[j]], color=INK, lw=1.3, zorder=3)
        ax.plot([t], [yP[j]], marker="o", ms=7.5, color=INK, zorder=6)
        ax.plot([t], [yA], marker="o", ms=15, mfc="white", mec=INK, mew=1.3, zorder=6)
        ax.plot([t], [yA], marker="+", ms=15, mec=INK, mew=1.3, zorder=7)
    ax.plot([R + 0.5], [yA], marker="s", ms=6.5, color=INK, zorder=5, clip_on=False)

    yb = yA + 0.55
    def bracket(r0, r1, label):
        x0, x1 = r0 - 0.5 + 0.08, r1 + 0.5 - 0.08
        ax.plot([x0, x0, x1, x1], [yb - 0.14, yb, yb, yb - 0.14], color=MUTED, lw=1.0)
        ax.text((x0 + x1) / 2, yb + 0.12, label, ha="center", va="bottom", fontsize=15, color=MUTED)
    bracket(1, d, r"$d$")
    bracket(taus[0] + 1, taus[1] - 1, r"$k$")
    bracket(taus[-1] + 1, R, r"$d$")

    y_ax = yP[N] - 0.75
    ax.plot([0.5, R + 0.5], [y_ax, y_ax], color="#a9a8a0", lw=1.0)
    ticks = [(1, r"$1$", "center"), (taus[0], r"$\tau_1 = d + 1$", "center"),
             (taus[-1], r"$\tau_N$", "center"), (R, r"$\tau_N + d$", "right")]
    for r, label, ha in ticks:
        ax.plot([r, r], [y_ax, y_ax - 0.14], color="#a9a8a0", lw=1.0)
        x_text = R + 0.5 if ha == "right" else r
        ax.text(x_text, y_ax - 0.24, label, ha=ha, va="top", fontsize=14, color=MUTED)
    ax.text(-0.15, y_ax - 0.24, r"round", ha="right", va="top", fontsize=14, color=MUTED)
    save(fig, "hub_schedule")


def main():
    th = compute_thresholds()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "threshold_vs_k.json").write_text(json.dumps({"k": GAPS, "N": "L", "unit": "percent",
        "fit_L": FIT_L, "small_L": SMALL_L, "memory_pc": MEMORY_PC, **th}, indent=2))
    plot_threshold(th)
    plot_schedule()
    for name in SECTORS:
        print(name, "main", np.round(th[name]["main"], 3), "+/-", np.round(th[name]["main_err"], 4),
              "| L<=13", np.round(th[name]["small"], 3))
    print("wrote", OUT_DIR)


if __name__ == "__main__":
    main()
