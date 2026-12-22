"""Analysis helpers and CLI for cnot_primitive_xz_noise_ratio_analysis.ipynb."""
import argparse
import csv
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from analysis_utils import P_MAX_BLOCK, P_MAX_SECTOR, last_crossing, parse_result_file

RESULTS = Path(__file__).resolve().parents[1] / "results"
XZ = RESULTS / "cnot_primitive_xz"
ROOT = XZ / "p_2q/noise_ratio"
BASELINE = RESULTS / "baseline/ft/buffer_scan/update_1L_cleanup_2L_buffer_1xlog1.5L"
ARCHIVE = {
    "M1.5": XZ / "memory/T2d",
    "M15": XZ / "p_2q/memory_depth/T2d",
    "Hprev": XZ / "hub/k_5/NL",
}
# Total single-qubit and measurement probabilities in units of each run's p.
RATIOS = {"M1check": (1.5, 1), "M1": (1.5, 1), "M1.5": (1, 1),
          "M15": (0.1, 1), "Hprev": (0.1, 0.1), "Hhom": (1, 1)}
FIELDS = {"block": "hub_failures", "X": "hub_x_failures", "Z": "hub_z_failures",
          "unfinished": "hub_cleanup_failures"}


def depth(L, linear):
    z = math.ceil(math.log(L, 1.5))
    return max(z, math.ceil(L / 2)) if linear else z


def scan_p(run, rec, legacy=False):
    """Verify the physical experiment before pooling records, including pre-November units."""
    L = int(rec["L"])
    hub = run.startswith("H")
    p = rec["p"] * (10 if legacy and hub else 1)
    p1, q = RATIOS[run]
    actual_p1 = rec["p"] if legacy else rec["p1"]
    valid = (rec.get("NOISE_MODEL", "hybrid") == "hybrid"
             and rec["schedule"] == ("hub" if hub else "memory")
             and rec["CNOT_RULE"] == "primitive" and rec["GATE_MODE"] == "cnot"
             and rec["synch"] and rec["r"] == 3 and rec["CLEANUP_TIME"] == 2 * L
             and rec["stop_mode"] == "trials" and rec["trials"] == rec["max_trials"]
             and math.isclose(actual_p1, p1 * p) and math.isclose(rec["q"], q * p))
    if hub:
        valid = (valid and rec["HUB_ROLE"] == "target" and rec["CNOT_COUNT"] == L
                 and rec["TVAL"] == L and rec["GAP_ROUNDS"] == 5
                 and math.isclose(rec["p2"], p))
    else:
        valid = valid and rec["MEMORY_ROUNDS"] == (L if run == "M1check" else 2 * L)
    if not valid:
        raise ValueError(f"incompatible {run} parameters")
    return round(p, 14)


def load_scans(batch, sizes, linear=False, archive=True):
    """Use one depth per size. Sum independent repeats by counts, never by rates."""
    if not re.fullmatch(r"[A-Za-z0-9_-]+", batch):
        raise ValueError("select one batch name")
    scans = defaultdict(lambda: defaultdict(dict))
    seen = set()
    for run in RATIOS:
        sources = [ROOT / run / batch]
        if archive and run in ARCHIVE:
            sources.append(ARCHIVE[run])
        for source in sources:
            for path in sorted(source.glob("2d_XZ_*.txt")):
                rec = parse_result_file(path)
                L = int(rec["L"])
                if L not in sizes or rec["Z"] != depth(L, linear):
                    continue
                old = source == ARCHIVE.get(run)
                if old and rec["stop_mode"] != "trials":
                    continue
                try:
                    p = scan_p(run, rec, legacy=old and run in ("M1.5", "Hprev"))
                except (ValueError, KeyError) as exc:
                    raise ValueError(f"{path} — {exc}") from exc
                key = run, L, p, rec["seed"]
                if key in seen:
                    raise ValueError(f"duplicate trial stream in {path}")
                seen.add(key)
                counts = scans[run][L].setdefault(p, Counter())
                counts.update(trials=int(rec["trials"]), archived=int(rec["trials"]) if old else 0)
                counts.update({name: int(rec[field]) for name, field in FIELDS.items()})
    return scans


def load_baseline(check, linear=False):
    """X-only fixed-trial reference, restricted to the same M1check points."""
    baseline = defaultdict(dict)
    for path in BASELINE.glob("2d_Ft_*.txt"):
        rec = parse_result_file(path)
        L, p = int(rec["L"]), rec["p"]
        if p not in check.get(L, {}):
            continue
        if (rec["r"] == 3 and rec["synch"] and rec["qrat"] == 1 and rec["stop_mode"] == "trials"
                and rec["Z"] == depth(L, linear) and rec["update_time"] == L and rec["cleanup_time"] == 2 * L):
            trials = int(rec["trials"].item())
            baseline[L][p] = dict(X=int(rec["failures"].item()), trials=trials, archived=trials)
    return baseline


def eta(run, p):
    return p if run == "X-only" else 2 * RATIOS[run][0] * p / 3


def rate(counts, field):
    return counts[field] / counts["trials"]


def compare(a, b, field):
    x, y = rate(a, field), rate(b, field)
    se = math.sqrt(x * (1 - x) / a["trials"] + y * (1 - y) / b["trials"])
    return x, y, se, (x - y) / se if se else np.nan


def crossing(a, b, field, rng, draws=400):
    """Last downward zero of small minus large, as in the hub drift notebook."""
    cut = 7 / 8 * (P_MAX_BLOCK if field == "block" else P_MAX_SECTOR)
    ps = sorted(p for p in a.keys() & b.keys() if max(rate(a[p], field), rate(b[p], field)) < cut)
    if len(ps) < 2:
        return (np.nan,) * 5

    def locate(x, y):
        found = last_crossing(ps, x, y)
        if found is not None:
            return found
        return -np.inf if np.all(x < y) else np.inf if np.all(x > y) else np.nan

    def samples(series):
        n = np.array([series[p]["trials"] for p in ps])
        r = np.array([rate(series[p], field) for p in ps])
        return r, rng.binomial(n, r, size=(draws, len(ps))) / n

    x, xs = samples(a)
    y, ys = samples(b)
    # Keep draws outside the bracket as censored tails, never as measured crossings.
    boot = np.array([locate(u, v) for u, v in zip(xs, ys)])
    boot = np.clip(boot[~np.isnan(boot)], ps[0] - 1, ps[-1] + 1)
    if not len(boot):
        return locate(x, y), np.nan, np.nan, ps[0], ps[-1]
    lo, hi = np.percentile(boot, [16, 84])
    def bounded(v):
        return -np.inf if v < ps[0] else np.inf if v > ps[-1] else v

    return locate(x, y), bounded(lo), bounded(hi), ps[0], ps[-1]


def comparisons(scans):
    for first, second, field in [("M1check", "X-only", "X"), ("Hprev", "Hhom", "block")]:
        left, right = scans.get(first, {}), scans.get(second, {})
        for L in sorted(left.keys() & right.keys()):
            for p, counts in sorted(left[L].items()):
                other_p = round(p / 10, 14) if first == "Hprev" else p
                if other_p not in right[L]:
                    continue
                other = right[L][other_p]
                x, y, se, z = compare(counts, other, field)
                yield dict(first=first, second=second, L=L, eta=eta(first, p), q=RATIOS[first][1] * p,
                           field=field, n_first=counts["trials"], n_second=other["trials"],
                           rate_first=x, rate_second=y, difference=x-y, se=se, z=z)


def crossings(scans):
    for run, series in scans.items():
        sizes = sorted(series)
        fields = ("X",) if run in ("M1check", "X-only") else ("block", "X", "Z")
        for small, large in zip(sizes, sizes[1:]):
            for field in fields:
                c, lo, hi, left, right = crossing(series[small], series[large], field, np.random.default_rng(0))

                yield dict(run=run, small=small, large=large, field=field, p=c, p16=lo,
                           p84=hi, eta=eta(run, c), eta16=eta(run, lo),
                           eta84=eta(run, hi), grid_min=left, grid_max=right)


def points(scans, linear):
    for run, series in scans.items():
        for L, curve in sorted(series.items()):
            for p, counts in sorted(curve.items()):
                rates = {f"{k}_rate": rate(counts, k) for k in FIELDS if k in counts}
                yield dict(run=run, L=L, depth=depth(L, linear), p=p, eta=eta(run, p),
                           q=p if run == "X-only" else RATIOS[run][1] * p,
                           p2=p if run.startswith("H") else 0, **counts, **rates)


def show_percent(v, left, right):
    if np.isnan(v):
        return "unresolved"
    if v < left:
        return f"<{100*left:.3f}"
    if v > right:
        return f">{100*right:.3f}"
    return f"{100*v:.3f}"


def plot_crossings(estimates, path=None, linear=False):
    """Compare changes within a series, keeping each panel in physical units."""
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    rows = [r for r in estimates if r["field"] == ("X" if r["run"] in ("M1check", "X-only") else "block")]
    panels = [("M1", "Memory    ρ = 1"), ("M1.5", "Memory    ρ = 1.5"), ("M15", "Memory    ρ = 15"),
              ("M1check", "X sector    T = L"), ("Hprev", "Hub    p₂ = 10p₁"), ("Hhom", "Hub    p₂ = p₁")]
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.8))
    fig.subplots_adjust(left=.07, right=.98, top=.80, bottom=.14, hspace=.58, wspace=.32)
    fig.text(.07, .93, "Crossings by lattice size", fontsize=20, weight="bold", color="#162e40")
    rule = "Linear depth with logarithmic floor" if linear else "Default logarithmic depth"
    fig.text(.07, .876, f"{rule}    /    Per-sector data flip rate η at the crossing (%)    /    68% intervals",
             fontsize=11, color="#405469")
    for ax, (name, title) in zip(axes.flat, panels):
        baseline = name == "M1check"
        selected = [r for r in rows if r["run"] == name or (baseline and r["run"] == "X-only")]
        labels = sorted({(r["small"], r["large"]) for r in selected})
        ax.set_title(f"{name}    {title}", loc="left", fontsize=11, weight="bold", color="#162e40")
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6, colors="#405469")
        ax.grid(axis="y", color="#dce6ec")
        ax.set_axisbelow(True)
        ax.yaxis.set_major_locator(MaxNLocator(4))
        ax.set_xticks(range(len(labels)), [f"{a}/{b}" for a, b in labels])
        ax.set_xlim(-.45, len(labels) - .55 if labels else .55)
        if not labels:
            ax.set_yticks([])
            ax.text(.5, .5, "No size pair", ha="center", transform=ax.transAxes)
            continue
        for run in dict.fromkeys(r["run"] for r in selected):
            group = [r for r in selected if r["run"] == run]
            offset = (.07 if run == "X-only" else -.07) if baseline else 0
            x = [labels.index((r["small"], r["large"])) + offset for r in group]
            y, lo, hi = [np.array([r[k] for r in group]) * 100 for k in ("eta", "eta16", "eta84")]
            color = "#777c89" if run == "X-only" else "#b44623" if run.startswith("H") else "#007978"
            ax.plot(x, np.where(np.isfinite(y), y, np.nan), "o-", color=color, lw=1.6, label=run)
            for j, pos in enumerate(x):
                if np.isfinite([lo[j], hi[j]]).all():
                    ax.vlines(pos, lo[j], hi[j], color=color, lw=2)
                else:
                    ax.text(pos, .03, "*", ha="center", transform=ax.get_xaxis_transform())
        ax.margins(y=.2)
        if baseline:
            ax.legend(ncol=2, frameon=False, fontsize=8, loc="upper right")
    fig.text(.07, .045, "ρ = q/η. Memory runs use T = 2L unless marked. Vertical scales vary by panel. * Unresolved interval.",
             color="#405469", fontsize=10)
    if path is None:
        return fig
    fig.savefig(path, dpi=160)
    plt.close(fig)


def report(scans, linear, output=None):
    """Print the scan summary and return the crossing and matched-point rows."""
    check = scans.get("M1check")
    if check:
        scans["X-only"] = load_baseline(check, linear)
    for run, series in scans.items():
        counts = [c for curve in series.values() for c in curve.values()]
        old = sum(c["archived"] for c in counts)
        new = sum(c["trials"] for c in counts) - old
        print(f"{run:<10} {len(counts):3} points    {new:>9,} batch trials    {old:>10,} archived trials")
    pairs = list(comparisons(scans))
    zs = np.array([row["z"] for row in pairs if row["first"] == "M1check" and np.isfinite(row["z"])])
    if check:
        print(f"X-only baseline matches {len(zs)}/{sum(map(len, check.values()))} points")
        if len(zs):
            print(f"rms z = {np.sqrt(np.mean(zs**2)):.3f}, max |z| = {max(abs(zs)):.3f}")
    print("Run       Sizes   Observable    p (%) [68% interval]       η (%) [68% interval]")
    estimates = list(crossings(scans))
    for row in estimates:
        if row["field"] != ("X" if row["run"] in ("M1check", "X-only") else "block"):
            continue
        def cell(axis, scale):
            values = [show_percent(row[axis + key], scale * row["grid_min"], scale * row["grid_max"])
                      for key in ("", "16", "84")]
            return f"{values[0]} [{values[1]}, {values[2]}]"
        pair = f"{row['small']}/{row['large']}"
        print(f"{row['run']:<10}{pair:<8}{row['field']:<14}{cell('p', 1):<27}{cell('eta', eta(row['run'], 1))}")
    if output:
        output.mkdir(parents=True, exist_ok=False)
        plot_crossings(estimates, output / "crossings.png", linear)
        for name, rows in [("points", list(points(scans, linear))), ("crossings", estimates), ("matched", pairs)]:
            if rows:
                with (output / f"{name}.csv").open("x", newline="") as stream:
                    writer = csv.DictWriter(stream, fieldnames=list(dict.fromkeys(k for r in rows for k in r)),
                                            lineterminator="\n")
                    writer.writeheader()
                    writer.writerows(rows)
    return estimates, pairs


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--batch", default="scan", help="one batch directory per run")
    parser.add_argument("--sizes", nargs="+", type=int, default=[5, 7, 11, 13, 19, 29, 41])
    parser.add_argument("--linear", action="store_true", help="max(default depth, ceil(L/2))")
    parser.add_argument("--no-archive", action="store_true", help="omit old two-sector scans")
    parser.add_argument("--output", type=Path, help="new directory for CSV tables and crossing plot")
    args = parser.parse_args()
    data = load_scans(args.batch, args.sizes, args.linear, not args.no_archive)
    if not data:
        parser.error("no matching runs")
    report(data, args.linear, args.output)
