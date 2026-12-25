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
PRIME_SIZES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
# Extend the 7/13 and 13/19 comparisons from the meeting plan.
WIDE_PAIRS = ((7, 13), (13, 19), (19, 29), (29, 41))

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
                if any(not 0 <= rec[key] <= rec["trials"] for key in FIELDS.values()):
                    raise ValueError(f"invalid outcome count in {path}")
                # Unfinished cleanup is tracked separately from logical failure.
                x, z = rec["hub_x_failures"], rec["hub_z_failures"]
                if not max(x, z) <= rec["hub_failures"] <= x + z:
                    raise ValueError(f"inconsistent sector counts in {path}")
                counts = scans[run][L].setdefault(p, Counter())
                counts.update(trials=int(rec["trials"]), archived=int(rec["trials"]) if old else 0)
                counts.update({name: int(rec[field]) for name, field in FIELDS.items()})
                if run.startswith("H") and "partner_failure_trials" in rec:
                    # A trial counts once if any of the L controls fails.
                    if not 0 <= rec["partner_failure_trials"] <= rec["trials"]:
                        raise ValueError(f"invalid control count in {path}")
                    counts["control"] += int(rec["partner_failure_trials"])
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


def common_grid(a, b, field):
    cut = 7 / 8 * {"block": P_MAX_BLOCK, "X": P_MAX_SECTOR, "Z": P_MAX_SECTOR, "control": 1.0}[field]
    return sorted(p for p in a.keys() & b.keys() if max(rate(a[p], field), rate(b[p], field)) < cut)


def crossing(a, b, field, rng, draws=400):
    """Last downward zero of small minus large, as in the hub drift notebook."""
    ps = common_grid(a, b, field)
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


def bracket(a, b, field):
    """Report the observations supporting the interpolated crossing, including ambiguities."""
    ps = common_grid(a, b, field)
    diff = [rate(a[p], field) - rate(b[p], field) for p in ps]
    changes = [i for i in range(len(ps) - 1) if diff[i] > 0 >= diff[i + 1]]
    info = dict(downward_changes=len(changes), p_left=None, p_right=None, wide_gap=False, recross=False)
    if changes:
        i = changes[-1]
        left, right = ps[i:i + 2]
        info.update(p_left=left, p_right=right,
                    wide_gap=bool(right - left > 2 * np.median(np.diff(ps)) + 1e-14),
                    recross=any(d > 0 for d in diff[i + 2:]))
    return info


def crossings(scans, pairs=None):
    """Use all neighboring sizes by default, or exactly the requested size pairs."""
    for run, series in scans.items():
        sizes = sorted(series)
        fields = ("X",) if run in ("M1check", "X-only") else ("block", "X", "Z")
        if run.startswith("H") and all("control" in c for curve in series.values() for c in curve.values()):
            fields += ("control",)
        for small, large in (zip(sizes, sizes[1:]) if pairs is None else pairs):
            if small not in series or large not in series:
                continue
            a, b = series[small], series[large]
            for field in fields:
                c, lo, hi, left, right = crossing(a, b, field, np.random.default_rng(0))
                yield dict(run=run, small=small, large=large, field=field, p=c, p16=lo,
                           p84=hi, eta=eta(run, c), eta16=eta(run, lo),
                           eta84=eta(run, hi), grid_min=left, grid_max=right,
                           **bracket(a, b, field))


def fixed_rates(scans, wide, linear=False):
    """Follow one measured p per run, chosen closest to its 13/19 block crossing."""
    for row in wide:
        if (row["small"], row["large"], row["field"]) != (13, 19, "block") or not np.isfinite(row["p"]):
            continue
        run = row["run"]
        series = scans[run]
        p = min(series[13].keys() & series[19].keys(), key=lambda x: (abs(x - row["p"]), x))
        for L in sorted(series):
            if p in series[L]:
                counts = series[L][p]
                r = rate(counts, "block")
                yield dict(run=run, L=L, depth=depth(L, linear), p=p, eta=eta(run, p),
                           trials=counts["trials"], block=counts["block"], block_rate=r,
                           se=math.sqrt(r * (1 - r) / counts["trials"]))


def points(scans, linear):
    for run, series in scans.items():
        for L, curve in sorted(series.items()):
            for p, counts in sorted(curve.items()):
                rates = {f"{k}_rate": rate(counts, k) for k in (*FIELDS, "control") if k in counts}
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


def crossing_label(row, axis="p"):
    """Format the last crossing with its pointwise interval and grid diagnostics."""
    scale = 1 if axis == "p" else eta(row["run"], 1)
    left, right = scale * row["grid_min"], scale * row["grid_max"]
    c, lo, hi = (show_percent(row[axis + k], left, right) for k in ("", "16", "84"))
    if not np.isfinite(row[axis]):
        return c
    label = f"{c} ({lo} to {hi})"
    if row["recross"]:
        return label + " †"
    if row["wide_gap"]:
        return label + " ‡"
    return label + (" *" if row["downward_changes"] > 1 else "")


def _plot_series(ax, rows, pairs, field, label, style, axis, relative=False):
    """Crossing drift convention from the hub notebook, including off-grid arrows."""
    data = {(r["small"], r["large"]): r for r in rows if r["field"] == field}
    if not data:
        return
    reference = data.get((7, 13), {}).get(axis, np.nan)
    if relative and not np.isfinite(reference):
        return
    factor = 1 / reference if relative else 100
    x = np.sqrt([a * b for a, b in pairs])
    y = np.full(len(x), np.nan)
    marker, color = style
    for i, pair in enumerate(pairs):
        if pair not in data:
            continue
        r = data[pair]
        c = factor * r[axis]
        scale = factor * (1 if axis == "p" else eta(r["run"], 1))
        low, high = scale * r["grid_min"], scale * r["grid_max"]
        if np.isinf(c) and not relative:
            edge = low if c < 0 else high
            ax.plot(x[i], edge, "_", color=color, ms=10, mew=2)
            ax.annotate("", xy=(x[i], edge), xytext=(0, 15 if c < 0 else -15),
                        textcoords="offset points", arrowprops=dict(arrowstyle="->", color=color))
        if not np.isfinite(c):
            continue
        if r["wide_gap"] or r["recross"]:
            if r["wide_gap"]:
                ends = [scale * r[k] for k in ("p_left", "p_right")]
                ax.vlines(x[i], *ends, color=color, ls="--", lw=1.5)
                ax.plot([x[i]] * 2, ends, "_", color=color, ms=9)
            else:
                ax.plot(x[i], c, "x", color=color, ms=8)
            continue
        y[i] = c
        lo, hi = factor * r[axis + "16"], factor * r[axis + "84"]
        if not (np.isnan(lo) or np.isnan(hi)):
            ax.vlines(x[i], max(lo, low), min(hi, high), color=color, lw=1.2)
            ax.plot([x[i]] * 2, [max(lo, low), min(hi, high)], "_", color=color, ms=7)
    ax.plot(x, y, marker + "-", color=color, label=label, ms=5)


def _pair_axis(ax, pairs):
    ax.set_xscale("log")
    xs = np.sqrt([a*b for a, b in pairs])
    ax.set_xticks(xs, [f"{a}/{b}" for a, b in pairs],
                  rotation=70 if len(pairs) > 6 else 0, fontsize=8)
    ax.minorticks_off()
    ax.set_xlabel(r"size pair $L_1/L_2$ at $L_{\rm eff} = \sqrt{L_1 L_2}$ (log scale)")
    ax.legend(fontsize=8)


def plot_crossings(estimates, path=None, linear=False):
    """Compare like observables on the common data-flip axis."""
    import matplotlib.pyplot as plt

    pairs = sorted({(r["small"], r["large"]) for r in estimates})
    groups = [("Memory", ["M1", "M1.5", "M15"]), ("Hub", ["Hprev", "Hhom"])]
    if any(r["run"] == "M1check" for r in estimates):
        groups.append(("Memory, T = L", ["M1check", "X-only"]))
    fig, axes = plt.subplots(len(groups), 3, figsize=(17, 5.1 * len(groups)), squeeze=False)
    for row, (title, runs) in zip(axes, groups):
        for ax, field in zip(row, ("block", "X", "Z")):
            for i, run in enumerate(runs):
                records = [r for r in estimates if r["run"] == run]
                _plot_series(ax, records, pairs, field, run, ("osD"[i], f"C{i}"), "eta")
            if not ax.has_data():
                ax.axis("off")
                continue
            _pair_axis(ax, pairs)
            ax.set_ylabel("crossing η (%)")
            ax.set_title(f"{title} {field}, {'linear' if linear else 'default'} depth", fontsize=10)
    fig.tight_layout()
    if path is None:
        return fig
    fig.savefig(path, dpi=160)
    plt.close(fig)


def plot_relative_crossings(wide, path=None):
    """Normalize by each run and observable's measured 7/13 crossing."""
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
    for ax, runs, title in zip(axes, (("M1", "M1.5", "M15"), ("M1.5", "Hprev", "Hhom")),
                               ("Memory, T = 2L", "Memory and hub, q / η = 1.5")):
        for i, run in enumerate(runs):
            records = [r for r in wide if r["run"] == run]
            _plot_series(ax, records, WIDE_PAIRS, "block", run, ("osD"[i], f"C{i}"), "eta", relative=True)
        ax.axhline(1, color="0.7", lw=0.8)
        _pair_axis(ax, WIDE_PAIRS)
        ax.set_title(title, fontsize=10)
    axes[0].set_ylabel("block crossing / its 7/13 crossing")
    fig.tight_layout()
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
    print("Run       Sizes   Observable    p (%) (68% interval)           η (%) (68% interval)")
    estimates = list(crossings(scans))
    for row in estimates:
        if row["field"] != ("X" if row["run"] in ("M1check", "X-only") else "block"):
            continue
        pair = f"{row['small']}/{row['large']}"
        p, data_rate = crossing_label(row), crossing_label(row, "eta")
        print(f"{row['run']:<10}{pair:<8}{row['field']:<14}{p:<31}{data_rate}")
    print("* multiple crossings, † reversal after crossing, ‡ wide sampling gap")
    if output:
        output.mkdir(parents=True, exist_ok=False)
        plot_crossings(estimates, output / "crossings.png", linear)
        wide = list(crossings(scans, WIDE_PAIRS))
        fixed = list(fixed_rates(scans, wide, linear))
        if fixed and any(r["small"] == 7 for r in wide):
            plot_relative_crossings(wide, output / "relative_crossings.png")
        for name, rows in [("points", list(points(scans, linear))), ("crossings", estimates), ("matched", pairs),
                           ("wide_crossings", wide), ("fixed_rates", fixed)]:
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
    parser.add_argument("--sizes", nargs="+", type=int, default=PRIME_SIZES)
    parser.add_argument("--linear", action="store_true", help="max(default depth, ceil(L/2))")
    parser.add_argument("--no-archive", action="store_true", help="omit old two-sector scans")
    parser.add_argument("--output", type=Path, help="new directory for CSV tables and crossing plot")
    args = parser.parse_args()
    data = load_scans(args.batch, args.sizes, args.linear, not args.no_archive)
    if not any(c["trials"] > c["archived"] for s in data.values() for curve in s.values() for c in curve.values()):
        parser.error(f"no matching batch trials for {args.batch!r} at the selected sizes and depth")
    report(data, args.linear, args.output)
