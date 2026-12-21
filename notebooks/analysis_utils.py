"""Shared loading, plotting, and fitting helpers for analysis notebooks.

The simulation result files are small Julia-style ``name = value`` text files.
Keeping their parsing and aggregation here makes each notebook describe only the
scan it is analysing instead of reimplementing the same bookkeeping.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import re
from typing import Callable, Mapping, Sequence

import matplotlib.pyplot as plt
import numpy as np
from IPython.display import Markdown, display
from scipy.optimize import curve_fit
from scipy.stats import chi2 as chi2_distribution


DEFAULT_CONTROL_TARGET_YLIM = (1e-3, 1)
DEFAULT_FIT_P_RANGE = (0.011, 0.020)
DEFAULT_FIT_MIN_L = 5


@dataclass(frozen=True)
class RateEstimate:
    """A rate grid and its binomial standard error."""

    values: np.ndarray
    errors: np.ndarray


@dataclass(frozen=True)
class FailureScan:
    """Aggregated failure-rate data indexed by lattice size and error rate."""

    data_dir: Path
    p_values: np.ndarray
    L_values: np.ndarray
    success_probability: np.ndarray
    trials: np.ndarray
    repeat_counts: np.ndarray
    rates: Mapping[str, RateEstimate]
    matched_file_count: int
    ignored_file_count: int
    scan_label: str

    def rate(self, name: str = "overall") -> RateEstimate:
        """Return one named logical-error rate (``overall`` by default)."""

        try:
            return self.rates[name]
        except KeyError as error:
            available = ", ".join(sorted(self.rates))
            raise KeyError(f"Unknown rate {name!r}; available rates: {available}") from error

    def fit_arrays(self, name: str = "overall") -> tuple[np.ndarray, ...]:
        """Return flattened ``p, L, rate, error`` arrays with usable errors."""

        estimate = self.rate(name)
        p_grid, L_grid = np.meshgrid(self.p_values, self.L_values)
        mask = (
            np.isfinite(estimate.values)
            & np.isfinite(estimate.errors)
            & (estimate.errors > 0)
        )
        return (
            p_grid[mask],
            L_grid[mask],
            estimate.values[mask],
            estimate.errors[mask],
        )

    def print_summary(self) -> None:
        """Print the compact load summary used throughout the notebooks."""

        print(
            f"Loaded {self.matched_file_count} requested {self.scan_label} files; "
            f"ignored {self.ignored_file_count} files outside the requested lists"
        )
        print("L values:", self.L_values)
        print("p values:", self.p_values)
        print("repeat counts:\n", self.repeat_counts)


@dataclass(frozen=True)
class TrelScan:
    """Aggregated relaxation-time statistics on an ``(L, p)`` grid."""

    data_dir: Path
    p_values: np.ndarray
    L_values: np.ndarray
    mean: np.ndarray
    error: np.ndarray
    std: np.ndarray
    maximum: np.ndarray
    samples: np.ndarray
    matched_file_count: int
    ignored_file_count: int

    def print_summary(self) -> None:
        print(
            f"Loaded {self.matched_file_count} requested trel files; "
            f"ignored {self.ignored_file_count} files outside the requested lists"
        )
        print("trel L values:", self.L_values)
        print("trel p values:", self.p_values)
        print("trel sample counts:\n", self.samples.astype(int))


@dataclass(frozen=True)
class FiniteSizeScalingFit:
    """Result of a polynomial finite-size scaling fit."""

    label: str
    polynomial_degree: int
    parameters: np.ndarray
    parameter_errors: np.ndarray
    fit_p_range: tuple[float, float]
    min_L: int
    p_fit: np.ndarray
    L_fit: np.ndarray
    rate_fit: np.ndarray
    rate_error_fit: np.ndarray
    chi2: float
    dof: int
    p_value: float

    @property
    def pc(self) -> float:
        return float(self.parameters[0])

    @property
    def pc_error(self) -> float:
        return float(self.parameter_errors[0])

    @property
    def nu(self) -> float:
        return float(self.parameters[1])

    @property
    def nu_error(self) -> float:
        return float(self.parameter_errors[1])

    @property
    def chi2_per_dof(self) -> float:
        return self.chi2 / self.dof if self.dof > 0 else np.nan


@dataclass(frozen=True)
class ScalingAnsatzFit:
    """Result from one of the exploratory polynomial scaling ansatzes."""

    polynomial_order: int
    include_finite_size_correction: bool
    parameters: np.ndarray
    covariance: np.ndarray
    weighted_absolute_residual: float
    solver_message: str
    solver_status: int

    @property
    def parameter_errors(self) -> np.ndarray:
        return np.sqrt(np.diag(self.covariance))


def _parse_vector(text: str, name: str, path: Path) -> np.ndarray:
    match = re.search(rf"^{re.escape(name)}\s*=\s*\[([^\]]+)\]\s*$", text, re.MULTILINE)
    if match is None:
        raise ValueError(f"Could not parse {name} from {path}")
    values = np.fromstring(match.group(1), sep=" ")
    if values.size == 0:
        raise ValueError(f"Parsed empty {name} from {path}")
    return values


def _parse_scalar(text: str, name: str, path: Path) -> float:
    match = re.search(
        rf"^{re.escape(name)}\s*=\s*(?:\[([^\]]+)\]|([^\s#]+))\s*$",
        text,
        re.MULTILINE,
    )
    if match is None:
        raise ValueError(f"Could not parse {name} from {path}")
    value_text = match.group(1) or match.group(2)
    values = np.fromstring(value_text, sep=" ")
    return float(values[0]) if values.size else float(value_text)


def _validated_grid_values(
    p_values: Sequence[float], L_values: Sequence[int]
) -> tuple[np.ndarray, np.ndarray]:
    p_array = np.asarray(p_values, dtype=float)
    L_array = np.asarray(L_values, dtype=int)
    if p_array.ndim != 1 or L_array.ndim != 1 or not p_array.size or not L_array.size:
        raise ValueError("p_values and L_values must be non-empty one-dimensional sequences")
    if np.unique(p_array).size != p_array.size or np.unique(L_array).size != L_array.size:
        raise ValueError("p_values and L_values must not contain duplicates")
    return p_array, L_array


def _grid_index(
    cur_l: int, cur_p: float, L_values: np.ndarray, p_values: np.ndarray
) -> tuple[int, int] | None:
    l_indices = np.flatnonzero(L_values == cur_l)
    p_indices = np.flatnonzero(np.isclose(p_values, cur_p))
    if not l_indices.size or not p_indices.size:
        return None
    return int(l_indices[0]), int(p_indices[0])


def _binomial_estimate(failures: np.ndarray, trials: np.ndarray) -> RateEstimate:
    values = np.divide(
        failures,
        trials,
        out=np.full_like(failures, np.nan, dtype=float),
        where=trials > 0,
    )
    variance = np.divide(
        values * (1 - values),
        trials,
        out=np.full_like(values, np.nan),
        where=trials > 0,
    )
    return RateEstimate(values=values, errors=np.sqrt(variance))


def load_ft_scan(
    data_dir: str | Path,
    *,
    p_values: Sequence[float],
    L_values: Sequence[int],
    expected_repeats: int | None,
    result_pattern: str = "2d_CNOT_*_Ft*.txt",
    success_field: str = "CNOT_Ft",
    failure_fields: Mapping[str, str] | None = None,
    scan_label: str = "CNOT Ft",
) -> FailureScan:
    """Load and repeat-weight an Ft scan.

    ``failure_fields`` maps notebook-facing rate names (for example
    ``"control"``) to count fields in the result files.
    """

    data_dir = Path(data_dir)
    p_values, L_values = _validated_grid_values(p_values, L_values)
    failure_fields = dict(failure_fields or {})
    result_paths = sorted(data_dir.rglob(result_pattern))
    if not result_paths:
        raise FileNotFoundError(
            f"No {scan_label} result files found under {data_dir.resolve()}. "
            "Run the corresponding scan first, or change data_dir."
        )

    shape = (len(L_values), len(p_values))
    successes = np.zeros(shape)
    trials = np.zeros(shape)
    repeat_counts = np.zeros(shape, dtype=int)
    component_failures = {name: np.zeros(shape) for name in failure_fields}
    matched_file_count = 0

    for path in result_paths:
        text = path.read_text()
        cur_l_float = _parse_scalar(text, "L", path)
        cur_l = int(cur_l_float)
        if cur_l != cur_l_float:
            raise ValueError(f"Expected integer L in {path}, got {cur_l_float}")
        cur_p = _parse_scalar(text, "p", path)
        index = _grid_index(cur_l, cur_p, L_values, p_values)
        if index is None:
            continue

        ft = _parse_scalar(text, success_field, path)
        cur_trials = _parse_scalar(text, "trials", path)
        if cur_trials < 0:
            raise ValueError(f"Expected non-negative trials in {path}, got {cur_trials}")

        i, j = index
        successes[i, j] += ft * cur_trials
        trials[i, j] += cur_trials
        repeat_counts[i, j] += 1
        for rate_name, field_name in failure_fields.items():
            component_failures[rate_name][i, j] += _parse_scalar(text, field_name, path)
        matched_file_count += 1

    if matched_file_count == 0:
        raise ValueError(
            f"No {scan_label} result files matched the requested L_values/p_values."
        )

    missing_mask = repeat_counts == 0
    if np.any(missing_mask):
        missing = [
            (int(L_values[i]), float(p_values[j]))
            for i, j in np.argwhere(missing_mask)
        ]
        print(
            f"Warning: missing requested {scan_label} data for these (L, p) points; "
            f"leaving them as NaN: {missing}"
        )

    nonzero_repeat_counts = repeat_counts[repeat_counts > 0]
    if np.unique(nonzero_repeat_counts).size > 1:
        print("Warning: not every (L, p) point has the same number of repeats.")
    if expected_repeats is not None and np.any(nonzero_repeat_counts != expected_repeats):
        print(f"Warning: expected {expected_repeats} repeats per (L, p) point.")

    success_probability = np.divide(
        successes,
        trials,
        out=np.full_like(successes, np.nan),
        where=trials > 0,
    )
    rates: dict[str, RateEstimate] = {
        "overall": _binomial_estimate(trials - successes, trials)
    }
    rates.update(
        {
            name: _binomial_estimate(failures, trials)
            for name, failures in component_failures.items()
        }
    )

    return FailureScan(
        data_dir=data_dir,
        p_values=p_values,
        L_values=L_values,
        success_probability=success_probability,
        trials=trials,
        repeat_counts=repeat_counts,
        rates=rates,
        matched_file_count=matched_file_count,
        ignored_file_count=len(result_paths) - matched_file_count,
        scan_label=scan_label,
    )


def load_trel_scan(
    data_dir: str | Path,
    *,
    p_values: Sequence[float],
    L_values: Sequence[int],
    result_pattern: str = "2d_trel_*.txt",
) -> TrelScan:
    """Load aggregate relaxation-time result files."""

    data_dir = Path(data_dir)
    p_values, L_values = _validated_grid_values(p_values, L_values)
    result_paths = sorted(data_dir.glob(result_pattern))
    if not result_paths:
        raise FileNotFoundError(f"No trel result files found under {data_dir.resolve()}.")

    shape = (len(L_values), len(p_values))
    mean = np.full(shape, np.nan)
    error = np.full(shape, np.nan)
    std = np.full(shape, np.nan)
    maximum = np.full(shape, np.nan)
    samples = np.zeros(shape)
    record_counts = np.zeros(shape, dtype=int)
    ignored_file_count = 0

    for path in result_paths:
        text = path.read_text()
        cur_l = int(_parse_scalar(text, "L", path))
        cur_p = _parse_scalar(text, "p", path)
        index = _grid_index(cur_l, cur_p, L_values, p_values)
        if index is None:
            ignored_file_count += 1
            continue

        trel_stats = _parse_vector(text, "trel_stats", path)
        cur_samples = _parse_vector(text, "samps", path)[0]
        if trel_stats.size < 2:
            raise ValueError(f"Expected trel_stats to contain at least mean/std in {path}")
        if cur_samples <= 0:
            raise ValueError(f"Expected positive samps in {path}, got {cur_samples}")

        i, j = index
        if record_counts[i, j] != 0:
            raise ValueError(f"Duplicate aggregate trel result for L={cur_l}, p={cur_p}")
        mean[i, j] = trel_stats[0]
        std[i, j] = trel_stats[1]
        maximum[i, j] = trel_stats[2] if trel_stats.size > 2 else np.nan
        samples[i, j] = cur_samples
        error[i, j] = trel_stats[1] / np.sqrt(cur_samples)
        record_counts[i, j] = 1

    missing_mask = record_counts == 0
    if np.any(missing_mask):
        missing = [
            (int(L_values[i]), float(p_values[j]))
            for i, j in np.argwhere(missing_mask)
        ]
        raise ValueError(f"Missing trel data for these (L, p) points: {missing}")

    return TrelScan(
        data_dir=data_dir,
        p_values=p_values,
        L_values=L_values,
        mean=mean,
        error=error,
        std=std,
        maximum=maximum,
        samples=samples,
        matched_file_count=len(result_paths) - ignored_file_count,
        ignored_file_count=ignored_file_count,
    )


def plot_rate_scan(
    scan: FailureScan,
    *,
    title: str,
    rate_name: str = "overall",
    ylabel: str | None = None,
    ylim: tuple[float, float] | None = None,
) -> None:
    """Plot one logical-error rate for every lattice size in a scan."""

    estimate = scan.rate(rate_name)
    _, ax = plt.subplots(figsize=(5, 5))
    for l_idx, cur_l in enumerate(scan.L_values):
        ax.errorbar(
            scan.p_values,
            estimate.values[l_idx],
            yerr=estimate.errors[l_idx],
            fmt="o-",
            capsize=3,
            label=f"L = {cur_l}",
        )
    ax.set_yscale("log")
    ax.set_xlabel("p")
    ax.set_ylabel(ylabel or f"{rate_name}_error_rate")
    if ylim is not None:
        ax.set_ylim(*ylim)
    ax.set_title(title)
    ax.legend()
    plt.show()


def plot_trel_scan(scan: TrelScan, *, title: str = "Baseline trel") -> None:
    """Plot relaxation time for every lattice size in a scan."""

    _, ax = plt.subplots(figsize=(5, 5))
    for l_idx, cur_l in enumerate(scan.L_values):
        ax.errorbar(
            scan.p_values,
            scan.mean[l_idx],
            yerr=scan.error[l_idx],
            fmt="o-",
            capsize=3,
            label=f"L = {cur_l}",
        )
    ax.set_yscale("log")
    ax.set_xlabel("p")
    ax.set_ylabel("t_rel")
    ax.set_title(title)
    ax.legend()
    plt.show()


def finite_size_scaling_model(
    pL: tuple[np.ndarray, np.ndarray],
    pc: float,
    nu: float,
    A: float,
    *coefficients: float,
) -> np.ndarray:
    """Polynomial expansion in ``x = (p - pc) L**(1/nu)``.

    ``A`` is the constant term and ``coefficients[k - 1]`` multiplies
    ``x**k``. The fit wrapper supplies at least one non-constant coefficient.
    """

    p, L = pL
    x = (p - pc) * L ** (1 / nu)
    return A + sum(
        coefficient * x**power
        for power, coefficient in enumerate(coefficients, 1)
    )


def _validate_polynomial_degree(polynomial_degree: int) -> int:
    if (
        isinstance(polynomial_degree, bool)
        or not isinstance(polynomial_degree, (int, np.integer))
        or polynomial_degree < 1
    ):
        raise ValueError("polynomial_degree must be a positive integer")
    return int(polynomial_degree)


def _polynomial_coefficient_label(power: int) -> str:
    labels = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    if power < len(labels):
        return labels[power]
    return f"c_{{{power}}}"


def fit_finite_size_scaling(
    scan: FailureScan,
    *,
    label: str,
    rate_name: str = "overall",
    fit_p_range: tuple[float, float] = DEFAULT_FIT_P_RANGE,
    min_L: int = DEFAULT_FIT_MIN_L,
    polynomial_degree: int = 2,
) -> FiniteSizeScalingFit:
    """Fit a polynomial scaling model of configurable positive degree."""

    polynomial_degree = _validate_polynomial_degree(polynomial_degree)
    estimate = scan.rate(rate_name)
    p_grid, L_grid = np.meshgrid(scan.p_values, scan.L_values)
    fit_mask = (
        np.isfinite(estimate.values)
        & np.isfinite(estimate.errors)
        & (estimate.errors > 0)
        & (p_grid >= fit_p_range[0])
        & (p_grid <= fit_p_range[1])
        & (L_grid >= min_L)
    )
    p_fit = p_grid[fit_mask]
    L_fit = L_grid[fit_mask]
    rate_fit = estimate.values[fit_mask]
    rate_error_fit = estimate.errors[fit_mask]
    parameter_count = 3 + polynomial_degree
    if rate_fit.size < parameter_count:
        raise ValueError(
            f"A degree-{polynomial_degree} fit has {parameter_count} parameters and "
            f"needs at least that many usable points; found {rate_fit.size}"
        )

    initial_coefficients = ([5.0, 100.0] + [0.0] * polynomial_degree)[
        :polynomial_degree
    ]
    initial_parameters = [
        np.mean(fit_p_range),
        1.3,
        np.median(rate_fit),
        *initial_coefficients,
    ]
    lower_bounds = [fit_p_range[0], 0.2] + [-np.inf] * (1 + polynomial_degree)
    upper_bounds = [fit_p_range[1], 10.0] + [np.inf] * (1 + polynomial_degree)
    parameters, covariance = curve_fit(
        finite_size_scaling_model,
        (p_fit, L_fit),
        rate_fit,
        p0=initial_parameters,
        sigma=rate_error_fit,
        absolute_sigma=True,
        bounds=(lower_bounds, upper_bounds),
        maxfev=500000,
    )
    parameter_errors = np.sqrt(np.diag(covariance))
    residual = (
        rate_fit - finite_size_scaling_model((p_fit, L_fit), *parameters)
    ) / rate_error_fit
    chi2 = float(np.sum(residual**2))
    dof = int(rate_fit.size - parameters.size)
    p_value = float(chi2_distribution.sf(chi2, dof)) if dof > 0 else np.nan

    return FiniteSizeScalingFit(
        label=label,
        polynomial_degree=polynomial_degree,
        parameters=parameters,
        parameter_errors=parameter_errors,
        fit_p_range=fit_p_range,
        min_L=min_L,
        p_fit=p_fit,
        L_fit=L_fit,
        rate_fit=rate_fit,
        rate_error_fit=rate_error_fit,
        chi2=chi2,
        dof=dof,
        p_value=p_value,
    )


def format_parenthetical_uncertainty(value: float, uncertainty: float) -> str:
    """Format ``value(error)`` with one significant uncertainty digit."""

    if not np.isfinite(value) or not np.isfinite(uncertainty) or uncertainty <= 0:
        return f"{value:g}"
    uncertainty_exponent = int(np.floor(np.log10(abs(uncertainty))))
    decimal_places = max(0, -uncertainty_exponent)
    uncertainty_digits = int(np.floor(uncertainty * 10**decimal_places + 0.5))
    if uncertainty_digits == 10:
        decimal_places = max(0, decimal_places - 1)
        uncertainty_digits = int(np.floor(uncertainty * 10**decimal_places + 0.5))
    return f"{value:.{decimal_places}f}({uncertainty_digits})"


def plot_finite_size_scaling_fit(fit: FiniteSizeScalingFit, ylabel: str) -> None:
    """Plot the scaling collapse without displaying the detailed fit table."""

    pc, nu, A, *coefficients = fit.parameters
    included_L = sorted(np.unique(fit.L_fit).astype(int))
    _, ax = plt.subplots(figsize=(5, 5))
    for cur_l in included_L:
        l_mask = fit.L_fit == cur_l
        x = (fit.p_fit[l_mask] - pc) * cur_l ** (1 / nu)
        order = np.argsort(x)
        ax.errorbar(
            x[order],
            fit.rate_fit[l_mask][order],
            yerr=fit.rate_error_fit[l_mask][order],
            fmt="o",
            capsize=3,
            label=f"L = {cur_l}",
        )
    x_line = np.linspace(
        np.min((fit.p_fit - pc) * fit.L_fit ** (1 / nu)),
        np.max((fit.p_fit - pc) * fit.L_fit ** (1 / nu)),
        300,
    )
    y_line = A + sum(
        coefficient * x_line**power
        for power, coefficient in enumerate(coefficients, 1)
    )
    ax.plot(
        x_line,
        y_line,
        "k--",
        label=f"degree-{fit.polynomial_degree} fit",
    )
    ax.set_xlabel(r"$(p-p_c)L^{1/\nu}$")
    ax.set_ylabel(ylabel)
    ax.set_title(f"Scaling collapse: {fit.label}")
    ax.legend()
    plt.show()


def display_finite_size_scaling_fit(fit: FiniteSizeScalingFit, ylabel: str) -> None:
    """Display a fit table, quality warning, and scaling-collapse plot."""

    pc, nu, A, *coefficients = fit.parameters
    pc_error, nu_error, A_error, *coefficient_errors = fit.parameter_errors
    p_min, p_max = fit.fit_p_range
    included_L = sorted(np.unique(fit.L_fit).astype(int))
    polynomial_terms = ["A"]
    coefficient_rows = [
        f"| $A$ | {format_parenthetical_uncertainty(A, A_error)} |"
    ]
    for power, (coefficient, coefficient_error) in enumerate(
        zip(coefficients, coefficient_errors), 1
    ):
        coefficient_label = _polynomial_coefficient_label(power)
        x_term = "x" if power == 1 else f"x^{{{power}}}"
        polynomial_terms.append(f"{coefficient_label}{x_term}")
        coefficient_rows.append(
            f"| ${coefficient_label}$ | "
            f"{format_parenthetical_uncertainty(coefficient, coefficient_error)} |"
        )
    polynomial_formula = "+".join(polynomial_terms)
    result_rows = [
        f"| $p_c$ | {format_parenthetical_uncertainty(pc, pc_error)} |",
        f"| $p_c$ (%) | {format_parenthetical_uncertainty(100 * pc, 100 * pc_error)} |",
        f"| $\\nu$ | {format_parenthetical_uncertainty(nu, nu_error)} |",
        *coefficient_rows,
        f"| $\\chi^2 / \\mathrm{{dof}}$ | {fit.chi2:.2f} / {fit.dof} = "
        f"{fit.chi2_per_dof:.2f} |",
        f"| goodness-of-fit $p$-value | {fit.p_value:.3g} |",
    ]
    display(
        Markdown(
            f"#### Finite-size scaling fit: {fit.label}\n\n"
            f"Degree-{fit.polynomial_degree} model: $P_L(p)={polynomial_formula}$, "
            f"with $x=(p-p_c)L^{{1/\\nu}}$. "
            f"The fit uses $p \\in [{p_min:.3f}, {p_max:.3f}]$ and "
            f"$L \\in {included_L}$.\n\n"
            "| Quantity | Fit result |\n|---|---:|\n"
            + "\n".join(result_rows)
        )
    )
    if fit.p_value < 0.05:
        display(
            Markdown(
                f"> **Fit-quality warning:** the degree-{fit.polynomial_degree} scaling model "
                "is rejected at the 5% level for this window. The covariance errors are "
                "statistical only; vary the degree, fit window, and minimum $L$ before quoting "
                "a final uncertainty."
            )
        )

    plot_finite_size_scaling_fit(fit, ylabel)


def display_fit_summary(
    fits: Sequence[FiniteSizeScalingFit],
    *,
    title: str = "Fit summary",
    include_degree: bool = True,
    include_decimal_pc: bool = True,
) -> None:
    """Display selected threshold and fit-quality results for several fits."""

    headers = ["Timing and block"]
    alignments = ["---"]
    if include_degree:
        headers.append("degree")
        alignments.append("---:")
    if include_decimal_pc:
        headers.append("$p_c$")
        alignments.append("---:")
    headers.extend(
        ["$p_c$ (%)", "$\\nu$", "$\\chi^2 / \\mathrm{dof}$", "fit $p$-value"]
    )
    alignments.extend(["---:", "---:", "---:", "---:"])

    rows = [
        "| " + " | ".join(headers) + " |",
        "|" + "|".join(alignments) + "|",
    ]
    for fit in fits:
        values = [fit.label]
        if include_degree:
            values.append(str(fit.polynomial_degree))
        if include_decimal_pc:
            values.append(format_parenthetical_uncertainty(fit.pc, fit.pc_error))
        values.extend(
            [
                format_parenthetical_uncertainty(100 * fit.pc, 100 * fit.pc_error),
                format_parenthetical_uncertainty(fit.nu, fit.nu_error),
                f"{fit.chi2_per_dof:.2f}",
                f"{fit.p_value:.3g}",
            ]
        )
        rows.append("| " + " | ".join(values) + " |")
    display(Markdown(f"## {title}\n\n" + "\n".join(rows)))


def _scaling_ansatz_model(
    pL: tuple[np.ndarray, np.ndarray],
    *parameters: float,
    polynomial_order: int,
    include_finite_size_correction: bool,
) -> np.ndarray:
    p, L = pL
    pc, nu, A = parameters[:3]
    coefficients = parameters[3 : 3 + polynomial_order]
    x = (p - pc) * L ** (1 / nu)
    result = A + sum(
        coefficient * x**order
        for order, coefficient in enumerate(coefficients, 1)
    )
    if include_finite_size_correction:
        E, mu = parameters[-2:]
        result = result + E * L ** (-1 / mu)
    return result


def fit_scaling_ansatz(
    scan: FailureScan,
    *,
    polynomial_order: int,
    include_finite_size_correction: bool = False,
    rate_name: str = "overall",
) -> ScalingAnsatzFit:
    """Run one of the exploratory scaling fits used by the older notebooks."""

    polynomial_order = _validate_polynomial_degree(polynomial_order)
    p, L, rate, rate_error = scan.fit_arrays(rate_name)

    def model(pL, *parameters):
        return _scaling_ansatz_model(
            pL,
            *parameters,
            polynomial_order=polynomial_order,
            include_finite_size_correction=include_finite_size_correction,
        )

    parameter_count = 3 + polynomial_order
    fit_kwargs = {"p0": [1.0] * parameter_count}
    if include_finite_size_correction:
        parameter_count = 3 + polynomial_order + 2
        fit_kwargs = {
            "p0": [0.2, 1.5, 0.25] + [0.0] * polynomial_order + [0.0, 1.0],
            "bounds": (
                [-np.inf] * (parameter_count - 1) + [0.0],
                [np.inf] * (parameter_count - 1) + [100.0],
            ),
        }

    parameters, covariance, info, message, status = curve_fit(
        model,
        (p, L),
        rate,
        full_output=True,
        sigma=rate_error,
        absolute_sigma=True,
        maxfev=100000,
        **fit_kwargs,
    )
    return ScalingAnsatzFit(
        polynomial_order=polynomial_order,
        include_finite_size_correction=include_finite_size_correction,
        parameters=parameters,
        covariance=covariance,
        weighted_absolute_residual=float(np.sum(np.abs(info["fvec"]))),
        solver_message=message,
        solver_status=status,
    )


def print_scaling_ansatz_fit(fit: ScalingAnsatzFit) -> None:
    """Print the results shown by the original exploratory fit cells."""

    print("Fitted parameters:", fit.parameters)
    print("Parameter standard deviations:", fit.parameter_errors)
    print("Weighted absolute residual:", fit.weighted_absolute_residual)


# ---------------------------------------------------------------------------
# Two-sector driver (cnot_primitive_xz.jl): per-unit decay fits and Lambda.
# See plans/xz_noise_hub_cnot.md, Section 8.
# ---------------------------------------------------------------------------

# Failure probability of a fully randomized logical state: one toric block has
# two logical qubits, i.e. four winding bits over both sectors (2**4 states),
# and two bits per sector.
P_MAX_BLOCK = 15 / 16
P_MAX_SECTOR = 3 / 4


@dataclass(frozen=True)
class DecayFit:
    """Per-unit logical error rate from P(n) = P_max [1 - B (1 - eps/P_max)^n]."""

    eps: float
    eps_error: float
    intercept: float
    chi2: float
    dof: int


@dataclass(frozen=True)
class LambdaFit:
    """Suppression factor from regressing ln(eps) on (L + 1) / 2."""

    Lambda: float
    Lambda_error: float
    prefactor: float
    chi2: float
    dof: int


def _weighted_line(x: np.ndarray, y: np.ndarray, sigma: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Weighted least squares for y = a + b x; returns (params, covariance, chi2)."""

    weights = 1.0 / sigma**2
    design = np.vstack([np.ones_like(x), x]).T
    covariance = np.linalg.inv(design.T @ (weights[:, None] * design))
    params = covariance @ (design.T @ (weights * y))
    residual = (y - design @ params) / sigma
    return params, covariance, float(residual @ residual)


def fit_decay_rate(
    units: Sequence[float],
    failures: Sequence[float],
    trials: Sequence[float],
    *,
    p_max: float = P_MAX_BLOCK,
) -> DecayFit:
    """Google-style per-unit error rate.

    ``units`` counts rounds (memory) or CNOT gates (hub). The fit is a weighted
    straight line through ``y = ln(1 - P/p_max)`` against ``units``; the slope
    gives ``eps = p_max (1 - e^slope)`` and the intercept ``B`` absorbs the
    fixed preparation and readout cost. Points with no failures, or with
    ``P >= p_max``, carry no slope information and are dropped.
    """

    n = np.asarray(units, dtype=float)
    f = np.asarray(failures, dtype=float)
    t = np.asarray(trials, dtype=float)
    usable = (t > 0) & (f > 0)
    probability = np.divide(f, t, out=np.zeros_like(f), where=t > 0)
    usable &= probability < p_max
    if usable.sum() < 2:
        raise ValueError("a decay fit needs at least two unit counts with failures")
    p_use = probability[usable]
    sigma_p = np.sqrt(p_use * (1 - p_use) / t[usable])
    y = np.log1p(-p_use / p_max)
    sigma_y = sigma_p / (p_max - p_use)
    params, covariance, chi2 = _weighted_line(n[usable], y, sigma_y)
    slope = params[1]
    eps = p_max * (1 - np.exp(slope))
    eps_error = p_max * np.exp(slope) * np.sqrt(covariance[1, 1])
    return DecayFit(
        eps=float(eps),
        eps_error=float(eps_error),
        intercept=float(np.exp(params[0])),
        chi2=chi2,
        dof=int(usable.sum() - 2),
    )


def single_point_rate(failures: float, trials: float, units: float, *, p_max: float = P_MAX_BLOCK) -> tuple[float, float]:
    """Per-unit rate from one experiment length (Google's single-point formula, generalized to ``p_max``)."""

    probability = failures / trials
    sigma = np.sqrt(probability * (1 - probability) / trials)
    survival = 1 - probability / p_max
    eps = p_max * (1 - survival ** (1 / units))
    eps_error = survival ** (1 / units - 1) * sigma / units
    return float(eps), float(eps_error)


def fit_lambda(
    L_values: Sequence[int],
    eps: Sequence[float],
    eps_error: Sequence[float],
) -> LambdaFit:
    """Google convention: slope ``m`` of ln(eps) against (L+1)/2 gives Lambda = e^-m."""

    x = (np.asarray(L_values, dtype=float) + 1) / 2
    e = np.asarray(eps, dtype=float)
    s = np.asarray(eps_error, dtype=float)
    usable = np.isfinite(e) & np.isfinite(s) & (e > 0) & (s > 0)
    if usable.sum() < 2:
        raise ValueError("a Lambda fit needs at least two sizes with positive rates")
    params, covariance, chi2 = _weighted_line(x[usable], np.log(e[usable]), s[usable] / e[usable])
    Lambda = float(np.exp(-params[1]))
    return LambdaFit(
        Lambda=Lambda,
        Lambda_error=float(Lambda * np.sqrt(covariance[1, 1])),
        prefactor=float(np.exp(params[0])),
        chi2=chi2,
        dof=int(usable.sum() - 2),
    )


def lambda_ratios(
    L_values: Sequence[int],
    eps: Sequence[float],
    eps_error: Sequence[float],
) -> list[tuple[int, int, float, float]]:
    """Pairwise eps(L)/eps(L') for consecutive sizes, with propagated errors."""

    out = []
    for i in range(len(L_values) - 1):
        a, b = eps[i], eps[i + 1]
        if a > 0 and b > 0:
            ratio = a / b
            error = ratio * np.hypot(eps_error[i] / a, eps_error[i + 1] / b)
            out.append((int(L_values[i]), int(L_values[i + 1]), float(ratio), float(error)))
    return out


# ---------------------------------------------------------------------------
# Stage-2 hub circuit (cnot_primitive_xz.jl, SCHEDULE=hub): records and rates.
# See plans/xz_noise_hub_cnot.md, Section 8. Design: a fixed gap k at every
# size and N = c d CNOTs. The headline is the target A's final readout; every
# block also gets its own rate (helpers below). Logical errors propagate
# through the CNOTs (partner X -> A, A's Z -> later partners); the own-fault
# counts written with TRACK_FRAMES=true remove that inheritance.
# ---------------------------------------------------------------------------

_HUB_COUNT_KEYS = (
    "trials",
    "failures",
    "cleanup_failures",
    "partner_trials",
    "partner_failure_trials",
    "hub_and_partner_failure_trials",
    "own_failure_trials",
    "snapshot_cleanup_failures",
)


def parse_result_file(path: str | Path) -> dict:
    """Parse every ``key = value`` line of a result file into Python values."""

    values: dict = {}
    for line in Path(path).read_text().splitlines():
        if " = " not in line:
            continue
        key, raw = line.split(" = ", 1)
        raw = raw.strip()
        if raw.startswith("[") and raw.endswith("]"):
            inner = raw[1:-1].replace(",", " ").split()
            values[key] = np.array([float(x) for x in inner])
        elif raw.startswith('"') and raw.endswith('"'):
            values[key] = raw[1:-1]
        elif raw in ("true", "false"):
            values[key] = raw == "true"
        elif key == "seed" and raw.isdecimal():
            # Julia writes UInt64 seeds in decimal. Float64 loses low bits.
            values[key] = int(raw)
        else:
            try:
                values[key] = float(raw)
            except ValueError:
                values[key] = raw
    return values


def hub_gap_label(record: dict) -> str:
    """The gap ``k`` of a hub record, as a string key."""

    return str(int(record["GAP_ROUNDS"]))


def load_hub_records(data_dir: str | Path, pattern: str = "2d_XZ_hub_*.txt") -> dict:
    """Group hub results by ``(gap label, L, p, N)`` and sum counts over repeats."""

    groups: dict = {}
    for path in sorted(Path(data_dir).rglob(pattern)):
        rec = parse_result_file(path)
        key = (hub_gap_label(rec), int(rec["L"]), round(float(rec["p"]), 6), int(rec["CNOT_COUNT"]))
        if key not in groups:
            groups[key] = dict(rec, files=1)
            continue
        acc = groups[key]
        if any(rec.get(k) != acc.get(k) for k in ("p1", "q", "p2", "Z", "CLEANUP_TIME", "HUB_ROLE", "GATE_MODE")):
            raise ValueError(f"Incompatible hub runs at {key} in {path}. Select a single noise and depth setting.")
        acc["files"] += 1
        for name, value in rec.items():
            if name in _HUB_COUNT_KEYS or name.endswith("_failures") or name.endswith("_by_index"):
                acc[name] = acc[name] + value
    return groups


def rates_as_scan(
    rates: Mapping[str, RateEstimate],
    *,
    L_values: Sequence[int],
    p_values: Sequence[float],
    label: str,
) -> FailureScan:
    """Wrap computed rate grids as a ``FailureScan`` for the finite-size fitter."""

    L_array = np.asarray(L_values, dtype=int)
    p_array = np.asarray(p_values, dtype=float)
    shape = (L_array.size, p_array.size)
    first = next(iter(rates.values()))
    return FailureScan(
        data_dir=Path("."),
        p_values=p_array,
        L_values=L_array,
        success_probability=1 - first.values,
        trials=np.ones(shape),
        repeat_counts=np.ones(shape, dtype=int),
        rates=dict(rates),
        matched_file_count=int(np.isfinite(first.values).sum()),
        ignored_file_count=0,
        scan_label=label,
    )


# ---------------------------------------------------------------------------
# Target-only and per-block rates from the FINAL readouts of the hub circuit.
#
# The hub A is the target. Its final readout includes the partners' X errors
# that the CNOTs copied onto it, i.e. it is A's actual logical error after the
# circuit. Each partner has one gate, so its final failure probability is
# already a per-gate number; it includes A's Z errors copied onto it, so it
# grows with the partner index. Probabilities use binomial errors.
# ---------------------------------------------------------------------------

TARGET_KEYS = {"target": "hub_failures", "target_x": "hub_x_failures", "target_z": "hub_z_failures"}
TARGET_P_MAX = {"target": P_MAX_BLOCK, "target_x": P_MAX_SECTOR, "target_z": P_MAX_SECTOR}


@dataclass(frozen=True)
class BlockRates:
    """Final-readout failure probability of every block at one ``(gap, L, p, N)`` point."""

    gap: str
    L: int
    p: float
    N: int
    trials: float
    target: tuple[float, float]          # A fails in either sector: (rate, error)
    target_x: tuple[float, float]
    target_z: tuple[float, float]
    partners: np.ndarray                 # P(partner j fails), j = 1..N
    partners_error: np.ndarray
    partners_x: np.ndarray
    partners_z: np.ndarray
    partners_x_own: np.ndarray | None    # own faults (frame snapshots), None without them
    partners_z_own: np.ndarray | None


def _binomial(count: float, trials: float) -> tuple[float, float]:
    rate = count / trials
    return float(rate), float(np.sqrt(max(rate * (1 - rate), 1.0 / trials) / trials))


def hub_block_rates(groups: dict, gap: str, L: int, p: float, N: int) -> BlockRates:
    """Per-block final failure probabilities at one point of ``load_hub_records`` output."""

    key = next((k for k in groups if k[0] == gap and k[1] == L and np.isclose(k[2], p) and k[3] == N), None)
    if key is None:
        raise KeyError(f"no hub record at gap={gap}, L={L}, p={p}, N={N}")
    rec = groups[key]
    trials = float(rec["trials"])
    partners = np.asarray(rec["partner_failures_by_index"], dtype=float) / trials

    def own(name):
        return np.asarray(rec[name], dtype=float) / trials if name in rec else None

    return BlockRates(
        gap=gap,
        L=int(L),
        p=float(p),
        N=int(N),
        trials=trials,
        target=_binomial(rec["hub_failures"], trials),
        target_x=_binomial(rec["hub_x_failures"], trials),
        target_z=_binomial(rec["hub_z_failures"], trials),
        partners=partners,
        partners_error=np.sqrt(np.maximum(partners * (1 - partners), 1.0 / trials) / trials),
        partners_x=np.asarray(rec["partner_x_failures_by_index"], dtype=float) / trials,
        partners_z=np.asarray(rec["partner_z_failures_by_index"], dtype=float) / trials,
        partners_x_own=own("partner_x_own_failures_by_index"),
        partners_z_own=own("partner_z_own_failures_by_index"),
    )


@dataclass(frozen=True)
class TargetRates:
    """Per-gate final error rates of the target A at one ``(gap, L, p)`` point."""

    gap: str
    L: int
    p: float
    N_values: np.ndarray
    target: DecayFit                     # either sector, p_max = 15/16
    target_x: DecayFit | None            # p_max = 3/4
    target_z: DecayFit | None


def hub_target_rates(groups: dict, gap: str, L: int, p: float, *, min_N: int = 1) -> TargetRates:
    """Decay fits ``P_A(N) = P_max [1 - B (1 - eps/P_max)^N]`` over the runs with ``N >= min_N``."""

    keys = sorted(
        key for key in groups
        if key[0] == gap and key[1] == L and np.isclose(key[2], p) and key[3] >= min_N
    )
    if len(keys) < 2:
        raise ValueError(f"need at least two CNOT counts at gap={gap}, L={L}, p={p}")
    recs = [groups[key] for key in keys]
    N_values = np.array([key[3] for key in keys], dtype=float)
    trials = np.array([rec["trials"] for rec in recs], dtype=float)

    def fit(name):
        try:
            return fit_decay_rate(N_values, [rec[TARGET_KEYS[name]] for rec in recs], trials,
                                  p_max=TARGET_P_MAX[name])
        except ValueError:
            return None

    target = fit("target")
    if target is None:
        raise ValueError(f"no usable target decay fit at gap={gap}, L={L}, p={p}")
    return TargetRates(gap=gap, L=int(L), p=float(p), N_values=N_values,
                       target=target, target_x=fit("target_x"), target_z=fit("target_z"))


def target_decay_grids(
    groups: dict,
    gap: str,
    L_values: Sequence[int],
    p_values: Sequence[float],
    *,
    min_N: int = 1,
) -> dict[str, RateEstimate]:
    """Per-gate target rates from decay fits over ``N`` on an ``(L, p)`` grid; ``"B"`` is the intercept."""

    shape = (len(L_values), len(p_values))
    names = ("target", "target_x", "target_z", "B")
    values = {name: np.full(shape, np.nan) for name in names}
    errors = {name: np.full(shape, np.nan) for name in names}
    for i, L in enumerate(L_values):
        for j, p in enumerate(p_values):
            try:
                rates = hub_target_rates(groups, gap, L, p, min_N=min_N)
            except ValueError:
                continue
            for name in ("target", "target_x", "target_z"):
                fit = getattr(rates, name)
                if fit is not None:
                    values[name][i, j], errors[name][i, j] = fit.eps, fit.eps_error
            values["B"][i, j] = rates.target.intercept
    return {name: RateEstimate(values[name], errors[name]) for name in names}


def target_point_grids(
    groups: dict,
    gap: str,
    L_values: Sequence[int],
    p_values: Sequence[float],
    N_of_L: Callable[[int], int],
) -> dict[str, RateEstimate]:
    """Target and partner rates at one CNOT count ``N = N_of_L(L)`` per size.

    Keys:

    - ``"P_target"``, ``"P_target_x"``, ``"P_target_z"``: A's final failure
      probability over the whole circuit (the fixed-aspect observable when
      ``N`` grows with ``L``);
    - ``"eps_target"``, ``"eps_target_x"``, ``"eps_target_z"``: the single-point
      per-gate rate with ``B = 1``;
    - ``"partner_mean"``, ``"partner_first"``, ``"partner_last"``: final failure
      probability of a partner (one gate each), averaged over partners, and for
      the first and the last partner. The mean's error treats partners as
      independent, so it is a lower bound.
    """

    shape = (len(L_values), len(p_values))
    names = ("P_target", "P_target_x", "P_target_z", "eps_target", "eps_target_x", "eps_target_z",
             "partner_mean", "partner_first", "partner_last")
    values = {name: np.full(shape, np.nan) for name in names}
    errors = {name: np.full(shape, np.nan) for name in names}
    for i, L in enumerate(L_values):
        N = int(N_of_L(L))
        for j, p in enumerate(p_values):
            try:
                block = hub_block_rates(groups, gap, L, p, N)
            except KeyError:
                continue
            for name in ("target", "target_x", "target_z"):
                rate, error = getattr(block, name)
                values[f"P_{name}"][i, j], errors[f"P_{name}"][i, j] = rate, error
                if 0 < rate < TARGET_P_MAX[name]:
                    values[f"eps_{name}"][i, j], errors[f"eps_{name}"][i, j] = single_point_rate(
                        rate * block.trials, block.trials, N, p_max=TARGET_P_MAX[name])
            values["partner_mean"][i, j] = block.partners.mean()
            errors["partner_mean"][i, j] = np.sqrt(np.sum(block.partners_error ** 2)) / N
            values["partner_first"][i, j], errors["partner_first"][i, j] = block.partners[0], block.partners_error[0]
            values["partner_last"][i, j], errors["partner_last"][i, j] = block.partners[-1], block.partners_error[-1]
    return {name: RateEstimate(values[name], errors[name]) for name in names}


def last_crossing(p_values: Sequence[float], small_L: Sequence[float], large_L: Sequence[float]) -> float | None:
    """p where ``small_L - large_L`` last changes sign from + to - (linear interpolation).

    Taking the last change skips a noisy low-p tail where both rates are near 0.
    """

    diff = np.asarray(small_L, dtype=float) - np.asarray(large_L, dtype=float)
    found = None
    for j in range(len(p_values) - 1):
        if diff[j] > 0 >= diff[j + 1]:
            found = p_values[j] + diff[j] * (p_values[j + 1] - p_values[j]) / (diff[j] - diff[j + 1])
    return None if found is None else float(found)


def suggest_p_grid(pc: float) -> list[float]:
    """Full-scan p grid around a threshold estimate ``pc``.

    Steps of about 7.5% of ``pc`` (a round value) over 0.8-1.25 ``pc``, plus
    0.5, 0.65, and 1.5 ``pc``; about 10 values from 0.5 to 1.5 ``pc``.
    """

    nice = np.array([1e-4, 2e-4, 2.5e-4, 5e-4, 1e-3, 2e-3])
    step = nice[np.argmin(np.abs(np.log(nice / (0.075 * pc))))]
    dense = np.arange(np.floor(0.8 * pc / step), np.ceil(1.25 * pc / step) + 1) * step
    extra = [np.round(f * pc / step) * step for f in (0.5, 0.65, 1.5)]
    return sorted({round(float(p), 6) for p in [*dense, *extra] if p > 0})


def hub_initial_scan_summary(root: str | Path, gap: int, pattern: str = "2d_XZ_hub_*.txt") -> str:
    """Locate a gap's threshold from a coarse initial scan (``jobs/cnot_primitive_xz_hub_initial_scan.sh``).

    Uses the ``N = L`` runs in ``root/k_<gap>/`` at the ``p`` present for every
    size: A's final failure probability per sector, the pairwise crossings of
    consecutive sizes, ``p_c`` from the largest pair, and the suggested
    ``P_LIST`` as a ready ``jobs/cnot_primitive_xz_hub_full_scan.sh`` command.
    Pairwise crossings of small sizes only locate the threshold for the grid;
    the full scan's finite-size fit is the measurement. ``pattern`` selects
    the result files, e.g. ``"2d_XZ_hub_*_hubfail*.txt"`` for the initial-scan
    files alone once a full scan shares the folder.
    """

    gap_key = str(int(gap))
    groups = load_hub_records(Path(root) / f"k_{gap_key}", pattern=pattern)
    L_values = sorted({key[1] for key in groups if key[3] == key[1]})
    p_all = sorted({key[2] for key in groups if key[3] == key[1]})
    p_values = [p for p in p_all if all((gap_key, L, p, L) in groups for L in L_values)]
    if len(L_values) < 2 or len(p_values) < 2:
        raise ValueError(f"need two sizes and two p values with N = L in {Path(root) / f'k_{gap_key}'}")
    grids = target_point_grids(groups, gap_key, L_values, p_values, lambda L: L)
    fmt = lambda p: f"{p:.6f}".rstrip("0").rstrip(".")
    lines = [f"k = {gap_key}: N = L, L = {L_values}, {len(p_values)} values of p"]
    crossings = {}
    for name, sector in (("P_target", "either sector"), ("P_target_x", "X"), ("P_target_z", "Z")):
        values = grids[name].values
        lines.append(f"\nA's final failure probability, {sector}")
        lines.append("   L " + "".join(f"{fmt(100 * p) + '%':>9}" for p in p_values))
        lines += [f"  {L:>2} " + "".join(f"{v:9.4f}" for v in values[i]) for i, L in enumerate(L_values)]
        pairs = [(L_values[i], L_values[i + 1], last_crossing(p_values, values[i], values[i + 1]))
                 for i in range(len(L_values) - 1)]
        lines.append("  pairwise crossings: " + ", ".join(
            f"{a}/{b}: " + ("none" if c is None else f"{100 * c:.3f}%") for a, b, c in pairs))
        crossings[name] = pairs[-1][2]
    pc = crossings["P_target"]
    if pc is None:
        values = grids["P_target"].values
        above = bool(np.all(values[-1] < values[0]))
        lines.append(f"\nNo crossing between L = {L_values[-2]} and {L_values[-1]}: the threshold looks "
                     + (f"above {fmt(100 * p_values[-1])}%; extend P_LIST upward." if above
                        else f"below {fmt(100 * p_values[0])}%; extend P_LIST downward."))
    else:
        grid = suggest_p_grid(pc)
        lines.append(f"\np_c estimate (L = {L_values[-2]}/{L_values[-1]}): {100 * pc:.3f}%")
        lines.append(f"suggested full scan ({len(grid)} values of p):")
        lines.append(f'  GAP_ROUNDS={gap_key} P_LIST="{" ".join(fmt(p) for p in grid)}" '
                     "bash jobs/cnot_primitive_xz_hub_full_scan.sh")
    return "\n".join(lines)
