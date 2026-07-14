"""Create separate correlated static entropy and variance figures.

The variance curves use a fixed-center asymmetric split-Gaussian guide. The
guide center is selected from a short moving average and a validated local
quadratic fit, matching the previously approved single-peak visualization.
Quantitative peaks remain the raw discrete maxima of the aggregated data.
"""

from __future__ import annotations

import csv
import hashlib
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import curve_fit
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from mpl_toolkits.axes_grid1.inset_locator import inset_axes


SCRIPT_DIR = Path(__file__).resolve().parent
ROOT = SCRIPT_DIR.parents[1]

L_VALUES = (8, 10, 12, 14)
COLORS = {8: "#1f77b4", 10: "#e68613", 12: "#2ca02c", 14: "#d62728"}
MARKERS = {8: "o", 10: "s", 12: "^", 14: "D"}
N_DENSE = 3000
WRITE_PROCESSED_CSVS = False
EXPECTED_COLUMNS = {
    "Delta_phi_actual",
    "SvN_mean",
    "SvN_var",
    "S2_mean",
    "S2_var",
    "n_completed",
}

FIGURE_DIR = ROOT / "figures" / "main"
DATA_DIR = ROOT / "data" / "processed" / "fits"
OUTPUTS = {
    "SvN_entropy": FIGURE_DIR / "Fig2a_static_SvN_entropy_with_variance_inset.pdf",
    "S2_entropy": FIGURE_DIR / "Fig2b_static_S2_entropy_with_variance_inset.pdf",
    "SvN_variance": FIGURE_DIR / "Fig2c_static_VarSvN_with_entropy_inset.pdf",
    "S2_variance": FIGURE_DIR / "Fig2d_static_VarS2_with_entropy_inset.pdf",
}
PLOT_DATA_CSV = DATA_DIR / "static_entropy_variance_plot_data.csv"
PEAK_SUMMARY_CSV = DATA_DIR / "static_fit_parameters.csv"
L14_PEAKS_CSV = DATA_DIR / "static_L14_variance_peaks_for_caption.csv"
REPORT_TXT = DATA_DIR / "static_entropy_variance_report.txt"

INSET_LAYOUT = {
    "SvN_entropy": {"loc": "upper right", "width": "35%", "height": "31%", "bbox": None},
    "S2_entropy": {"loc": "upper right", "width": "35%", "height": "31%", "bbox": None},
    "SvN_variance": {
        "loc": "upper left",
        "width": "26%",
        "height": "22%",
        "bbox": (0.085, 0.005, 1.0, 1.0),
    },
    "S2_variance": {
        "loc": "upper left",
        "width": "26%",
        "height": "22%",
        "bbox": (0.085, 0.005, 1.0, 1.0),
    },
}
PANEL_LABELS = {
    "SvN_entropy": "(a)",
    "S2_entropy": "(b)",
    "SvN_variance": "(c)",
    "S2_variance": "(d)",
}


def configure_style() -> None:
    """Apply the compact APS-like style used by the project figures."""

    plt.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "font.family": "serif",
            "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
            "mathtext.fontset": "cm",
            "font.size": 10,
            "axes.labelsize": 11,
            "legend.fontsize": 8.6,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "axes.linewidth": 0.95,
            "lines.linewidth": 1.85,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
            "xtick.minor.visible": True,
            "ytick.minor.visible": True,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "savefig.bbox": "tight",
            "savefig.dpi": 400,
        }
    )


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def summary_path(L: int) -> Path:
    path = ROOT / "data" / "processed" / "static" / f"L{L:02d}_static_summary.csv"
    if path.exists():
        return path
    raise FileNotFoundError(f"No correlated static summary found for L={L}.")


def display_path(path: Path) -> str:
    try:
        return str(path.relative_to(ROOT))
    except ValueError:
        return str(path)


def load_data() -> tuple[dict[int, dict[str, object]], dict[int, str]]:
    data: dict[int, dict[str, object]] = {}
    hashes: dict[int, str] = {}
    for L in L_VALUES:
        source = summary_path(L)
        hashes[L] = sha256(source)
        with source.open("r", newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            if reader.fieldnames is None:
                raise ValueError(f"No header in {source}")
            missing = EXPECTED_COLUMNS.difference(reader.fieldnames)
            if missing:
                raise ValueError(f"{source}: missing columns {sorted(missing)}")
            rows = list(reader)
        rows.sort(key=lambda row: float(row["Delta_phi_actual"]))
        if len(rows) != 40:
            raise ValueError(f"L={L}: expected 40 points, found {len(rows)}")
        completed = {int(float(row["n_completed"])) for row in rows}
        if completed != {1000}:
            raise ValueError(f"L={L}: expected n_completed=1000, found {sorted(completed)}")

        x = np.asarray([float(row["Delta_phi_actual"]) for row in rows], dtype=float)
        arrays = {
            name: np.asarray([float(row[name]) for row in rows], dtype=float)
            for name in ("SvN_mean", "SvN_var", "S2_mean", "S2_var")
        }
        if np.any(np.diff(x) <= 0.0) or not np.all(np.isfinite(x)):
            raise ValueError(f"L={L}: invalid Delta_phi_actual grid")
        if any(not np.all(np.isfinite(values)) for values in arrays.values()):
            raise ValueError(f"L={L}: non-finite observable values")
        data[L] = {
            "Delta_phi": x,
            **arrays,
            "source": source,
            "n_completed": 1000,
        }
    return data, hashes


def moving_average_reflect(y: np.ndarray, window: int = 5) -> np.ndarray:
    if window <= 1 or len(y) < window:
        return y.copy()
    pad = window // 2
    padded = np.pad(y, (pad, pad), mode="edge")
    return np.convolve(padded, np.ones(window) / window, mode="valid")


def local_quadratic_center(
    x: np.ndarray,
    y: np.ndarray,
    raw_index: int,
    candidate_index: int,
    half_width: int,
) -> dict[str, object]:
    lo = max(0, candidate_index - half_width)
    hi = min(len(x), candidate_index + half_width + 1)
    xw = x[lo:hi]
    yw = y[lo:hi]
    raw_x = float(x[raw_index])
    result: dict[str, object] = {
        "method": "raw_discrete",
        "center": raw_x,
    }
    if len(xw) < 3:
        return result
    a, b, c = [float(value) for value in np.polyfit(xw, yw, 2)]
    if not np.all(np.isfinite([a, b, c])) or a >= 0.0:
        return result
    center = -b / (2.0 * a)
    center_y = a * center**2 + b * center + c
    spacing = float(np.median(np.diff(x)))
    if (
        float(xw[0]) <= center <= float(xw[-1])
        and abs(center - raw_x) <= spacing
        and np.isfinite(center_y)
        and center_y >= 0.0
    ):
        return {"method": "local_quadratic", "center": float(center)}
    return result


def estimate_visual_center(x: np.ndarray, y: np.ndarray) -> tuple[float, str]:
    raw_index = int(np.argmax(y))
    smooth_index = int(np.argmax(moving_average_reflect(y, window=5)))
    for candidate in (smooth_index, raw_index):
        for half_width in (3, 2):
            result = local_quadratic_center(x, y, raw_index, candidate, half_width)
            if result["method"] == "local_quadratic":
                return float(result["center"]), str(result["method"])
    return float(x[raw_index]), "raw_discrete"


def split_gaussian(
    x: np.ndarray,
    baseline: float,
    amplitude: float,
    sigma_left: float,
    sigma_right: float,
    center: float,
) -> np.ndarray:
    sigma = np.where(x <= center, sigma_left, sigma_right)
    return baseline + amplitude * np.exp(-0.5 * ((x - center) / sigma) ** 2)


def variance_guide(x: np.ndarray, y: np.ndarray) -> dict[str, object]:
    center, center_method = estimate_visual_center(x, y)
    spacing = float(np.min(np.diff(x)))
    span = float(x[-1] - x[0])
    ymax = max(float(np.max(y)), 1.0e-12)
    baseline0 = max(0.0, float(min(y[0], y[-1], np.percentile(y, 10))))
    amplitude0 = max(ymax - baseline0, 1.0e-12)
    sigma_left0 = max(0.35 * max(center - float(x[0]), spacing), 3.0 * spacing)
    sigma_right0 = max(0.35 * max(float(x[-1]) - center, spacing), 3.0 * spacing)

    def model(values, baseline, amplitude, sigma_left, sigma_right):
        return split_gaussian(values, baseline, amplitude, sigma_left, sigma_right, center)

    guide_type = "fixed_center_split_gaussian"
    try:
        popt, _ = curve_fit(
            model,
            x,
            y,
            p0=[baseline0, amplitude0, sigma_left0, sigma_right0],
            bounds=(
                [0.0, 0.0, 0.15 * spacing, 0.15 * spacing],
                [2.0 * ymax, 3.0 * ymax, 2.5 * span, 2.5 * span],
            ),
            maxfev=40000,
        )
        baseline, amplitude, sigma_left, sigma_right = [float(value) for value in popt]
    except Exception:
        baseline, amplitude = baseline0, amplitude0
        sigma_left, sigma_right = sigma_left0, sigma_right0
        guide_type += "_initial_guess"

    dense = np.linspace(float(x[0]), float(x[-1]), N_DENSE)
    values = np.maximum(
        split_gaussian(dense, baseline, amplitude, sigma_left, sigma_right, center),
        0.0,
    )
    peak_index = int(np.argmax(values))
    return {
        "x": dense,
        "y": values,
        "peak_x": float(dense[peak_index]),
        "peak_y": float(values[peak_index]),
        "peak_method": f"{guide_type}; center={center_method}",
    }


def decreasing_tanh_entropy(x, S_inf, amplitude, delta_s, width_s):
    return S_inf + 0.5 * amplitude * (1.0 - np.tanh((x - delta_s) / width_s))


def decreasing_logistic_entropy(x, S_inf, amplitude, delta_s, width_s):
    z = np.clip((x - delta_s) / width_s, -350.0, 350.0)
    return S_inf + amplitude / (1.0 + np.exp(z))


def mean_guide(x: np.ndarray, y: np.ndarray) -> dict[str, object]:
    """Fit a decreasing tanh, with logistic and PCHIP visual fallbacks."""

    low = float(np.median(y[:3]))
    high = float(np.median(y[-3:]))
    s_inf0 = max(0.0, min(high, low))
    amplitude0 = max(low - high, 1.0e-4)
    midpoint = s_inf0 + 0.5 * amplitude0
    center0 = float(x[np.argmin(np.abs(y - midpoint))])
    p0 = [s_inf0, amplitude0, center0, max(0.2 * float(x[-1] - x[0]), 0.25)]
    ymax = max(float(np.max(y)), 1.0)
    bounds = (
        [0.0, 1.0e-8, float(x[0]), 0.03],
        [1.5 * ymax, 2.5 * ymax, float(x[-1]), 5.0],
    )
    dense = np.linspace(float(x[0]), float(x[-1]), 1600)
    attempts = (
        (
            "decreasing_tanh_entropy_fit",
            decreasing_tanh_entropy,
            "S_inf + 0.5*(S0-S_inf)*(1-tanh((Delta_phi-Delta_S)/w_S))",
        ),
        (
            "logistic_fallback",
            decreasing_logistic_entropy,
            "S_inf + (S0-S_inf)/(1+exp((Delta_phi-Delta_S)/w_S))",
        ),
    )
    for fit_type, function, formula in attempts:
        try:
            params, _ = curve_fit(
                function,
                x,
                y,
                p0=p0,
                bounds=bounds,
                maxfev=60000,
            )
            s_inf, amplitude, delta_s, width_s = map(float, params)
            values = function(dense, *params)
            if np.all(np.isfinite(values)) and amplitude > 0.0 and width_s > 0.0:
                return {
                    "x": dense,
                    "y": values,
                    "fit_type": fit_type,
                    "function_used": formula,
                    "S0": s_inf + amplitude,
                    "S_inf": s_inf,
                    "Delta_S": delta_s,
                    "w_S": width_s,
                }
        except Exception:
            pass
    return {
        "x": dense,
        "y": PchipInterpolator(x, y, extrapolate=False)(dense),
        "fit_type": "pchip_visual_fallback",
        "function_used": "shape-preserving PCHIP interpolation",
        "S0": np.nan,
        "S_inf": np.nan,
        "Delta_S": np.nan,
        "w_S": np.nan,
    }


def analyze(data: dict[int, dict[str, object]]):
    mean_guides = {}
    variance_guides = {}
    peak_rows = []
    for L in L_VALUES:
        x = data[L]["Delta_phi"]
        for metric in ("SvN_mean", "S2_mean"):
            mean_guides[(L, metric)] = mean_guide(x, data[L][metric])
        for metric in ("SvN_var", "S2_var"):
            y = data[L][metric]
            guide = variance_guide(x, y)
            raw_index = int(np.argmax(y))
            variance_guides[(L, metric)] = guide
            peak_rows.append(
                {
                    "metric": metric,
                    "L": L,
                    "raw_peak_Delta_phi": float(x[raw_index]),
                    "raw_peak_value": float(y[raw_index]),
                    "guide_or_fit_peak_Delta_phi": guide["peak_x"],
                    "guide_or_fit_peak_value": guide["peak_y"],
                    "peak_method": (
                        "raw peak: aggregated discrete maximum; "
                        f"visual guide: {guide['peak_method']}"
                    ),
                    "source_csv": display_path(data[L]["source"]),
                }
            )
    return mean_guides, variance_guides, peak_rows


def size_handles() -> list[Line2D]:
    return [
        Line2D(
            [0],
            [0],
            color=COLORS[L],
            marker=MARKERS[L],
            mfc=COLORS[L],
            mec=COLORS[L],
            mew=0.7,
            linewidth=1.75,
            markersize=4.1,
            label=rf"$L={L}$",
        )
        for L in L_VALUES
    ]


def style_axis(ax, ylabel: str, inset: bool = False) -> None:
    ax.set_xlim(0.0, 4.03)
    ax.set_xticks([0, 2, 4] if inset else [0, 1, 2, 3, 4])
    ax.set_xlabel(r"$\Delta_\phi$", fontsize=7.0 if inset else None, labelpad=0.5 if inset else None)
    ax.set_ylabel(ylabel, fontsize=7.0 if inset else None, labelpad=0.8 if inset else None)
    if inset:
        ax.tick_params(axis="both", which="major", labelsize=6.5, length=2.4)
        ax.tick_params(axis="both", which="minor", length=1.2)
        ax.set_facecolor("white")
        ax.patch.set_alpha(1.0)
        ax.set_zorder(10)
        for spine in ax.spines.values():
            spine.set_linewidth(0.72)
    ax.grid(False)


def plot_metric(ax, data, guides, metric: str, inset: bool = False) -> None:
    for L in L_VALUES:
        x = data[L]["Delta_phi"]
        y = data[L][metric]
        guide = guides[(L, metric)]
        is_mean = metric.endswith("_mean")
        raw_size = 2.0 if inset and is_mean else 1.55 if inset else 3.4 if is_mean else 2.35
        alpha = 0.62 if inset and is_mean else 0.42 if inset else 0.72 if is_mean else 0.34
        ax.plot(
            guide["x"],
            guide["y"],
            color=COLORS[L],
            linewidth=1.15 if inset else 2.0 if not is_mean else 1.95,
            zorder=2,
        )
        ax.plot(
            x,
            y,
            linestyle="none",
            marker=MARKERS[L],
            markevery=6 if inset and is_mean else None,
            ms=raw_size,
            mfc=COLORS[L],
            mec=COLORS[L],
            mew=0.35,
            alpha=alpha,
            zorder=3,
        )


def make_figure(
    key: str,
    data,
    mean_guides,
    variance_guides,
    main_metric: str,
    inset_metric: str,
    main_ylabel: str,
    inset_ylabel: str,
) -> None:
    configure_style()
    fig, ax = plt.subplots(figsize=(4.35, 3.45))
    main_guides = mean_guides if main_metric.endswith("_mean") else variance_guides
    inset_guides = mean_guides if inset_metric.endswith("_mean") else variance_guides
    plot_metric(ax, data, main_guides, main_metric)
    style_axis(ax, main_ylabel)
    ax.text(
        -0.12,
        1.025,
        PANEL_LABELS[key],
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontweight="bold",
        clip_on=False,
    )

    legend_location = "lower left" if main_metric.endswith("_mean") else "lower right"
    ax.legend(
        handles=size_handles(),
        ncol=2,
        frameon=False,
        loc=legend_location,
        columnspacing=0.9,
        handlelength=1.7,
        handletextpad=0.45,
        borderaxespad=0.65,
    )

    layout = INSET_LAYOUT[key]
    kwargs = {
        "width": layout["width"],
        "height": layout["height"],
        "loc": layout["loc"],
        "borderpad": 0.9,
    }
    if layout["bbox"] is not None:
        kwargs["bbox_to_anchor"] = layout["bbox"]
        kwargs["bbox_transform"] = ax.transAxes
    inset = inset_axes(ax, **kwargs)
    plot_metric(inset, data, inset_guides, inset_metric, inset=True)
    style_axis(inset, inset_ylabel, inset=True)

    fig.subplots_adjust(left=0.16, right=0.985, bottom=0.16, top=0.975)
    fig.savefig(OUTPUTS[key])
    plt.close(fig)


def write_csv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def write_outputs(data, mean_guides, variance_guides, peak_rows) -> None:
    rows = []
    for L in L_VALUES:
        source = display_path(data[L]["source"])
        for index, delta in enumerate(data[L]["Delta_phi"]):
            rows.append(
                {
                    "L": L,
                    "Delta_phi": f"{float(delta):.12g}",
                    "SvN_mean": f"{float(data[L]['SvN_mean'][index]):.12g}",
                    "SvN_var": f"{float(data[L]['SvN_var'][index]):.12g}",
                    "S2_mean": f"{float(data[L]['S2_mean'][index]):.12g}",
                    "S2_var": f"{float(data[L]['S2_var'][index]):.12g}",
                    "source_csv": source,
                }
            )
    write_csv(
        PLOT_DATA_CSV,
        rows,
        ["L", "Delta_phi", "SvN_mean", "SvN_var", "S2_mean", "S2_var", "source_csv"],
    )
    fit_rows = []
    for L in L_VALUES:
        for metric in ("SvN_mean", "S2_mean"):
            fit = mean_guides[(L, metric)]
            fit_rows.append(
                {
                    "observable": metric,
                    "L": L,
                    "fit_type": fit["fit_type"],
                    "function_used": fit["function_used"],
                    "parameter_S0_or_A": (
                        "" if not np.isfinite(fit["S0"]) else f"{fit['S0']:.12g}"
                    ),
                    "parameter_Sinf_or_B": (
                        "" if not np.isfinite(fit["S_inf"]) else f"{fit['S_inf']:.12g}"
                    ),
                    "parameter_Delta_center": (
                        "" if not np.isfinite(fit["Delta_S"]) else f"{fit['Delta_S']:.12g}"
                    ),
                    "parameter_width": (
                        "" if not np.isfinite(fit["w_S"]) else f"{fit['w_S']:.12g}"
                    ),
                    "physical_peak_Delta_phi": "",
                    "physical_peak_value": "",
                    "notes": "visual entropy smoothing only",
                    "source_csv": display_path(data[L]["source"]),
                }
            )
    peak_map = {(int(row["L"]), row["metric"]): row for row in peak_rows}
    for L in L_VALUES:
        for metric in ("SvN_var", "S2_var"):
            guide = variance_guides[(L, metric)]
            peak = peak_map[(L, metric)]
            fit_rows.append(
                {
                    "observable": metric,
                    "L": L,
                    "fit_type": "single_peak_visual_guide",
                    "function_used": "fixed-center asymmetric split Gaussian",
                    "parameter_S0_or_A": f"{float(guide['peak_y']):.12g}",
                    "parameter_Sinf_or_B": "",
                    "parameter_Delta_center": f"{float(guide['peak_x']):.12g}",
                    "parameter_width": "",
                    "physical_peak_Delta_phi": f"{float(peak['raw_peak_Delta_phi']):.12g}",
                    "physical_peak_value": f"{float(peak['raw_peak_value']):.12g}",
                    "notes": "visual guide only; physical peak is raw discrete maximum",
                    "source_csv": display_path(data[L]["source"]),
                }
            )
    fit_fields = [
        "observable",
        "L",
        "fit_type",
        "function_used",
        "parameter_S0_or_A",
        "parameter_Sinf_or_B",
        "parameter_Delta_center",
        "parameter_width",
        "physical_peak_Delta_phi",
        "physical_peak_value",
        "notes",
        "source_csv",
    ]
    write_csv(PEAK_SUMMARY_CSV, fit_rows, fit_fields)

    l14_rows = []
    for metric in ("SvN_var", "S2_var"):
        peak = peak_map[(14, metric)]
        l14_rows.append(
            {
                "metric": metric,
                "L": 14,
                "Delta_phi_peak": f"{float(peak['raw_peak_Delta_phi']):.12g}",
                "peak_value": f"{float(peak['raw_peak_value']):.12g}",
                "peak_method": "raw_discrete_maximum_of_aggregated_data",
            }
        )
    write_csv(
        L14_PEAKS_CSV,
        l14_rows,
        ["metric", "L", "Delta_phi_peak", "peak_value", "peak_method"],
    )


def write_report(data, peak_rows) -> None:
    l14 = {row["metric"]: row for row in peak_rows if int(row["L"]) == 14}
    lines = [
        "Correlated static entropy and variance figures",
        "",
        "Input files",
    ]
    for L in L_VALUES:
        lines.extend(
            [
                f"L={L}: {display_path(data[L]['source'])}",
                "  columns: Delta_phi_actual, SvN_mean, SvN_var, S2_mean, S2_var",
                f"  n_points: {len(data[L]['Delta_phi'])}",
                f"  n_completed: {data[L]['n_completed']}",
            ]
        )
    lines.extend(
        [
            "",
            "Variance visualization",
            (
                "The single-peak guide uses five-point moving-average peak-region "
                "selection, a validated local quadratic center when available, "
                "and a fixed-center asymmetric split-Gaussian curve."
            ),
            (
                "Smooth variance curves are visual guides only. Quantitative peak "
                "values are reported from the aggregated data."
            ),
            "",
            "Inset positions",
        ]
    )
    for key, layout in INSET_LAYOUT.items():
        lines.append(
            f"{OUTPUTS[key].name}: {layout['loc']}, "
            f"width={layout['width']}, height={layout['height']}"
        )
    lines.extend(
        [
            "",
            "L=14 raw discrete variance maxima",
            (
                f"Var(SvN): Delta_phi={l14['SvN_var']['raw_peak_Delta_phi']:.12g}, "
                f"value={l14['SvN_var']['raw_peak_value']:.12g}"
            ),
            (
                f"Var(S2): Delta_phi={l14['S2_var']['raw_peak_Delta_phi']:.12g}, "
                f"value={l14['S2_var']['raw_peak_value']:.12g}"
            ),
            "",
            "No original CSV was modified.",
        ]
    )
    REPORT_TXT.parent.mkdir(parents=True, exist_ok=True)
    REPORT_TXT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    for path in OUTPUTS.values():
        path.parent.mkdir(parents=True, exist_ok=True)

    data, hashes_before = load_data()
    mean_guides, variance_guides, peak_rows = analyze(data)

    make_figure(
        "SvN_entropy",
        data,
        mean_guides,
        variance_guides,
        "SvN_mean",
        "SvN_var",
        r"$\langle S_{\mathrm{vN}}\rangle$",
        r"$\mathrm{Var}(S_{\mathrm{vN}})$",
    )
    make_figure(
        "S2_entropy",
        data,
        mean_guides,
        variance_guides,
        "S2_mean",
        "S2_var",
        r"$\langle S_2\rangle$",
        r"$\mathrm{Var}(S_2)$",
    )
    make_figure(
        "SvN_variance",
        data,
        mean_guides,
        variance_guides,
        "SvN_var",
        "SvN_mean",
        r"$\mathrm{Var}(S_{\mathrm{vN}})$",
        r"$\langle S_{\mathrm{vN}}\rangle$",
    )
    make_figure(
        "S2_variance",
        data,
        mean_guides,
        variance_guides,
        "S2_var",
        "S2_mean",
        r"$\mathrm{Var}(S_2)$",
        r"$\langle S_2\rangle$",
    )
    if WRITE_PROCESSED_CSVS:
        write_outputs(data, mean_guides, variance_guides, peak_rows)

    hashes_after = {L: sha256(data[L]["source"]) for L in L_VALUES}
    if hashes_before != hashes_after:
        raise RuntimeError("An original input CSV changed during plotting.")

    print(f"ROOT: {ROOT}")
    print("Input validation:")
    for L in L_VALUES:
        print(f"  L={L}: 40 points, n_completed=1000, {display_path(data[L]['source'])}")
    print("\nPDFs generated:")
    for path in OUTPUTS.values():
        print(f"  {path}")
    if WRITE_PROCESSED_CSVS:
        print("\nCSVs generated:")
        for path in (PLOT_DATA_CSV, PEAK_SUMMARY_CSV, L14_PEAKS_CSV):
            print(f"  {path}")
    else:
        print("\nProcessed CSV writing is disabled in this public release version.")

    l14 = {row["metric"]: row for row in peak_rows if int(row["L"]) == 14}
    print("\nL=14 raw discrete variance maxima:")
    print(
        "  Var(SvN): "
        f"Delta_phi={l14['SvN_var']['raw_peak_Delta_phi']:.12g}, "
        f"value={l14['SvN_var']['raw_peak_value']:.12g}"
    )
    print(
        "  Var(S2): "
        f"Delta_phi={l14['S2_var']['raw_peak_Delta_phi']:.12g}, "
        f"value={l14['S2_var']['raw_peak_value']:.12g}"
    )
    print("\nInsets are internal: entropy-main upper right; variance-main upper left.")
    print("No original CSV was modified.")


if __name__ == "__main__":
    main()
