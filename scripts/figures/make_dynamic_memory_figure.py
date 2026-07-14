"""Create the final correlated domain-wall memory figure for L=8--16.

Only existing summary CSV files are read. Domain-wall left/right results are
averaged at each disorder point, while SEM values are combined in quadrature.
The tanh fits are unweighted; error bars are used only for visualization.
"""

from __future__ import annotations

import contextlib
import csv
import io
import os
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
L_VALUES = (8, 10, 12, 14, 16)
DOMAIN_WALL_STATES = {"domain_wall_left", "domain_wall_right"}

FIGURE_PDF = ROOT / "figures" / "main" / "Fig1_dynamic_memory_correlated.pdf"
FIT_SUMMARY_CSV = ROOT / "data" / "processed" / "fits" / "dynamic_memory_fit_summary.csv"
RAW_VALUES_CSV = ROOT / "data" / "processed" / "fits" / "dynamic_memory_plot_data.csv"

INPUTS = {
    8: ROOT / "data" / "processed" / "dynamics" / "L08_dynamic_summary.csv",
    10: ROOT / "data" / "processed" / "dynamics" / "L10_dynamic_summary.csv",
    12: ROOT / "data" / "processed" / "dynamics" / "L12_dynamic_summary.csv",
    14: ROOT / "data" / "processed" / "dynamics" / "L14_dynamic_summary.csv",
    16: ROOT / "data" / "processed" / "dynamics" / "L16_dynamic_summary.csv",
}

COLORS = {
    8: "#1f77b4",
    10: "#e68613",
    12: "#2ca02c",
    14: "#d62728",
    16: "#7851a9",
}
MARKERS = {8: "o", 10: "s", 12: "^", 14: "D", 16: "v"}
FIT_BOUNDS = ([0.0, -1.0, 0.0, 1.0e-6], [1.0, 1.0, 4.0, 5.0])
WRITE_PROCESSED_CSVS = False


def load_scientific_stack():
    """Load the plotting stack required to recreate the figure."""

    try:
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            import numpy as np
            from scipy.optimize import curve_fit
            import matplotlib

            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            from matplotlib.lines import Line2D
            from mpl_toolkits.axes_grid1.inset_locator import inset_axes

        return np, curve_fit, plt, Line2D, inset_axes
    except Exception as exc:
        raise RuntimeError(
            "NumPy, SciPy, and Matplotlib are required to generate this figure."
        ) from exc


np, curve_fit, plt, Line2D, inset_axes = load_scientific_stack()


def configure_style() -> None:
    """Apply a compact APS-like plotting style."""

    plt.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "font.family": "serif",
            "mathtext.fontset": "stix",
            "font.size": 10.5,
            "axes.labelsize": 12,
            "legend.fontsize": 9,
            "xtick.labelsize": 10,
            "ytick.labelsize": 10,
            "axes.linewidth": 1.0,
            "lines.linewidth": 1.8,
            "lines.markersize": 4.6,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
            "xtick.minor.visible": True,
            "ytick.minor.visible": True,
            "savefig.bbox": "tight",
            "savefig.dpi": 400,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def read_csv(path: Path) -> list[dict[str, str]]:
    """Read one summary CSV without pandas."""

    if not path.exists():
        raise FileNotFoundError(f"Missing input: {path}")
    with path.open("r", newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise ValueError(f"No rows found in {path}")
    return rows


def finite_float(row: dict[str, str], names: tuple[str, ...], source: Path) -> float:
    """Return the first finite value among candidate columns."""

    for name in names:
        value = row.get(name, "")
        if value == "":
            continue
        try:
            number = float(value)
        except ValueError:
            continue
        if np.isfinite(number):
            return number
    raise ValueError(f"No finite value among {names} in {source}")


def optional_float(row: dict[str, str], names: tuple[str, ...], default: float) -> float:
    """Return an optional finite numeric value."""

    for name in names:
        value = row.get(name, "")
        if value == "":
            continue
        try:
            number = float(value)
        except ValueError:
            continue
        if np.isfinite(number):
            return number
    return default


def identify_domain_wall(row: dict[str, str], L: int) -> str | None:
    """Identify left/right domain walls in both new and legacy summaries."""

    state = row.get("state_type", "")
    if state in DOMAIN_WALL_STATES:
        return state

    bitstring = row.get("bitstring", "")
    left = "1" * (L // 2) + "0" * (L // 2)
    right = "0" * (L // 2) + "1" * (L // 2)
    if bitstring == left:
        return "domain_wall_left"
    if bitstring == right:
        return "domain_wall_right"
    return None


def load_size(L: int) -> dict[str, object]:
    """Load and average the two domain-wall orientations for one size."""

    source = INPUTS[L]
    rows = read_csv(source)
    columns = set(rows[0])
    memory_column = "M_pattern_late_mean_mean"
    error_column = "M_pattern_late_mean_sem" if "M_pattern_late_mean_sem" in columns else ""
    if memory_column not in columns:
        raise ValueError(f"{source} does not contain {memory_column}")

    available_t = [
        optional_float(row, ("T_max",), np.nan)
        for row in rows
        if np.isfinite(optional_float(row, ("T_max",), np.nan))
    ]
    selected_t = max(available_t) if available_t else None
    if L in (8, 10) and (selected_t is None or abs(selected_t - 320.0) > 1.0e-9):
        raise ValueError(f"L={L}: expected the legacy final-time subset T_max=320, found {selected_t}")

    grouped: dict[float, dict[str, dict[str, float]]] = {}
    for row in rows:
        if "L" in row and int(round(optional_float(row, ("L",), L))) != L:
            continue
        if selected_t is not None:
            row_t = optional_float(row, ("T_max",), selected_t)
            if abs(row_t - selected_t) > 1.0e-9:
                continue
        state = identify_domain_wall(row, L)
        if state not in DOMAIN_WALL_STATES:
            continue

        delta = finite_float(row, ("Delta_phi_actual", "Delta_phi"), source)
        mean = finite_float(row, (memory_column,), source)
        sem = optional_float(row, (error_column,), 0.0) if error_column else 0.0
        n_completed = int(round(optional_float(row, ("n_completed",), 0.0)))
        key = round(delta, 9)
        if state in grouped.setdefault(key, {}):
            raise ValueError(f"L={L}: duplicate {state} row at Delta_phi={delta}")
        grouped[key][state] = {
            "delta": delta,
            "mean": mean,
            "sem": sem,
            "n_completed": n_completed,
        }

    if not grouped:
        raise ValueError(f"L={L}: no domain-wall data survived the filters.")

    x_values = []
    y_values = []
    sem_values = []
    n_values = []
    raw_rows = []
    for key in sorted(grouped):
        states = grouped[key]
        if set(states) != DOMAIN_WALL_STATES:
            raise ValueError(f"L={L}, Delta_phi={key}: expected exactly left and right domain walls.")
        left = states["domain_wall_left"]
        right = states["domain_wall_right"]
        delta = 0.5 * (left["delta"] + right["delta"])
        memory = 0.5 * (left["mean"] + right["mean"])
        sem = 0.5 * float(np.hypot(left["sem"], right["sem"]))
        n_completed = min(int(left["n_completed"]), int(right["n_completed"]))
        x_values.append(delta)
        y_values.append(memory)
        sem_values.append(sem)
        n_values.append(n_completed)
        raw_rows.append(
            {
                "L": L,
                "Delta_phi": delta,
                "memory_mean": memory,
                "memory_sem": sem,
                "n_completed": n_completed,
                "source_file": str(source.relative_to(ROOT)),
            }
        )

    x = np.asarray(x_values, dtype=float)
    y = np.asarray(y_values, dtype=float)
    yerr = np.asarray(sem_values, dtype=float)
    if len(x) < 5 or not (np.all(np.isfinite(x)) and np.all(np.isfinite(y)) and np.all(np.isfinite(yerr))):
        raise ValueError(f"L={L}: invalid aggregate curve.")

    filter_note = (
        f"T_max={selected_t:g}; state_type/physical bitstrings select domain-wall left/right; arithmetic mean"
        if L in (8, 10)
        else f"T_max={selected_t:g}; state_type=domain_wall_left/right; left/right arithmetic mean"
    )
    return {
        "x": x,
        "y": y,
        "yerr": yerr,
        "n_points": len(x),
        "n_completed": min(n_values),
        "n_completed_values": sorted(set(n_values)),
        "memory_column": memory_column,
        "error_column": error_column or "none",
        "source": source,
        "filter_note": filter_note,
        "raw_rows": raw_rows,
    }


def tanh_model(x, A: float, B: float, delta_c: float, w: float):
    """Tanh crossover model."""

    return A + B * np.tanh((x - delta_c) / w)


def chi_model(x, B: float, delta_c: float, w: float):
    """Absolute analytic derivative of the tanh model."""

    z = np.clip((x - delta_c) / w, -350.0, 350.0)
    return np.abs((B / w) / np.cosh(z) ** 2)


def fit_curve(x, y) -> dict[str, float]:
    """Fit one unweighted tanh crossover curve."""

    y_min = float(np.min(y))
    y_max = float(np.max(y))
    midpoint = 0.5 * (y_min + y_max)
    center0 = float(x[np.argmin(np.abs(y - midpoint))])
    p0 = [midpoint, 0.5 * (y_max - y_min), center0, 0.5]
    params, _ = curve_fit(
        tanh_model,
        x,
        y,
        p0=p0,
        bounds=FIT_BOUNDS,
        maxfev=50000,
    )
    A, B, delta_c, w = map(float, params)
    dense = np.linspace(float(np.min(x)), float(np.max(x)), 5000)
    chi = chi_model(dense, B, delta_c, w)
    peak_index = int(np.argmax(chi))
    return {
        "fit_A": A,
        "fit_B": B,
        "Delta_phi_c": delta_c,
        "fit_w": w,
        "chi_peak_position": float(dense[peak_index]),
        "chi_peak_value": float(chi[peak_index]),
    }


def write_csv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    """Write a plain CSV table."""

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def make_figure(data: dict[int, dict[str, object]], fits: dict[int, dict[str, float]]) -> None:
    """Draw the final memory panel and derivative inset."""

    configure_style()
    fig, ax = plt.subplots(figsize=(7.05, 4.75))
    dense = np.linspace(0.0, 4.0, 1000)

    for L in L_VALUES:
        values = data[L]
        fit = fits[L]
        color = COLORS[L]
        marker = MARKERS[L]
        ax.errorbar(
            values["x"],
            values["y"],
            yerr=values["yerr"],
            fmt=marker,
            ls="none",
            ms=4.7,
            mfc=color,
            mec=color,
            mew=1.15,
            ecolor=color,
            elinewidth=0.8,
            capsize=1.8,
            alpha=0.92,
            zorder=3,
        )
        ax.plot(
            dense,
            tanh_model(dense, fit["fit_A"], fit["fit_B"], fit["Delta_phi_c"], fit["fit_w"]),
            color=color,
            lw=1.85,
            zorder=2,
        )

    ax.set_xlabel(r"$\Delta_\phi$")
    ax.set_ylabel(r"$\langle M \rangle$")
    ax.set_xlim(0.0, 4.05)
    ax.set_xticks([0, 1, 2, 3, 4])
    y_all = np.concatenate([data[L]["y"] for L in L_VALUES])
    y_low = min(-0.035, float(np.min(y_all)) - 0.035)
    y_high = max(0.88, float(np.max(y_all)) + 0.055)
    ax.set_ylim(y_low, y_high)
    ax.grid(False)

    size_handles = [
        Line2D(
            [0],
            [0],
            color=COLORS[L],
            marker=MARKERS[L],
            mfc=COLORS[L],
            mec=COLORS[L],
            mew=1.1,
            lw=1.8,
            label=rf"$L={L}$",
        )
        for L in L_VALUES
    ]
    legend_sizes = ax.legend(
        handles=size_handles,
        ncol=1,
        frameon=False,
        loc="upper left",
        handlelength=2.0,
        borderaxespad=0.65,
        labelspacing=0.42,
        fontsize=10.3,
    )
    ax.add_artist(legend_sizes)

    inset = inset_axes(
        ax,
        width="40%",
        height="40%",
        loc="lower right",
        bbox_to_anchor=(0.0, 0.070, 1.0, 1.0),
        bbox_transform=ax.transAxes,
        borderpad=1.0,
    )
    for L in L_VALUES:
        fit = fits[L]
        chi = chi_model(dense, fit["fit_B"], fit["Delta_phi_c"], fit["fit_w"])
        inset.plot(dense, chi, color=COLORS[L], lw=1.35)
        inset.plot(
            fit["chi_peak_position"],
            fit["chi_peak_value"],
            marker=MARKERS[L],
            ms=3.3,
            color=COLORS[L],
            mec=COLORS[L],
            zorder=4,
        )
    inset.set_xlim(0.0, 4.0)
    inset.set_xticks([0, 2, 4])
    inset.set_xlabel(r"$\Delta_\phi$", fontsize=8.5, labelpad=1.0)
    inset.set_ylabel(r"$|d\langle M\rangle/d\Delta_\phi|$", fontsize=8.5, labelpad=1.5)
    inset.tick_params(axis="both", which="major", labelsize=7.5, length=3.0)
    inset.tick_params(axis="both", which="minor", length=1.8)
    inset.grid(False)

    fig.subplots_adjust(left=0.115, right=0.985, bottom=0.14, top=0.975)
    fig.savefig(FIGURE_PDF)
    plt.close(fig)


def build_report(data: dict[int, dict[str, object]], fits: dict[int, dict[str, float]]) -> str:
    """Build a concise audit report for the final figure."""

    lines = [
        "Final correlated domain-wall memory figure",
        "",
        "Input files and filters",
    ]
    for L in L_VALUES:
        values = data[L]
        lines.extend(
            [
                f"L={L}",
                f"  source: {values['source'].relative_to(ROOT)}",
                f"  filters: {values['filter_note']}",
                f"  memory column: {values['memory_column']}",
                f"  error column: {values['error_column']}",
                f"  n_points: {values['n_points']}",
                f"  n_completed: {values['n_completed']}",
            ]
        )

    lines.extend(["", "Unweighted tanh fit results"])
    for L in L_VALUES:
        fit = fits[L]
        lines.append(
            f"L={L}: Delta_phi_c={fit['Delta_phi_c']:.9g}, "
            f"chi_peak_position={fit['chi_peak_position']:.9g}, "
            f"chi_peak_value={fit['chi_peak_value']:.9g}"
        )

    lines.extend(
        [
            "",
            "Notes",
            "- The plotted memory is the arithmetic mean of domain_wall_left and domain_wall_right.",
            "- The displayed SEM is sqrt(sem_left^2 + sem_right^2) / 2.",
            "- Error bars are visual only; curve_fit is unweighted.",
            "- Delta_phi_actual is used numerically and displayed as Delta_phi.",
            "- Input CSV files were read only and were not modified.",
        ]
    )
    return "\n".join(lines) + "\n"


def main() -> None:
    """Load, validate, fit, plot, and report."""

    data: dict[int, dict[str, object]] = {}
    fits: dict[int, dict[str, float]] = {}
    for L in L_VALUES:
        data[L] = load_size(L)
        fits[L] = fit_curve(data[L]["x"], data[L]["y"])

    raw_rows = [row for L in L_VALUES for row in data[L]["raw_rows"]]
    if WRITE_PROCESSED_CSVS:
        write_csv(
            RAW_VALUES_CSV,
            raw_rows,
            ["L", "Delta_phi", "memory_mean", "memory_sem", "n_completed", "source_file"],
        )

    fit_rows = []
    for L in L_VALUES:
        values = data[L]
        fit = fits[L]
        fit_rows.append(
            {
                "L": L,
                "n_points": values["n_points"],
                "n_completed": values["n_completed"],
                "delta_min": float(np.min(values["x"])),
                "delta_max": float(np.max(values["x"])),
                "Delta_phi_c": fit["Delta_phi_c"],
                "chi_peak_position": fit["chi_peak_position"],
                "chi_peak_value": fit["chi_peak_value"],
                "fit_A": fit["fit_A"],
                "fit_B": fit["fit_B"],
                "fit_w": fit["fit_w"],
                "source_csv": str(values["source"].relative_to(ROOT)),
            }
        )
    if WRITE_PROCESSED_CSVS:
        write_csv(
            FIT_SUMMARY_CSV,
            fit_rows,
            [
                "L",
                "n_points",
                "n_completed",
                "delta_min",
                "delta_max",
                "Delta_phi_c",
                "chi_peak_position",
                "chi_peak_value",
                "fit_A",
                "fit_B",
                "fit_w",
                "source_csv",
            ],
        )

    make_figure(data, fits)
    print(f"ROOT: {ROOT}")
    print("\nInput validation:")
    print("L  n_points  n_completed  Delta range       memory column                    error column")
    for L in L_VALUES:
        values = data[L]
        print(
            f"{L:>2} {int(values['n_points']):>9} {int(values['n_completed']):>12} "
            f"[{np.min(values['x']):.6f}, {np.max(values['x']):.6f}]  "
            f"{values['memory_column']:<32} {values['error_column']}"
        )
        print(f"   source: {values['source'].relative_to(ROOT)}")
        print(f"   filters: {values['filter_note']}")

    print("\nUnweighted tanh fits:")
    print("L  Delta_phi_c  chi_peak_position  chi_peak_value")
    for L in L_VALUES:
        fit = fits[L]
        print(
            f"{L:>2} {fit['Delta_phi_c']:>12.7f} "
            f"{fit['chi_peak_position']:>18.7f} {fit['chi_peak_value']:>15.7f}"
        )

    print("\nFiles written:")
    for path in (FIGURE_PDF,):
        print(f"- {path.name}")
    print("\nAll five sizes were loaded. Input CSV files were not modified.")


if __name__ == "__main__":
    main()
