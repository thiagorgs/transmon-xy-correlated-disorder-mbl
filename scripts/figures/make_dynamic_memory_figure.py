"""Reproduce the final-time dynamic-memory panels from processed CSV data.

The plotted observable is evaluated at t = 320 ns. The script performs no
simulation and no fitting; it reads the canonical points and saved fit curves.
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


ROOT = Path(__file__).resolve().parents[2]
L_VALUES = (8, 10, 12, 14, 16)
T_FINAL_NS = 320.0

POINTS_CSV = ROOT / "data" / "processed" / "dynamics" / "final_time_memory.csv"
FIT_CSV = ROOT / "data" / "processed" / "fits" / "dynamic_final_time_tanh_fit_curves.csv"
DERIVATIVE_CSV = ROOT / "data" / "processed" / "fits" / "dynamic_final_time_tanh_derivative_curves.csv"
PARAMETERS_CSV = ROOT / "data" / "processed" / "fits" / "dynamic_final_time_tanh_parameters.csv"

# Reproducible preview generated from the canonical final-time tables.
OUTPUT_PDF = ROOT / "figures" / "main" / "Fig1_dynamic_memory_final_time_from_script.pdf"
FINAL_FIGURE_PDF = ROOT / "figures" / "main" / "Fig1_dynamic_memory_correlated.pdf"

COLORS = {
    8: "#1f77b4",
    10: "#e68613",
    12: "#2ca02c",
    14: "#d62728",
    16: "#7851a9",
}
MARKERS = {8: "o", 10: "s", 12: "^", 14: "D", 16: "v"}


def read_csv(path: Path) -> list[dict[str, str]]:
    """Read a processed CSV and require at least one data row."""

    if not path.exists():
        raise FileNotFoundError(f"Missing processed input: {path.relative_to(ROOT)}")
    with path.open("r", newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise ValueError(f"No rows in {path.relative_to(ROOT)}")
    return rows


def group_numeric(rows: list[dict[str, str]], x_name: str, y_names: tuple[str, ...]):
    """Group numeric columns by system size and sort each curve by x."""

    grouped: dict[int, list[tuple[float, ...]]] = {}
    for row in rows:
        L = int(row["L"])
        values = (float(row[x_name]), *(float(row[name]) for name in y_names))
        if not np.all(np.isfinite(values)):
            raise ValueError(f"Non-finite value for L={L} in column set {(x_name, *y_names)}")
        grouped.setdefault(L, []).append(values)
    return {
        L: np.asarray(sorted(values, key=lambda item: item[0]), dtype=float)
        for L, values in grouped.items()
    }


def load_inputs():
    """Load and validate the canonical final-time plotting tables."""

    point_rows = read_csv(POINTS_CSV)
    fit_rows = read_csv(FIT_CSV)
    derivative_rows = read_csv(DERIVATIVE_CSV)
    parameter_rows = read_csv(PARAMETERS_CSV)

    required_point_columns = {
        "L", "Delta_phi_actual", "M_mean", "M_sem", "M_std", "n_pairs", "t_final_ns"
    }
    if not required_point_columns.issubset(point_rows[0]):
        missing = sorted(required_point_columns.difference(point_rows[0]))
        raise ValueError(f"Missing canonical point columns: {missing}")

    expected_pairs = {8: 1000, 10: 1000, 12: 1000, 14: 500, 16: 500}
    for row in point_rows:
        L = int(row["L"])
        if abs(float(row["t_final_ns"]) - T_FINAL_NS) > 1.0e-12:
            raise ValueError(f"L={L}: expected t_final_ns={T_FINAL_NS:g}")
        if int(row["n_pairs"]) != expected_pairs[L]:
            raise ValueError(f"L={L}: expected n_pairs={expected_pairs[L]}")

    points = group_numeric(point_rows, "Delta_phi_actual", ("M_mean", "M_sem"))
    fits = group_numeric(fit_rows, "Delta_phi_grid", ("M_fit",))
    derivatives = group_numeric(derivative_rows, "Delta_phi_grid", ("chi_M",))
    parameters = {int(row["L"]): row for row in parameter_rows}

    for L in L_VALUES:
        if L not in points or L not in fits or L not in derivatives or L not in parameters:
            raise ValueError(f"Missing final-time data for L={L}")
        if len(points[L]) != 8:
            raise ValueError(f"L={L}: expected 8 disorder points, found {len(points[L])}")
        if len(fits[L]) != len(derivatives[L]):
            raise ValueError(f"L={L}: fit and derivative grids differ in length")
        if not np.allclose(fits[L][:, 0], derivatives[L][:, 0], rtol=0.0, atol=1.0e-14):
            raise ValueError(f"L={L}: fit and derivative grids do not match")

    return points, fits, derivatives, parameters


def configure_style() -> None:
    """Apply the repository's compact APS-like style."""

    plt.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "font.family": "serif",
            "mathtext.fontset": "stix",
            "font.size": 10.0,
            "axes.labelsize": 11.5,
            "legend.fontsize": 9.2,
            "xtick.labelsize": 9.3,
            "ytick.labelsize": 9.3,
            "axes.linewidth": 0.95,
            "lines.linewidth": 1.75,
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


def make_figure(points, fits, derivatives, parameters) -> None:
    """Draw memory and absolute-response panels using saved fit arrays."""

    configure_style()
    fig, axes = plt.subplots(1, 2, figsize=(7.05, 3.25), sharex=True)

    for L in L_VALUES:
        color = COLORS[L]
        marker = MARKERS[L]
        axes[0].errorbar(
            points[L][:, 0],
            points[L][:, 1],
            yerr=points[L][:, 2],
            fmt=marker,
            ls="none",
            ms=4.2,
            mfc=color,
            mec=color,
            mew=0.9,
            ecolor=color,
            elinewidth=0.75,
            capsize=1.7,
            alpha=0.94,
            zorder=3,
        )
        axes[0].plot(fits[L][:, 0], fits[L][:, 1], color=color, lw=1.75, zorder=2)
        axes[1].plot(derivatives[L][:, 0], derivatives[L][:, 1], color=color, lw=1.75)
        axes[1].plot(
            float(parameters[L]["Delta_phi_star"]),
            float(parameters[L]["chi_M_max"]),
            marker=marker,
            ms=4.0,
            mfc=color,
            mec="black",
            mew=0.45,
            ls="none",
            zorder=4,
        )

    axes[0].set_ylabel(r"$\langle M\rangle$")
    axes[1].set_ylabel(r"$|d\langle M\rangle/d\Delta_\phi|$")
    for label, ax in zip(("(a)", "(b)"), axes):
        ax.set_xlabel(r"$\Delta_\phi$")
        ax.set_xlim(0.0, 4.05)
        ax.set_xticks([0, 1, 2, 3, 4])
        ax.grid(False)
        ax.text(-0.14, 1.035, label, transform=ax.transAxes, fontweight="bold", va="bottom")

    handles = [
        Line2D(
            [0], [0], color=COLORS[L], marker=MARKERS[L], mfc=COLORS[L], mec=COLORS[L],
            lw=1.7, ms=4.2, label=rf"$L={L}$"
        )
        for L in L_VALUES
    ]
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.52, 1.01),
        ncol=5,
        frameon=False,
        handlelength=1.7,
        columnspacing=1.05,
        handletextpad=0.4,
    )
    fig.subplots_adjust(left=0.095, right=0.99, bottom=0.16, top=0.84, wspace=0.28)
    OUTPUT_PDF.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUTPUT_PDF)
    plt.close(fig)


def main() -> None:
    points, fits, derivatives, parameters = load_inputs()
    make_figure(points, fits, derivatives, parameters)

    print(f"Final-time observable: t = {T_FINAL_NS:g} ns")
    print("No temporal averaging is used.")
    print(f"Figure written: {OUTPUT_PDF.relative_to(ROOT)}")
    print(f"Final external PDF to replace it: {FINAL_FIGURE_PDF.relative_to(ROOT)}")
    print("L  Delta_phi_star  chi_M_max")
    for L in L_VALUES:
        row = parameters[L]
        print(f"{L:>2} {float(row['Delta_phi_star']):>16.9f} {float(row['chi_M_max']):>11.9f}")


if __name__ == "__main__":
    main()
