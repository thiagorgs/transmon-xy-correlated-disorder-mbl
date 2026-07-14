#!/usr/bin/env python
"""Make paper-ready figures for finite-size pseudocritical peak analysis.

This script does not perform finite-size collapse.  It visualizes finite-L
pseudocritical peak positions, Delta_phi_star(L), extracted from maxima of
static entropy fluctuations and dynamic response curves.
"""

from __future__ import annotations

import argparse
import csv
import shutil
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from finite_size_peak_analysis import discover_static, discover_dynamic


COLORS = {
    8: "#1f77b4",
    10: "#ff7f0e",
    12: "#2ca02c",
    14: "#d62728",
    16: "#9467bd",
}
MARKERS = {
    8: "o",
    10: "s",
    12: "^",
    14: "D",
    16: "v",
}


def configure_style():
    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "dejavuserif",
            "font.size": 9.5,
            "axes.labelsize": 10.5,
            "legend.fontsize": 7.6,
            "xtick.labelsize": 8.8,
            "ytick.labelsize": 8.8,
            "axes.linewidth": 0.9,
            "lines.linewidth": 1.45,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
            "savefig.bbox": "tight",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def read_csv_dicts(path: Path) -> List[dict]:
    with path.open("r", newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: List[dict], fields: List[str]):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def savefig(fig, path_no_ext: Path):
    for ext in ["pdf", "png"]:
        fig.savefig(path_no_ext.with_suffix("." + ext), dpi=300)
    plt.close(fig)


def peak_lookup(summary_rows: List[dict]) -> Dict[tuple, dict]:
    return {(r["observable"], int(r["L"])): r for r in summary_rows}


def add_crossover_band(ax, lo: float, hi: float, label: Optional[str] = None):
    ax.axvspan(lo, hi, color="0.72", alpha=0.20, lw=0, zorder=0)
    if label:
        y0, y1 = ax.get_ylim()
        ax.text(
            0.5 * (lo + hi),
            y0 + 0.94 * (y1 - y0),
            label,
            ha="center",
            va="top",
            fontsize=7.2,
            color="0.25",
        )


def add_crossover_band_refined(ax, lo: float, hi: float):
    ax.axvspan(lo, hi, color="0.68", alpha=0.105, lw=0, zorder=0)


def plot_curve_with_peaks(ax, curves, peaks, observable, ylabel, band, band_label=False):
    for L, curve in sorted(curves.items()):
        color = COLORS.get(L)
        ax.plot(
            curve.delta,
            curve.q,
            marker=MARKERS.get(L, "o"),
            ms=3.4,
            lw=1.35,
            color=color,
            label=rf"$L={L}$",
            zorder=2,
        )
        p = peaks.get((observable, L))
        if p:
            ax.plot(
                float(p["Delta_phi_star_primary"]),
                float(p["Q_star_primary"]),
                marker="*",
                ms=8.2,
                color=color,
                mec="black",
                mew=0.45,
                zorder=4,
            )
    ax.set_xlabel(r"$\Delta_\phi$")
    ax.set_ylabel(ylabel)
    add_crossover_band(ax, band[0], band[1], r"$2.0\leq\Delta_\phi\leq2.5$" if band_label else None)
    ax.legend(frameon=False, ncol=2)


def plot_curve_with_peaks_refined(ax, curves, peaks, observable, ylabel, band, legend_ncol):
    add_crossover_band_refined(ax, band[0], band[1])
    for L, curve in sorted(curves.items()):
        color = COLORS.get(L)
        ax.plot(
            curve.delta,
            curve.q,
            marker=MARKERS.get(L, "o"),
            ms=3.1,
            lw=1.35,
            color=color,
            label=rf"$L={L}$",
            zorder=2,
        )
        p = peaks.get((observable, L))
        if p:
            ax.plot(
                float(p["Delta_phi_star_primary"]),
                float(p["Q_star_primary"]),
                marker="*",
                ms=6.9,
                color=color,
                mec="black",
                mew=0.35,
                linestyle="None",
                zorder=4,
            )
    ax.set_xlabel(r"$\Delta_\phi$")
    ax.set_ylabel(ylabel)
    ax.legend(
        frameon=False,
        ncol=legend_ncol,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.02),
        borderaxespad=0.0,
        handlelength=1.45,
        columnspacing=0.9,
        handletextpad=0.35,
    )


def make_main_figure(curves_by_obs, peaks, outdir, band):
    configure_style()
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.95))
    plot_curve_with_peaks(
        axes[0],
        curves_by_obs["static_VarS2"],
        peaks,
        "static_VarS2",
        r"$\mathrm{Var}(S_2)$",
        band,
        band_label=True,
    )
    plot_curve_with_peaks(
        axes[1],
        curves_by_obs["dynamic_abs_dM_tanh_derivative"],
        peaks,
        "dynamic_abs_dM_tanh_derivative",
        r"$|dM/d\Delta_\phi|$",
        band,
        band_label=True,
    )
    for label, ax in zip(["(a)", "(b)"], axes):
        ax.text(-0.16, 1.05, label, transform=ax.transAxes, fontweight="bold", va="bottom")
    fig.subplots_adjust(left=0.085, right=0.99, bottom=0.19, top=0.94, wspace=0.28)
    savefig(fig, outdir / "finite_size_pseudocritical_main_2panel")


def make_refined_2column(curves_by_obs, peaks, outdir, band):
    configure_style()
    fig, axes = plt.subplots(1, 2, figsize=(7.05, 3.08))
    plot_curve_with_peaks_refined(
        axes[0],
        curves_by_obs["static_VarS2"],
        peaks,
        "static_VarS2",
        r"$\mathrm{Var}(S_2)$",
        band,
        legend_ncol=4,
    )
    plot_curve_with_peaks_refined(
        axes[1],
        curves_by_obs["dynamic_abs_dM_tanh_derivative"],
        peaks,
        "dynamic_abs_dM_tanh_derivative",
        r"$|d\langle M\rangle/d\Delta_\phi|$",
        band,
        legend_ncol=5,
    )
    for label, ax in zip(["(a)", "(b)"], axes):
        ax.text(-0.15, 1.14, label, transform=ax.transAxes, fontweight="bold", va="bottom")
    fig.subplots_adjust(left=0.088, right=0.992, bottom=0.18, top=0.82, wspace=0.30)
    savefig(fig, outdir / "finite_size_pseudocritical_main_2column_refined")


def make_single_column_main(curves_by_obs, peaks, outdir, band):
    configure_style()
    fig, axes = plt.subplots(2, 1, figsize=(3.55, 5.45), sharex=False)
    plot_curve_with_peaks(
        axes[0],
        curves_by_obs["static_VarS2"],
        peaks,
        "static_VarS2",
        r"$\mathrm{Var}(S_2)$",
        band,
        band_label=False,
    )
    plot_curve_with_peaks(
        axes[1],
        curves_by_obs["dynamic_abs_dM_tanh_derivative"],
        peaks,
        "dynamic_abs_dM_tanh_derivative",
        r"$|dM/d\Delta_\phi|$",
        band,
        band_label=False,
    )
    for label, ax in zip(["(a)", "(b)"], axes):
        ax.text(-0.18, 1.04, label, transform=ax.transAxes, fontweight="bold", va="bottom")
    fig.subplots_adjust(left=0.18, right=0.98, bottom=0.09, top=0.98, hspace=0.33)
    savefig(fig, outdir / "finite_size_pseudocritical_main_single_column")


def make_refined_single_column(curves_by_obs, peaks, outdir, band):
    configure_style()
    fig, axes = plt.subplots(2, 1, figsize=(3.56, 5.75), sharex=False)
    plot_curve_with_peaks_refined(
        axes[0],
        curves_by_obs["static_VarS2"],
        peaks,
        "static_VarS2",
        r"$\mathrm{Var}(S_2)$",
        band,
        legend_ncol=4,
    )
    plot_curve_with_peaks_refined(
        axes[1],
        curves_by_obs["dynamic_abs_dM_tanh_derivative"],
        peaks,
        "dynamic_abs_dM_tanh_derivative",
        r"$|d\langle M\rangle/d\Delta_\phi|$",
        band,
        legend_ncol=3,
    )
    for label, ax in zip(["(a)", "(b)"], axes):
        ax.text(-0.18, 1.13, label, transform=ax.transAxes, fontweight="bold", va="bottom")
    fig.subplots_adjust(left=0.19, right=0.985, bottom=0.085, top=0.93, hspace=0.50)
    savefig(fig, outdir / "finite_size_pseudocritical_main_single_column_refined")


def make_supplement_varsvn(curves_by_obs, peaks, outdir, band):
    configure_style()
    fig, ax = plt.subplots(figsize=(4.0, 3.0))
    plot_curve_with_peaks(
        ax,
        curves_by_obs["static_VarSvN"],
        peaks,
        "static_VarSvN",
        r"$\mathrm{Var}(S_{\mathrm{vN}})$",
        band,
        band_label=True,
    )
    savefig(fig, outdir / "supplement_static_VarSvN_with_peaks")


def make_dynamic_raw_vs_tanh(curves_by_obs, peaks, outdir, band):
    configure_style()
    raw = curves_by_obs["dynamic_abs_dM_raw_gradient"]
    tanh = curves_by_obs["dynamic_abs_dM_tanh_derivative"]
    fig, ax = plt.subplots(figsize=(5.0, 3.35))
    add_crossover_band(ax, band[0], band[1])
    for L in sorted(tanh):
        color = COLORS.get(L)
        if L in raw:
            ax.plot(raw[L].delta, raw[L].q, marker=MARKERS.get(L, "o"), ms=2.8, lw=0.95, color=color, alpha=0.42)
        ax.plot(tanh[L].delta, tanh[L].q, lw=1.55, color=color, label=rf"$L={L}$")
        p = peaks.get(("dynamic_abs_dM_tanh_derivative", L))
        if p:
            ax.plot(float(p["Delta_phi_star_primary"]), float(p["Q_star_primary"]), "*", ms=7.5, color=color, mec="black", mew=0.4)
    ax.set_xlabel(r"$\Delta_\phi$")
    ax.set_ylabel(r"$|dM/d\Delta_\phi|$")
    ax.text(0.03, 0.94, "thin/markers: raw gradient\nsolid: tanh derivative", transform=ax.transAxes, va="top", fontsize=7.2)
    ax.legend(frameon=False, ncol=2)
    savefig(fig, outdir / "supplement_dynamic_raw_gradient_vs_tanh_derivative")


def make_peak_drift_plots(summary_rows, outdir):
    configure_style()
    selected = [
        ("static_VarS2", r"$\mathrm{Var}(S_2)$", "#1f77b4", "o"),
        ("static_VarSvN", r"$\mathrm{Var}(S_{\mathrm{vN}})$", "#ff7f0e", "s"),
        ("dynamic_abs_dM_tanh_derivative", r"dynamic tanh", "#2ca02c", "^"),
        ("dynamic_abs_dM_raw_gradient", r"dynamic raw", "#d62728", "D"),
    ]
    fig, ax = plt.subplots(figsize=(4.6, 3.35))
    for obs, label, color, marker in selected:
        rows = sorted([r for r in summary_rows if r["observable"] == obs], key=lambda r: int(r["L"]))
        if not rows:
            continue
        L = np.array([int(r["L"]) for r in rows], dtype=float)
        y = np.array([float(r["Delta_phi_star_primary"]) for r in rows], dtype=float)
        disp = np.array([float(r["method_dispersion"]) for r in rows], dtype=float)
        ax.errorbar(1 / L, y, yerr=disp, fmt=marker + "-", color=color, ms=4.2, lw=1.2, capsize=2, label=label)
    ax.set_xlabel(r"$1/L$")
    ax.set_ylabel(r"$\Delta_\phi^\star(L)$")
    ax.legend(frameon=False, fontsize=7.2)
    savefig(fig, outdir / "supplement_peak_drift_comparison")

    for obs, label, color, marker in selected:
        rows = sorted([r for r in summary_rows if r["observable"] == obs], key=lambda r: int(r["L"]))
        if not rows:
            continue
        fig, ax = plt.subplots(figsize=(3.8, 2.9))
        L = np.array([int(r["L"]) for r in rows], dtype=float)
        y = np.array([float(r["Delta_phi_star_primary"]) for r in rows], dtype=float)
        disp = np.array([float(r["method_dispersion"]) for r in rows], dtype=float)
        ax.errorbar(1 / L, y, yerr=disp, fmt=marker + "-", color=color, ms=4.4, lw=1.2, capsize=2)
        ax.set_xlabel(r"$1/L$")
        ax.set_ylabel(r"$\Delta_\phi^\star(L)$")
        ax.text(0.04, 0.94, label, transform=ax.transAxes, va="top", fontsize=8)
        savefig(fig, outdir / f"supplement_peak_drift_{obs}")


def make_table(summary_rows, outdir):
    rows = []
    for r in summary_rows:
        rows.append(
            {
                "observable": r["observable"],
                "L": r["L"],
                "Delta_phi_star": f"{float(r['Delta_phi_star_primary']):.12g}",
                "method": r["primary_method"],
                "method_dispersion": f"{float(r['method_dispersion']):.12g}",
                "Q_max": f"{float(r['Q_star_primary']):.12g}",
            }
        )
    write_csv(
        outdir / "finite_size_pseudocritical_points_table.csv",
        rows,
        ["observable", "L", "Delta_phi_star", "method", "method_dispersion", "Q_max"],
    )


def load_peak_summary(root: Path, peak_dir: Path) -> List[dict]:
    full_summary = peak_dir / "peak_positions_summary_by_L.csv"
    if full_summary.exists():
        return read_csv_dicts(full_summary)

    compact = root / "data" / "processed" / "finite_size" / "finite_size_pseudocritical_points_table.csv"
    if not compact.exists():
        raise FileNotFoundError(
            "No finite-size peak summary found. Expected either "
            f"{full_summary} or {compact}."
        )
    rows = []
    for row in read_csv_dicts(compact):
        rows.append(
            {
                "observable": row["observable"],
                "source_type": "static" if row["observable"].startswith("static") else "dynamic",
                "L": row["L"],
                "primary_method": row.get("method", "processed_peak_table"),
                "Delta_phi_star_primary": row["Delta_phi_star"],
                "Q_star_primary": row["Q_max"],
                "Delta_phi_star_std": row.get("method_dispersion", "0"),
                "method_dispersion": row.get("method_dispersion", "0"),
            }
        )
    return rows


def copy_collapse_diagnostics(root: Path, outdir: Path):
    dest = outdir / "supplementary_collapse_diagnostic"
    dest.mkdir(exist_ok=True)
    src = root / "finite_size_collapse_robustness_results" / "selected_plots"
    if src.exists():
        for path in src.glob("*_collapsed.pdf"):
            shutil.copy2(path, dest / path.name)
    note = (
        "# Supplementary collapse diagnostics\n\n"
        "These figures are diagnostic only. The finite-size collapse attempts were not robust enough "
        "to use as the main evidence for a thermodynamic critical point. The paper-ready analysis "
        "therefore uses finite-L peak positions instead.\n"
    )
    (dest / "README.md").write_text(note, encoding="utf-8")


def write_interpretation(outdir: Path):
    text = """# Finite-Size Peak Interpretation

## Short interpretation

The finite-size collapse inspired by Kjall et al. was attempted, but it is not robust for the accessible sizes.  The more transparent diagnostic is therefore the finite-L pseudocritical point

`Delta_phi_star(L) = argmax Q(L, Delta_phi)`.

For the static data, the peaks of `Var(S2)` and `Var(SvN)` lie broadly in the crossover region, with strong finite-size and observable dependence.  For the dynamic data, the preferred tanh-derivative response has a peak that grows and drifts upward with L; the finite-L peaks approach the crossover window from below, while simple drift estimates enter the `Delta_phi ~ 2.0-2.5` range.  Taken together, these data support a broad crossover/localization window, but they do not justify quoting a precise thermodynamic critical point.

## Suggested main-text paragraph

We attempted a Kjall-type finite-size scaling collapse of the entropy fluctuations and dynamic response, but the collapse was not robust over the accessible sizes, observables, and normalization choices.  We therefore use the finite-size maxima as transparent pseudocritical indicators, defining `Delta_phi_star(L)` from the maximum of each response curve.  The static entropy fluctuations peak in an approximate crossover/localization window `Delta_phi ~ 2.0-2.5`, while the dynamic-response maxima drift to larger disorder with increasing L and approach this region from below.  This supports a broad finite-size crossover regime, rather than a precise thermodynamic critical point.

## Suggested main-figure caption

Finite-size pseudocritical indicators for the correlated-disorder transmon/XY model.  (a) Variance of the Renyi-2 entropy as a function of disorder for `L=8,10,12,14`; star markers identify the finite-size maxima `Delta_phi_star(L)`.  (b) Dynamic response `|d<M>/dDelta_phi|`, obtained from the analytic derivative of the tanh fit to the late-time domain-wall memory, for `L=8,10,12,14,16`; stars again mark the finite-size maxima.  The shaded band denotes the approximate crossover/static-peak region, `2.0 <= Delta_phi <= 2.5`.  The dynamic maxima move to larger `Delta_phi` as L increases and approach this window from below.  These maxima are used as finite-size pseudocritical indicators, not as an extraction of a precise thermodynamic critical point.

## Suggested supplement text

We also attempted finite-size scaling collapses of the form `Q(L, Delta_phi)=g(L)f[(Delta_phi-Delta_phi_c)L^b]`, including several choices of `g(L)` and several size subsets.  The resulting collapses were partial and sensitive to peak normalization and to the inclusion of the smallest size.  We therefore report the collapse only as a diagnostic and use the raw finite-size peak positions as the main crossover estimator.
"""
    (outdir / "finite_size_peak_interpretation_for_paper.md").write_text(text, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", default=".")
    parser.add_argument("--peak-results", default="finite_size_peak_analysis_results")
    parser.add_argument("--output", default="figures/supplement")
    parser.add_argument("--band", nargs=2, type=float, default=[2.0, 2.5])
    args = parser.parse_args()

    root = Path(args.data_root).resolve()
    peak_dir = root / args.peak_results
    outdir = (root / args.output).resolve() if not Path(args.output).is_absolute() else Path(args.output).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "supplement").mkdir()

    audit: List[dict] = []
    curves_by_obs = {}
    curves_by_obs.update(discover_static(root, audit))
    curves_by_obs.update(discover_dynamic(root, audit))

    summary_rows = load_peak_summary(root, peak_dir)
    peaks = peak_lookup(summary_rows)

    make_main_figure(curves_by_obs, peaks, outdir, tuple(args.band))
    make_single_column_main(curves_by_obs, peaks, outdir, tuple(args.band))
    make_refined_2column(curves_by_obs, peaks, outdir, tuple(args.band))
    make_refined_single_column(curves_by_obs, peaks, outdir, tuple(args.band))
    make_supplement_varsvn(curves_by_obs, peaks, outdir / "supplement", tuple(args.band))
    make_dynamic_raw_vs_tanh(curves_by_obs, peaks, outdir / "supplement", tuple(args.band))
    make_peak_drift_plots(summary_rows, outdir / "supplement")
    make_table(summary_rows, outdir)
    copy_collapse_diagnostics(root, outdir)
    write_interpretation(outdir)

    print(f"Output written to {outdir}")
    print("Main figures:")
    for p in sorted(outdir.glob("finite_size_pseudocritical_main*.pdf")):
        print(" ", p.name)
    print("Table:", (outdir / "finite_size_pseudocritical_points_table.csv").name)
    print("Interpretation:", (outdir / "finite_size_peak_interpretation_for_paper.md").name)


if __name__ == "__main__":
    main()
