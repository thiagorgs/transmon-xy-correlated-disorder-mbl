#!/usr/bin/env python
"""Audit finite-size pseudocritical peak positions.

This third analysis pass is centered on

    Delta_phi_star(L) = argmax_Delta_phi Q(L, Delta_phi),

with Q = Var(S2), Var(SvN), sqrt-variants, and dynamic |d<M>/dDelta_phi|.
It does not attempt to prove a finite-size collapse.  It audits the columns,
extracts peaks by several methods, estimates method dispersion, and fits simple
finite-size drifts for discussion.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.interpolate import UnivariateSpline
from scipy.optimize import curve_fit

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


AXIS_PRIORITY = [
    "Delta_phi_actual",
    "delta_phi_actual",
    "Delta_phi",
    "delta_phi",
    "Delta_phi_target",
    "delta_phi_target",
]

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


@dataclass
class Curve:
    observable: str
    label: str
    source_type: str
    L: int
    delta: np.ndarray
    q: np.ndarray
    err: Optional[np.ndarray]
    source_file: str
    x_column: str
    q_column: str
    notes: str = ""
    tanh_params: Optional[dict] = None


def read_csv(path: Path) -> Tuple[List[str], List[dict]]:
    with path.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        return list(reader.fieldnames or []), list(reader)


def fnum(value) -> float:
    try:
        text = str(value).strip()
        return float(text) if text else float("nan")
    except Exception:
        return float("nan")


def choose_axis(columns: Sequence[str]) -> Optional[str]:
    for col in AXIS_PRIORITY:
        if col in columns:
            return col
    lower = {c.lower(): c for c in columns}
    for col in AXIS_PRIORITY:
        if col.lower() in lower:
            return lower[col.lower()]
    return None


def numeric(rows: Sequence[dict], col: str) -> np.ndarray:
    return np.array([fnum(r.get(col)) for r in rows], dtype=float)


def clean_sort_unique(delta, q, err=None):
    mask = np.isfinite(delta) & np.isfinite(q)
    delta = np.asarray(delta)[mask]
    q = np.asarray(q)[mask]
    err = np.asarray(err)[mask] if err is not None else None
    order = np.argsort(delta)
    delta, q = delta[order], q[order]
    err = err[order] if err is not None else None
    keys = np.round(delta, 10)
    out_x, out_y, out_e = [], [], []
    for key in np.unique(keys):
        m = keys == key
        out_x.append(float(np.mean(delta[m])))
        out_y.append(float(np.mean(q[m])))
        if err is not None and np.any(np.isfinite(err[m])):
            vals = err[m]
            vals = vals[np.isfinite(vals)]
            out_e.append(float(np.sqrt(np.sum(vals**2)) / max(len(vals), 1)))
    e_arr = np.array(out_e, dtype=float) if err is not None and len(out_e) == len(out_x) else None
    return np.array(out_x), np.array(out_y), e_arr


def grid_stats(delta: np.ndarray) -> dict:
    d = np.diff(np.sort(delta))
    d = d[np.isfinite(d)]
    if len(d) == 0:
        return {"mean_spacing": float("nan"), "is_uniform": False, "spacing_ratio": float("nan")}
    mean = float(np.mean(d))
    ratio = float(np.max(d) / np.min(d)) if np.min(d) > 0 else float("inf")
    return {"mean_spacing": mean, "is_uniform": bool(ratio < 1.05), "spacing_ratio": ratio}


def configure_style():
    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "dejavuserif",
            "font.size": 10,
            "axes.labelsize": 11,
            "legend.fontsize": 8,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "axes.linewidth": 0.9,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
            "savefig.bbox": "tight",
        }
    )


def discover_static(root: Path, audit: List[dict]) -> Dict[str, Dict[int, Curve]]:
    paths = sorted((root / "data" / "processed" / "static").glob("L*_static_summary.csv"))
    out: Dict[str, Dict[int, Curve]] = {
        "static_VarS2": {},
        "static_VarSvN": {},
        "static_stdS2": {},
        "static_stdSvN": {},
    }
    labels = {
        "static_VarS2": r"Var$(S_2)$",
        "static_VarSvN": r"Var$(S_{\mathrm{vN}})$",
        "static_stdS2": r"std$(S_2)$",
        "static_stdSvN": r"std$(S_{\mathrm{vN}})$",
    }
    for path in paths:
        cols, rows = read_csv(path)
        axis = choose_axis(cols)
        L = int(round(fnum(rows[0].get("L")))) if rows and "L" in cols else int(path.parent.name[1:])
        obs_candidates = [c for c in cols if any(k in c.lower() for k in ["s2", "svn", "variance", "var", "std", "sem"])]
        audit_row = {
            "file": str(path.relative_to(root)),
            "source_type": "static",
            "L": L,
            "n_rows": len(rows),
            "x_column": axis,
            "columns": cols,
            "observable_candidates": obs_candidates,
            "chosen_observables": ["S2_var", "SvN_var"],
        }
        if axis:
            delta = numeric(rows, axis)
            audit_row.update(
                {
                    "n_delta_points": int(np.sum(np.isfinite(delta))),
                    "delta_min": float(np.nanmin(delta)),
                    "delta_max": float(np.nanmax(delta)),
                    **grid_stats(delta[np.isfinite(delta)]),
                }
            )
            for other in ["Delta_phi", "Delta_phi_actual", "Delta_phi_target"]:
                if other in cols and other != axis:
                    vals = numeric(rows, other)
                    audit_row[f"max_abs_{axis}_minus_{other}"] = float(np.nanmax(np.abs(delta - vals)))
        audit.append(audit_row)
        if not axis:
            continue
        delta = numeric(rows, axis)
        if "S2_var" in cols:
            q = numeric(rows, "S2_var")
            x, y, e = clean_sort_unique(delta, q)
            out["static_VarS2"][L] = Curve("static_VarS2", labels["static_VarS2"], "static", L, x, y, e, str(path), axis, "S2_var")
            out["static_stdS2"][L] = Curve("static_stdS2", labels["static_stdS2"], "static", L, x, np.sqrt(np.clip(y, 0, None)), None, str(path), axis, "sqrt(S2_var)")
        if "SvN_var" in cols:
            q = numeric(rows, "SvN_var")
            x, y, e = clean_sort_unique(delta, q)
            out["static_VarSvN"][L] = Curve("static_VarSvN", labels["static_VarSvN"], "static", L, x, y, e, str(path), axis, "SvN_var")
            out["static_stdSvN"][L] = Curve("static_stdSvN", labels["static_stdSvN"], "static", L, x, np.sqrt(np.clip(y, 0, None)), None, str(path), axis, "sqrt(SvN_var)")
    return {k: v for k, v in out.items() if len(v) >= 3}


def tanh_derivative(delta: np.ndarray, A: float, B: float, dc: float, w: float) -> np.ndarray:
    z = (delta - dc) / w
    return np.abs(B / w) / (np.cosh(z) ** 2)


def discover_dynamic(root: Path, audit: List[dict]) -> Dict[str, Dict[int, Curve]]:
    out: Dict[str, Dict[int, Curve]] = {"dynamic_abs_dM_raw_gradient": {}, "dynamic_abs_dM_tanh_derivative": {}}
    raw = root / "data" / "processed" / "fits" / "dynamic_memory_plot_data.csv"
    fit = root / "data" / "processed" / "fits" / "dynamic_memory_fit_summary.csv"
    if not raw.exists():
        return out
    cols, rows = read_csv(raw)
    axis = "Delta_phi" if "Delta_phi" in cols else choose_axis(cols)
    qcol = "memory_mean" if "memory_mean" in cols else None
    audit.append(
        {
            "file": str(raw.relative_to(root)),
            "source_type": "dynamic_memory",
            "L": "multiple",
            "n_rows": len(rows),
            "x_column": axis,
            "columns": cols,
            "observable_candidates": [c for c in cols if "memory" in c.lower() or c.lower() in ["m", "m_mean"]],
            "chosen_observables": [qcol] if qcol else [],
        }
    )
    if axis is None or qcol is None:
        return out
    grouped: Dict[int, List[dict]] = {}
    for row in rows:
        L = int(round(fnum(row.get("L"))))
        grouped.setdefault(L, []).append(row)
    memory_by_l = {}
    for L, group in grouped.items():
        delta = numeric(group, axis)
        mem = numeric(group, qcol)
        err = numeric(group, "memory_sem") if "memory_sem" in cols else None
        x, y, e = clean_sort_unique(delta, mem, err)
        memory_by_l[L] = (x, y, e)
        if len(x) >= 4:
            grad = np.abs(np.gradient(y, x))
            out["dynamic_abs_dM_raw_gradient"][L] = Curve(
                "dynamic_abs_dM_raw_gradient",
                r"$|dM/d\Delta_\phi|$ raw",
                "dynamic",
                L,
                x,
                grad,
                None,
                str(raw),
                axis,
                "abs(gradient(memory_mean))",
                "finite-difference derivative on aggregated memory points",
            )
    if fit.exists():
        fcols, frows = read_csv(fit)
        audit.append(
            {
                "file": str(fit.relative_to(root)),
                "source_type": "dynamic_tanh_fit",
                "L": "multiple",
                "n_rows": len(frows),
                "x_column": "delta_min/delta_max",
                "columns": fcols,
                "observable_candidates": ["fit_A", "fit_B", "Delta_phi_c", "fit_w", "chi_peak_value"],
                "chosen_observables": ["analytic tanh derivative"],
            }
        )
        for row in frows:
            L = int(round(fnum(row.get("L"))))
            if L not in memory_by_l:
                continue
            xmem, _, _ = memory_by_l[L]
            xmin, xmax = float(np.min(xmem)), float(np.max(xmem))
            xdense = np.linspace(xmin, xmax, 401)
            A = fnum(row.get("fit_A"))
            B = fnum(row.get("fit_B"))
            dc = fnum(row.get("Delta_phi_c"))
            w = fnum(row.get("fit_w"))
            if not all(np.isfinite([A, B, dc, w])) or abs(w) < 1e-14:
                continue
            y = tanh_derivative(xdense, A, B, dc, w)
            params = {
                "A": A,
                "B": B,
                "Delta_phi_c": dc,
                "w": w,
                "chi_peak_position": dc,
                "chi_peak_value": abs(B / w),
            }
            out["dynamic_abs_dM_tanh_derivative"][L] = Curve(
                "dynamic_abs_dM_tanh_derivative",
                r"$|dM/d\Delta_\phi|$ tanh",
                "dynamic",
                L,
                xdense,
                y,
                None,
                str(fit),
                "Delta_phi_dense",
                "analytic tanh derivative",
                "preferred dynamic estimator; peak is analytic Delta_phi_c",
                params,
            )
    return {k: v for k, v in out.items() if len(v) >= 3}


def local_grid_uncertainty(x: np.ndarray, idx: int) -> float:
    if len(x) < 2:
        return float("nan")
    if idx == 0:
        return abs(x[1] - x[0]) / 2
    if idx == len(x) - 1:
        return abs(x[-1] - x[-2]) / 2
    return abs(x[idx + 1] - x[idx - 1]) / 2


def parabolic_peak(x: np.ndarray, y: np.ndarray, idx: int) -> Tuple[float, float, str]:
    if idx <= 0 or idx >= len(x) - 1:
        return float("nan"), float("nan"), "failed: peak at boundary"
    xx = x[idx - 1 : idx + 2]
    yy = y[idx - 1 : idx + 2]
    try:
        a, b, c = np.polyfit(xx, yy, 2)
        if a >= 0:
            return float("nan"), float("nan"), "failed: parabola opens upward"
        xv = -b / (2 * a)
        if xv < np.min(xx) or xv > np.max(xx):
            return float("nan"), float("nan"), "failed: vertex outside local bracket"
        yv = a * xv**2 + b * xv + c
        return float(xv), float(yv), "ok"
    except Exception as exc:
        return float("nan"), float("nan"), f"failed: {exc}"


def spline_peak(x: np.ndarray, y: np.ndarray) -> Tuple[float, float, str]:
    if len(x) < 5:
        return float("nan"), float("nan"), "failed: fewer than 5 points"
    try:
        scale = np.nanvar(y)
        s = max(len(x) * scale * 2e-3, 1e-14)
        spl = UnivariateSpline(x, y, s=s, k=min(3, len(x) - 1))
        dense = np.linspace(float(np.min(x)), float(np.max(x)), 2000)
        vals = spl(dense)
        idx = int(np.nanargmax(vals))
        return float(dense[idx]), float(vals[idx]), "ok"
    except Exception as exc:
        return float("nan"), float("nan"), f"failed: {exc}"


def asym_gaussian_model(x, y0, amp, x0, sig_l, sig_r):
    sig = np.where(x <= x0, sig_l, sig_r)
    return y0 + amp * np.exp(-0.5 * ((x - x0) / sig) ** 2)


def asym_gaussian_peak(x: np.ndarray, y: np.ndarray, idx: int) -> Tuple[float, float, str]:
    if len(x) < 6:
        return float("nan"), float("nan"), "failed: fewer than 6 points"
    lo = max(0, idx - 4)
    hi = min(len(x), idx + 5)
    xx, yy = x[lo:hi], y[lo:hi]
    if len(xx) < 6:
        return float("nan"), float("nan"), "failed: too few local points"
    try:
        y0 = float(np.min(yy))
        amp = float(np.max(yy) - y0)
        x0 = float(x[idx])
        span = max(float(np.max(xx) - np.min(xx)), 1e-6)
        p0 = [y0, max(amp, 1e-10), x0, span / 4, span / 4]
        bounds = (
            [float(np.min(yy)) - abs(amp), 0.0, float(np.min(xx)), 1e-6, 1e-6],
            [float(np.max(yy)) + abs(amp), max(10 * amp, 1e-8), float(np.max(xx)), 10 * span, 10 * span],
        )
        popt, _ = curve_fit(asym_gaussian_model, xx, yy, p0=p0, bounds=bounds, maxfev=20000)
        xpeak = float(popt[2])
        ypeak = float(asym_gaussian_model(np.array([xpeak]), *popt)[0])
        return xpeak, ypeak, "ok"
    except Exception as exc:
        return float("nan"), float("nan"), f"failed: {exc}"


def extract_peaks(curve: Curve) -> List[dict]:
    x, y = curve.delta, curve.q
    idx = int(np.nanargmax(y))
    rows = []
    disc_x = float(x[idx])
    disc_y = float(y[idx])
    rows.append(
        {
            "method": "discrete_max",
            "Delta_phi_star": disc_x,
            "Q_star": disc_y,
            "status": "ok",
            "uncertainty": local_grid_uncertainty(x, idx),
            "notes": "central raw-grid estimator",
        }
    )
    px, py, status = parabolic_peak(x, y, idx)
    rows.append({"method": "local_parabola", "Delta_phi_star": px, "Q_star": py, "status": status, "uncertainty": abs(px - disc_x) if np.isfinite(px) else float("nan"), "notes": ""})
    sx, sy, status = spline_peak(x, y)
    rows.append({"method": "smooth_spline", "Delta_phi_star": sx, "Q_star": sy, "status": status, "uncertainty": abs(sx - disc_x) if np.isfinite(sx) else float("nan"), "notes": "guide-only smoothing"})
    gx, gy, status = asym_gaussian_peak(x, y, idx)
    rows.append({"method": "local_asymmetric_gaussian", "Delta_phi_star": gx, "Q_star": gy, "status": status, "uncertainty": abs(gx - disc_x) if np.isfinite(gx) else float("nan"), "notes": "phenomenological local fit"})
    if curve.tanh_params is not None:
        rows.append(
            {
                "method": "analytic_tanh_peak",
                "Delta_phi_star": float(curve.tanh_params["chi_peak_position"]),
                "Q_star": float(curve.tanh_params["chi_peak_value"]),
                "status": "ok",
                "uncertainty": float("nan"),
                "notes": "preferred for dynamic tanh derivative",
            }
        )
    return rows


def summarize_methods(method_rows: List[dict], curve: Curve) -> dict:
    ok = [r for r in method_rows if str(r["status"]).startswith("ok") and np.isfinite(r["Delta_phi_star"])]
    primary_method = "analytic_tanh_peak" if curve.tanh_params is not None else "discrete_max"
    primary = next((r for r in ok if r["method"] == primary_method), ok[0] if ok else None)
    vals = np.array([r["Delta_phi_star"] for r in ok], dtype=float)
    return {
        "observable": curve.observable,
        "source_type": curve.source_type,
        "L": curve.L,
        "primary_method": primary_method,
        "Delta_phi_star_primary": primary["Delta_phi_star"] if primary else float("nan"),
        "Q_star_primary": primary["Q_star"] if primary else float("nan"),
        "Delta_phi_star_mean": float(np.nanmean(vals)) if len(vals) else float("nan"),
        "Delta_phi_star_std": float(np.nanstd(vals, ddof=1)) if len(vals) > 1 else float("nan"),
        "Delta_phi_star_min": float(np.nanmin(vals)) if len(vals) else float("nan"),
        "Delta_phi_star_max": float(np.nanmax(vals)) if len(vals) else float("nan"),
        "method_dispersion": float(np.nanmax(vals) - np.nanmin(vals)) if len(vals) else float("nan"),
        "n_methods_ok": len(ok),
        "source_file": curve.source_file,
    }


def linear_model_invL(L, dc, A):
    return dc + A / np.asarray(L, dtype=float)


def power_fixed_model(L, dc, A, omega):
    return dc + A * np.asarray(L, dtype=float) ** (-omega)


def power_free_model(L, dc, A, omega):
    return dc + A * np.asarray(L, dtype=float) ** (-omega)


def drift_subsets(Ls: Sequence[int], source_type: str) -> List[Tuple[str, List[int]]]:
    sizes = sorted(int(x) for x in Ls)
    out = [("all", sizes)]
    if 8 in sizes and len(sizes) - 1 >= 3:
        out.append(("without_L8", [x for x in sizes if x != 8]))
    if source_type == "dynamic" and 16 in sizes and len(sizes) - 1 >= 3:
        out.append(("without_L16", [x for x in sizes if x != 16]))
    return out


def fit_drift(summary_rows: List[dict]) -> List[dict]:
    by_obs: Dict[str, List[dict]] = {}
    for row in summary_rows:
        by_obs.setdefault(row["observable"], []).append(row)
    out = []
    for obs, rows in sorted(by_obs.items()):
        source_type = rows[0]["source_type"]
        by_l = {int(r["L"]): r for r in rows}
        for subset_name, sizes in drift_subsets(by_l.keys(), source_type):
            L = np.array(sizes, dtype=float)
            y = np.array([float(by_l[int(s)]["Delta_phi_star_primary"]) for s in sizes], dtype=float)
            if len(L) < 3 or not np.all(np.isfinite(y)):
                continue
            fits = []
            # Linear in 1/L.
            try:
                popt, _ = curve_fit(linear_model_invL, L, y, p0=[float(np.mean(y)), 1.0], maxfev=10000)
                pred = linear_model_invL(L, *popt)
                fits.append(("linear_1_over_L", popt[0], popt[1], float("nan"), pred, "ok"))
            except Exception as exc:
                fits.append(("linear_1_over_L", float("nan"), float("nan"), float("nan"), np.full_like(y, np.nan), f"failed: {exc}"))
            for omega in [0.5, 1.0, 1.5, 2.0]:
                try:
                    f = lambda LL, dc, A: power_fixed_model(LL, dc, A, omega)
                    popt, _ = curve_fit(f, L, y, p0=[float(np.mean(y)), 1.0], maxfev=10000)
                    pred = f(L, *popt)
                    fits.append((f"fixed_omega_{omega:g}", popt[0], popt[1], omega, pred, "ok"))
                except Exception as exc:
                    fits.append((f"fixed_omega_{omega:g}", float("nan"), float("nan"), omega, np.full_like(y, np.nan), f"failed: {exc}"))
            if len(L) >= 4:
                try:
                    popt, _ = curve_fit(power_free_model, L, y, p0=[float(np.mean(y)), 1.0, 1.0], bounds=([0.0, -20.0, 0.1], [5.0, 20.0, 5.0]), maxfev=20000)
                    pred = power_free_model(L, *popt)
                    boundary = abs(popt[2] - 0.1) < 0.05 or abs(popt[2] - 5.0) < 0.05
                    fits.append(("free_omega", popt[0], popt[1], popt[2], pred, "ok_boundary" if boundary else "ok"))
                except Exception as exc:
                    fits.append(("free_omega", float("nan"), float("nan"), float("nan"), np.full_like(y, np.nan), f"failed: {exc}"))
            for model, dc, A, omega, pred, status in fits:
                resid = y - pred
                rmse = float(np.sqrt(np.nanmean(resid**2))) if np.any(np.isfinite(resid)) else float("nan")
                out.append(
                    {
                        "observable": obs,
                        "source_type": source_type,
                        "subset": subset_name,
                        "sizes_used": " ".join(str(int(s)) for s in sizes),
                        "fit_model": model,
                        "Delta_phi_c": dc,
                        "A": A,
                        "omega": omega,
                        "rmse": rmse,
                        "status": status,
                        "Delta_phi_star_values": " ".join(f"{v:.12g}" for v in y),
                    }
                )
    return out


def plot_raw_curves(curves_by_obs: Dict[str, Dict[int, Curve]], peak_summary: List[dict], outdir: Path):
    configure_style()
    peak_by_obs_l = {(r["observable"], int(r["L"])): r for r in peak_summary}
    outdir.mkdir(parents=True, exist_ok=True)
    for obs, curves in curves_by_obs.items():
        fig, ax = plt.subplots(figsize=(4.8, 3.4))
        for L, c in sorted(curves.items()):
            ax.plot(c.delta, c.q, marker=MARKERS.get(L, "o"), ms=3.8, lw=1.3, color=COLORS.get(L), label=f"L = {L}")
            p = peak_by_obs_l.get((obs, L))
            if p:
                ax.plot(float(p["Delta_phi_star_primary"]), float(p["Q_star_primary"]), marker="*", ms=9, color=COLORS.get(L), mec="black", mew=0.5)
        ax.set_xlabel(r"$\Delta_\phi$")
        ax.set_ylabel(next(iter(curves.values())).label)
        ax.legend(frameon=False, ncol=2)
        for ext in ["pdf", "png"]:
            fig.savefig(outdir / f"{obs}_raw_curve_with_peaks.{ext}", dpi=220)
        plt.close(fig)


def plot_peak_extraction(curves_by_obs: Dict[str, Dict[int, Curve]], peak_rows: List[dict], outdir: Path):
    configure_style()
    outdir.mkdir(parents=True, exist_ok=True)
    by_key = {}
    for row in peak_rows:
        by_key.setdefault((row["observable"], int(row["L"])), []).append(row)
    for obs, curves in curves_by_obs.items():
        for L, c in sorted(curves.items()):
            rows = by_key.get((obs, L), [])
            fig, ax = plt.subplots(figsize=(4.6, 3.2))
            ax.plot(c.delta, c.q, "o-", ms=3.4, lw=1.1, color=COLORS.get(L), label=f"L = {L}")
            for row in rows:
                if not str(row["status"]).startswith("ok") or not np.isfinite(float(row["Delta_phi_star"])):
                    continue
                ax.axvline(float(row["Delta_phi_star"]), lw=0.9, alpha=0.65, label=row["method"])
            ax.set_xlabel(r"$\Delta_\phi$")
            ax.set_ylabel(c.label)
            ax.legend(frameon=False, fontsize=7)
            for ext in ["pdf", "png"]:
                fig.savefig(outdir / f"{obs}_L{L:02d}_peak_methods.{ext}", dpi=220)
            plt.close(fig)


def plot_peak_drift(summary_rows: List[dict], drift_rows: List[dict], outdir: Path):
    configure_style()
    outdir.mkdir(parents=True, exist_ok=True)
    by_obs = {}
    for r in summary_rows:
        by_obs.setdefault(r["observable"], []).append(r)
    by_fit = {}
    for r in drift_rows:
        if r["fit_model"] == "linear_1_over_L" and r["subset"] == "all":
            by_fit[r["observable"]] = r
    for obs, rows in sorted(by_obs.items()):
        rows = sorted(rows, key=lambda r: int(r["L"]))
        L = np.array([int(r["L"]) for r in rows], dtype=float)
        y = np.array([float(r["Delta_phi_star_primary"]) for r in rows], dtype=float)
        yerr = np.array([float(r["Delta_phi_star_std"]) if r["Delta_phi_star_std"] else np.nan for r in rows], dtype=float)
        fig, ax = plt.subplots(figsize=(4.5, 3.2))
        ax.errorbar(1 / L, y, yerr=np.where(np.isfinite(yerr), yerr, 0), fmt="o", color="black", capsize=2.5, label="peak")
        fit = by_fit.get(obs)
        if fit and str(fit["status"]).startswith("ok"):
            xxL = np.linspace(np.min(L), np.max(L), 300)
            yy = linear_model_invL(xxL, float(fit["Delta_phi_c"]), float(fit["A"]))
            ax.plot(1 / xxL, yy, "-", lw=1.3, color="#1f77b4", label="linear in 1/L")
        ax.set_xlabel(r"$1/L$")
        ax.set_ylabel(r"$\Delta_\phi^\star(L)$")
        ax.legend(frameon=False)
        for ext in ["pdf", "png"]:
            fig.savefig(outdir / f"{obs}_peak_drift.{ext}", dpi=220)
        plt.close(fig)


def plot_final_comparison(summary_rows: List[dict], outdir: Path):
    configure_style()
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    selected = ["static_VarS2", "static_VarSvN", "dynamic_abs_dM_tanh_derivative", "dynamic_abs_dM_raw_gradient"]
    offsets = {"static_VarS2": -0.004, "static_VarSvN": 0.004, "dynamic_abs_dM_tanh_derivative": -0.008, "dynamic_abs_dM_raw_gradient": 0.008}
    styles = {
        "static_VarS2": ("o", "#1f77b4", "static Var(S2)"),
        "static_VarSvN": ("s", "#ff7f0e", "static Var(SvN)"),
        "dynamic_abs_dM_tanh_derivative": ("^", "#2ca02c", "dynamic tanh derivative"),
        "dynamic_abs_dM_raw_gradient": ("D", "#d62728", "dynamic raw derivative"),
    }
    for obs in selected:
        rows = sorted([r for r in summary_rows if r["observable"] == obs], key=lambda r: int(r["L"]))
        if not rows:
            continue
        L = np.array([int(r["L"]) for r in rows], dtype=float)
        y = np.array([float(r["Delta_phi_star_primary"]) for r in rows], dtype=float)
        marker, color, label = styles[obs]
        ax.plot(1 / L + offsets.get(obs, 0), y, marker=marker, ms=4.5, lw=1.1, color=color, label=label)
    ax.set_xlabel(r"$1/L$")
    ax.set_ylabel(r"$\Delta_\phi^\star(L)$")
    ax.legend(frameon=False, fontsize=8)
    for ext in ["pdf", "png"]:
        fig.savefig(outdir / f"final_static_dynamic_peak_comparison.{ext}", dpi=220)
    plt.close(fig)


def plot_dynamic_derivative_comparison(curves_by_obs: Dict[str, Dict[int, Curve]], outdir: Path):
    configure_style()
    outdir.mkdir(parents=True, exist_ok=True)
    raw = curves_by_obs.get("dynamic_abs_dM_raw_gradient", {})
    tanh = curves_by_obs.get("dynamic_abs_dM_tanh_derivative", {})
    if not raw or not tanh:
        return
    fig, ax = plt.subplots(figsize=(5.0, 3.5))
    for L in sorted(set(raw) & set(tanh)):
        ax.plot(raw[L].delta, raw[L].q, marker=MARKERS.get(L, "o"), ms=3, lw=0.9, color=COLORS.get(L), alpha=0.55, label=f"L={L} raw")
        ax.plot(tanh[L].delta, tanh[L].q, lw=1.5, color=COLORS.get(L), label=f"L={L} tanh")
    ax.set_xlabel(r"$\Delta_\phi$")
    ax.set_ylabel(r"$|dM/d\Delta_\phi|$")
    ax.legend(frameon=False, ncol=2, fontsize=6.5)
    for ext in ["pdf", "png"]:
        fig.savefig(outdir / f"dynamic_raw_vs_tanh_derivative.{ext}", dpi=220)
    plt.close(fig)


def write_csv(path: Path, rows: List[dict], fieldnames: Sequence[str]):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def report_audit(path: Path, audit: List[dict]):
    lines = ["# Data Audit Report", ""]
    for row in audit:
        lines.append(f"## `{row['file']}`")
        lines.append(f"- source type: {row['source_type']}")
        lines.append(f"- L: {row['L']}")
        lines.append(f"- rows: {row['n_rows']}")
        lines.append(f"- x column used: {row.get('x_column')}")
        if "n_delta_points" in row:
            lines.append(f"- Delta points: {row['n_delta_points']}")
            lines.append(f"- Delta range: {row['delta_min']:.12g} to {row['delta_max']:.12g}")
            lines.append(f"- mean spacing: {row['mean_spacing']:.12g}")
            lines.append(f"- uniform grid: {row['is_uniform']} (spacing ratio {row['spacing_ratio']:.4g})")
        comp = [k for k in row if k.startswith("max_abs_")]
        for key in comp:
            lines.append(f"- {key}: {row[key]:.12g}")
        lines.append(f"- observable candidates: {', '.join(row.get('observable_candidates', []))}")
        lines.append(f"- chosen observables: {', '.join(row.get('chosen_observables', []))}")
        lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def write_summary_report(path: Path, peak_summary: List[dict], drift_rows: List[dict]):
    def best_drift(obs, subset="all"):
        rows = [r for r in drift_rows if r["observable"] == obs and r["subset"] == subset and str(r["status"]).startswith("ok")]
        if not rows:
            return None
        # Do not treat the minimum rmse as truth; prefer linear_1_over_L for readability.
        linear = [r for r in rows if r["fit_model"] == "linear_1_over_L"]
        return linear[0] if linear else min(rows, key=lambda r: float(r["rmse"]))

    lines = [
        "# Peak Analysis Summary",
        "",
        "This analysis is centered on finite-size pseudocritical points",
        "`Delta_phi_star(L) = argmax Q(L, Delta_phi)`.  Collapse quality is not used as the primary result here.",
        "",
        "## Main finite-L peak positions",
        "",
        "| observable | L | primary method | Delta_phi_star | method dispersion |",
        "|---|---:|---|---:|---:|",
    ]
    for r in sorted(peak_summary, key=lambda x: (x["source_type"], x["observable"], int(x["L"]))):
        lines.append(
            f"| {r['observable']} | {r['L']} | {r['primary_method']} | "
            f"{float(r['Delta_phi_star_primary']):.5f} | {float(r['method_dispersion']):.5f} |"
        )

    lines.extend(["", "## Drift fits", ""])
    for obs in sorted(set(r["observable"] for r in peak_summary)):
        rows = [r for r in drift_rows if r["observable"] == obs and str(r["status"]).startswith("ok")]
        if not rows:
            continue
        vals = [float(r["Delta_phi_c"]) for r in rows if np.isfinite(float(r["Delta_phi_c"]))]
        lines.append(f"### {obs}")
        if vals:
            lines.append(f"- extrapolated Delta_phi_c range over attempted drift fits: {min(vals):.4f} to {max(vals):.4f}.")
        bd = best_drift(obs)
        if bd:
            lines.append(
                f"- readable baseline, linear in 1/L using {bd['sizes_used']}: "
                f"Delta_phi_c = {float(bd['Delta_phi_c']):.4f}, rmse = {float(bd['rmse']):.4g}."
            )
        no8 = best_drift(obs, "without_L8")
        if no8:
            lines.append(
                f"- without L=8, linear in 1/L: Delta_phi_c = {float(no8['Delta_phi_c']):.4f}, "
                f"rmse = {float(no8['rmse']):.4g}."
            )
        lines.append("")

    dyn_tanh = [r for r in peak_summary if r["observable"] == "dynamic_abs_dM_tanh_derivative"]
    dyn_vals = [float(r["Delta_phi_star_primary"]) for r in dyn_tanh]
    static_vals = [float(r["Delta_phi_star_primary"]) for r in peak_summary if r["observable"] in ["static_VarS2", "static_VarSvN"]]
    lines.extend(
        [
            "## Honest Interpretation",
            "",
            "The central finite-L quantities are the peak positions in `peak_positions_by_L.csv`.",
            "For the dynamic tanh derivative, the preferred peak is the analytic tanh-derivative maximum, i.e. the fitted `Delta_phi_c` for each L.",
        ]
    )
    if dyn_vals:
        lines.append(
            f"The dynamic tanh-derivative finite-L peaks span {min(dyn_vals):.3f} to {max(dyn_vals):.3f}; "
            "they drift upward with L and are not the same object as the earlier collapse estimate around 2.2-2.3."
        )
    if static_vals:
        lines.append(
            f"The static raw variance peaks span {min(static_vals):.3f} to {max(static_vals):.3f}; "
            "their extrapolations are fragile because only L=8,10,12,14 are available and L=8 can strongly influence the trend."
        )
    lines.extend(
        [
            "",
            "Recommended use in the paper: use the raw finite-L peak positions as transparent pseudocritical estimators.",
            "The finite-size collapse attempts should remain supplementary or diagnostic, not the headline evidence.",
            "The most defensible main-text statement is that static and dynamic finite-size estimators drift differently over the accessible sizes; this should not be over-interpreted as a thermodynamic critical point without larger L.",
        ]
    )
    path.write_text("\n".join(lines), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", default=".")
    parser.add_argument("--output", default="figures/supplement/finite_size_peak_analysis_results")
    args = parser.parse_args()
    root = Path(args.data_root).resolve()
    out = (root / args.output).resolve() if not Path(args.output).is_absolute() else Path(args.output).resolve()
    if out.exists():
        shutil.rmtree(out)
    (out / "plots" / "raw_curves").mkdir(parents=True)
    (out / "plots" / "peak_extraction").mkdir(parents=True)
    (out / "plots" / "peak_drift").mkdir(parents=True)
    (out / "plots" / "comparisons").mkdir(parents=True)

    audit: List[dict] = []
    curves_by_obs = {}
    curves_by_obs.update(discover_static(root, audit))
    curves_by_obs.update(discover_dynamic(root, audit))

    peak_rows: List[dict] = []
    peak_summary: List[dict] = []
    for obs, curves in sorted(curves_by_obs.items()):
        for L, curve in sorted(curves.items()):
            methods = extract_peaks(curve)
            for m in methods:
                row = {
                    "observable": obs,
                    "source_type": curve.source_type,
                    "L": L,
                    "method": m["method"],
                    "Delta_phi_star": m["Delta_phi_star"],
                    "Q_star": m["Q_star"],
                    "status": m["status"],
                    "uncertainty": m["uncertainty"],
                    "notes": m["notes"],
                    "x_column": curve.x_column,
                    "q_column": curve.q_column,
                    "source_file": curve.source_file,
                }
                peak_rows.append(row)
            peak_summary.append(summarize_methods(methods, curve))

    drift_rows = fit_drift(peak_summary)

    write_csv(
        out / "peak_positions_by_L.csv",
        peak_rows,
        ["observable", "source_type", "L", "method", "Delta_phi_star", "Q_star", "status", "uncertainty", "notes", "x_column", "q_column", "source_file"],
    )
    write_csv(
        out / "peak_positions_summary_by_L.csv",
        peak_summary,
        [
            "observable",
            "source_type",
            "L",
            "primary_method",
            "Delta_phi_star_primary",
            "Q_star_primary",
            "Delta_phi_star_mean",
            "Delta_phi_star_std",
            "Delta_phi_star_min",
            "Delta_phi_star_max",
            "method_dispersion",
            "n_methods_ok",
            "source_file",
        ],
    )
    write_csv(
        out / "peak_drift_fits.csv",
        drift_rows,
        ["observable", "source_type", "subset", "sizes_used", "fit_model", "Delta_phi_c", "A", "omega", "rmse", "status", "Delta_phi_star_values"],
    )
    (out / "analysis_metadata.json").write_text(json.dumps({"observables": sorted(curves_by_obs), "n_peak_rows": len(peak_rows), "n_drift_rows": len(drift_rows)}, indent=2), encoding="utf-8")
    report_audit(out / "data_audit_report.md", audit)
    plot_raw_curves(curves_by_obs, peak_summary, out / "plots" / "raw_curves")
    plot_peak_extraction(curves_by_obs, peak_rows, out / "plots" / "peak_extraction")
    plot_peak_drift(peak_summary, drift_rows, out / "plots" / "peak_drift")
    plot_final_comparison(peak_summary, out / "plots" / "comparisons")
    plot_dynamic_derivative_comparison(curves_by_obs, out / "plots" / "comparisons")
    write_summary_report(out / "peak_analysis_summary.md", peak_summary, drift_rows)

    print("Found observables:")
    for obs, curves in sorted(curves_by_obs.items()):
        print(f"  {obs}: L={sorted(curves)}")
    print("")
    print("Primary peak positions:")
    for row in sorted(peak_summary, key=lambda r: (r["source_type"], r["observable"], int(r["L"]))):
        print(f"  {row['observable']} L={row['L']}: Delta_phi_star={float(row['Delta_phi_star_primary']):.6g} ({row['primary_method']})")
    print("")
    print(f"Done. Results written to {out}")


if __name__ == "__main__":
    main()
