"""Journal-style publication figures generated strictly from a metrics JSON file.

Design rules
------------
* **Zero hard-coded results.** Every plotted number, label, tick position and
  count comes from the input JSON.  Only layout constants (sizes, paddings) and
  mathematical constants (the ROC chance diagonal) live in code.
* **Okabe-Ito palette** (colour-blind safe) plus redundant encodings (hatching,
  marker shape, line style) so figures survive greyscale printing.
* **Discrete integer ticks** for counts (``MaxNLocator(integer=True)`` or exact
  ``k/N`` fractions when a denominator is supplied).
* **Zero label overlap.** Labels are placed by a small deterministic search,
  crowded tick labels are thinned/rotated, and a final geometric check raises
  :class:`FigureLayoutError` if any two text artists still intersect.
* 300-DPI ``.png`` plus vector ``.svg`` and ``.pdf`` for every figure.

Input schema (every top-level section is optional; at least one is required)::

    {
      "cross_cohort_concordance": {
        "states": [{"label": str, "spearman_rho": float,
                    "directional_concordance_pct": float, "n_cells": int?}],
        "baseline": {"label": str, "spearman_rho": float}?,
        "y_label": str?
      },
      "calibration": {
        "roc_curves": [{"label": str, "fpr": [float], "tpr": [float],
                        "auc": float?, "is_baseline": bool?}]?,
        "auc_comparison": [{"label": str, "auc": float, "ci_low": float?,
                            "ci_high": float?, "n_positive": int?,
                            "n_negative": int?, "is_baseline": bool?}]?,
        "roc_drawstyle": "steps-post" | "default"?
      },
      "truncation_ablation": {
        "k": [int], "series": [{"label": str, "values": [float]}],
        "optimal_k": int?, "reference_lines": [{"label": str, "value": float}]?,
        "x_label": str?, "y_label": str?, "log_x": bool?
      },
      "tissue_safety": {
        "points": [{"id": str, "x": float, "y": float, "group": str,
                    "label": bool?}],
        "threshold": float, "threshold_label": str?,
        "x_label": str?, "y_label": str?, "y_denominator": int?,
        "jitter": float?, "jitter_seed": int?, "group_order": [str]?
      }
    }

Public entry point: :func:`generate_publication_figures`.
"""
from __future__ import annotations

import json
import math
import textwrap
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

import matplotlib as mpl
import numpy as np
from matplotlib import font_manager
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.text import Text
from matplotlib.ticker import FixedLocator, MaxNLocator, NullFormatter, NullLocator

__all__ = [
    "OKABE_ITO",
    "FigureDataError",
    "FigureLayoutError",
    "generate_publication_figures",
]

# --------------------------------------------------------------------------- #
# Constants (layout / palette only - never results)
# --------------------------------------------------------------------------- #
OKABE_ITO: dict[str, str] = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "purple": "#CC79A7",
}
_GREY = "#6E6E6E"
_SERIES_COLOURS = [
    OKABE_ITO["blue"], OKABE_ITO["vermillion"], OKABE_ITO["green"],
    OKABE_ITO["orange"], OKABE_ITO["purple"], OKABE_ITO["sky"], OKABE_ITO["black"],
]
_MARKERS = ["o", "s", "^", "D", "v", "P", "X"]
_LINESTYLES = ["-", "--", "-.", ":"]
_PREFERRED_FONTS = ["TeX Gyre Termes", "Nimbus Roman", "Liberation Serif", "Times New Roman", "DejaVu Serif"]
_DPI = 300
_PAD_INCHES = 0.2
_TICK_FS = 8.0
_LABEL_FS = 9.0
_LEGEND_FS = 8.0


class FigureDataError(ValueError):
    """The metrics JSON is missing a required field or contains invalid values."""


class FigureLayoutError(RuntimeError):
    """A rendered figure still contains overlapping text after all fixes."""


# --------------------------------------------------------------------------- #
# Input validation helpers
# --------------------------------------------------------------------------- #
def _mapping(value: Any, ctx: str) -> Mapping[str, Any]:
    if not isinstance(value, Mapping):
        raise FigureDataError(f"{ctx}: expected an object, got {type(value).__name__}")
    return value


def _sequence(value: Any, ctx: str, *, min_len: int = 1) -> Sequence[Any]:
    if not isinstance(value, Sequence) or isinstance(value, (str, bytes)):
        raise FigureDataError(f"{ctx}: expected a list")
    if len(value) < min_len:
        raise FigureDataError(f"{ctx}: expected at least {min_len} item(s)")
    return value


def _number(value: Any, ctx: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise FigureDataError(f"{ctx}: expected a finite number, got {value!r}")
    return float(value)


def _text(value: Any, ctx: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise FigureDataError(f"{ctx}: expected a non-empty string")
    return value


def _number_list(value: Any, ctx: str, *, min_len: int = 1) -> list[float]:
    return [_number(v, f"{ctx}[{i}]") for i, v in enumerate(_sequence(value, ctx, min_len=min_len))]


def _opt_int(value: Any, ctx: str) -> int | None:
    if value is None:
        return None
    number = _number(value, ctx)
    if number != int(number):
        raise FigureDataError(f"{ctx}: expected an integer, got {value!r}")
    return int(number)


# --------------------------------------------------------------------------- #
# Style, text-geometry and layout utilities
# --------------------------------------------------------------------------- #
def _rc_params() -> dict[str, Any]:
    installed = {f.name for f in font_manager.fontManager.ttflist}
    families = [name for name in _PREFERRED_FONTS if name in installed] or ["DejaVu Serif"]
    return {
        "font.family": "serif",
        "font.serif": families,
        "mathtext.fontset": "stix",
        "axes.unicode_minus": True,
        "font.size": _TICK_FS,
        "axes.labelsize": _LABEL_FS,
        "xtick.labelsize": _TICK_FS,
        "ytick.labelsize": _TICK_FS,
        "legend.fontsize": _LEGEND_FS,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "lines.linewidth": 1.6,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "path",
        "svg.hashsalt": "drug_discovery.publishing",
        "savefig.dpi": _DPI,
        "figure.dpi": 100,
    }


def _new_figure(width: float, height: float) -> Figure:
    fig = Figure(figsize=(width, height), layout="constrained")
    FigureCanvasAgg(fig)
    fig.get_layout_engine().set(w_pad=0.08, h_pad=0.08, wspace=0.08, hspace=0.08)
    return fig


def _panel_label(ax: Any, letter: str) -> None:
    ax.text(-0.02, 1.07, f"({letter})", transform=ax.transAxes, fontsize=10.5,
            fontweight="bold", va="bottom", ha="right")


def _renderer(fig: Figure) -> Any:
    fig.canvas.draw()
    return fig.canvas.get_renderer()


def _text_bbox(artist: Text, renderer: Any) -> Any:
    # Annotations used for bar values carry no arrow, so their extent is the text extent.
    return artist.get_window_extent(renderer)


def _text_artists(fig: Figure) -> list[Text]:
    arts: list[Text] = []
    for ax in fig.axes:
        arts.extend(ax.get_xticklabels())
        arts.extend(ax.get_yticklabels())
        arts.extend([ax.xaxis.label, ax.yaxis.label, ax.title])
        arts.extend(ax.texts)
        legend = ax.get_legend()
        if legend is not None:
            arts.extend(legend.get_texts())
    for legend in fig.legends:
        arts.extend(legend.get_texts())
    arts.extend(fig.texts)
    return [t for t in arts if t.get_visible() and t.get_text().strip()]


def _overlapping_pairs(fig: Figure) -> list[tuple[str, str]]:
    renderer = _renderer(fig)
    arts = _text_artists(fig)
    boxes = [_text_bbox(t, renderer).padded(-0.75) for t in arts]
    pairs: list[tuple[str, str]] = []
    for i in range(len(arts)):
        for j in range(i + 1, len(arts)):
            if boxes[i].overlaps(boxes[j]):
                pairs.append((arts[i].get_text(), arts[j].get_text()))
    return pairs


def _declutter_numeric_ticks(fig: Figure, ax: Any, axis: str) -> None:
    """Hide tick labels that would collide with an already-kept neighbour."""
    renderer = _renderer(fig)
    axis_obj = ax.xaxis if axis == "x" else ax.yaxis
    labels = [t for t in axis_obj.get_ticklabels() if t.get_visible() and t.get_text().strip()]
    kept: list[Any] = []
    for label in labels:
        box = _text_bbox(label, renderer).padded(2.0)
        if any(box.overlaps(prev) for prev in kept):
            label.set_visible(False)
        else:
            kept.append(box)


def _fit_categorical_xlabels(fig: Figure, ax: Any) -> None:
    """Rotate categorical x labels by 90 degrees if wrapped labels still collide."""
    renderer = _renderer(fig)
    labels = [t for t in ax.get_xticklabels() if t.get_text().strip()]
    boxes = [_text_bbox(t, renderer).padded(1.5) for t in labels]
    crowded = any(boxes[i].overlaps(boxes[j]) for i in range(len(boxes)) for j in range(i + 1, len(boxes)))
    if crowded:
        for label in labels:
            label.set_rotation(90)
            label.set_ha("center")
            label.set_va("top")


def _wrap(label: str, width: int = 16) -> str:
    return "\n".join(textwrap.wrap(label, width=width, break_long_words=False) or [label])


def _outside_legend(fig: Figure, handles: Sequence[Any], labels: Sequence[str], ncol: int) -> None:
    fig.legend(handles, labels, loc="outside lower center", ncol=max(1, ncol),
               frameon=False, handlelength=2.2, columnspacing=1.6)


def _place_labels(ax: Any, fig: Figure, anchors: Sequence[tuple[float, float]], texts: Sequence[str],
                  obstacles_xy: np.ndarray, *, fontsize: float = 7.5) -> list[Text]:
    """Greedy deterministic label placement avoiding other labels, markers and axes edges.

    Each label is a plain ``Text`` placed in data coordinates (so its extent is exact)
    and is tied to its marker with a thin leader line.
    """
    renderer = _renderer(fig)
    axes_box = ax.get_window_extent(renderer)
    to_data = ax.transData.inverted()
    obstacle_px = ax.transData.transform(obstacles_xy) if len(obstacles_xy) else np.empty((0, 2))
    px_per_pt = fig.dpi / 72.0
    marker_r = 5.0 * px_per_pt
    placed_boxes: list[Any] = []
    out: list[Text] = []
    radii = (9.0, 15.0, 22.0, 30.0, 40.0)
    angles = np.deg2rad([45, 135, -45, -135, 90, -90, 0, 180, 20, 160, -20, -160])

    for (ax_x, ax_y), text in zip(anchors, texts):
        anchor_px = ax.transData.transform((ax_x, ax_y))
        chosen: Text | None = None
        for radius in radii:
            for angle in angles:
                dx, dy = radius * math.cos(angle) * px_per_pt, radius * math.sin(angle) * px_per_pt
                tx, ty = to_data.transform((anchor_px[0] + dx, anchor_px[1] + dy))
                label = ax.text(tx, ty, text, fontsize=fontsize, ha="left" if dx >= 0 else "right",
                                va="bottom" if dy >= 0 else "top", zorder=6)
                box = _text_bbox(label, renderer)
                inside = (box.x0 >= axes_box.x0 and box.x1 <= axes_box.x1
                          and box.y0 >= axes_box.y0 and box.y1 <= axes_box.y1)
                clash_label = any(box.padded(2.0).overlaps(p) for p in placed_boxes)
                clash_marker = any(
                    box.x0 - marker_r <= px <= box.x1 + marker_r and box.y0 - marker_r <= py <= box.y1 + marker_r
                    for px, py in obstacle_px if not np.allclose((px, py), anchor_px)
                )
                if inside and not clash_label and not clash_marker:
                    chosen = label
                    placed_boxes.append(box)
                    ax.annotate("", xy=(ax_x, ax_y), xytext=(tx, ty), xycoords="data", textcoords="data",
                                arrowprops={"arrowstyle": "-", "color": _GREY, "lw": 0.6,
                                            "shrinkA": 0.5, "shrinkB": 4.0})
                    break
                label.remove()
            if chosen is not None:
                break
        if chosen is None:
            raise FigureLayoutError(f"Could not place label {text!r} without overlap.")
        out.append(chosen)
    return out


# --------------------------------------------------------------------------- #
# Figure 1 - cross-cohort concordance
# --------------------------------------------------------------------------- #
def _fig_concordance(raw: Any) -> Figure:
    cfg = _mapping(raw, "cross_cohort_concordance")
    states = _sequence(cfg.get("states"), "cross_cohort_concordance.states")
    labels: list[str] = []
    rhos: list[float] = []
    concs: list[float] = []
    for i, entry in enumerate(states):
        ctx = f"cross_cohort_concordance.states[{i}]"
        state = _mapping(entry, ctx)
        label = _text(state.get("label"), f"{ctx}.label")
        n_cells = _opt_int(state.get("n_cells"), f"{ctx}.n_cells")
        labels.append(_wrap(label) + (f"\n(n = {n_cells:,})" if n_cells is not None else ""))
        rhos.append(_number(state.get("spearman_rho"), f"{ctx}.spearman_rho"))
        pct = _number(state.get("directional_concordance_pct"), f"{ctx}.directional_concordance_pct")
        if not 0.0 <= pct <= 100.0:
            raise FigureDataError(f"{ctx}.directional_concordance_pct must lie in [0, 100]")
        concs.append(pct / 100.0)

    baseline = cfg.get("baseline")
    base_label = base_value = None
    if baseline is not None:
        b = _mapping(baseline, "cross_cohort_concordance.baseline")
        base_label = _text(b.get("label"), "cross_cohort_concordance.baseline.label")
        base_value = _number(b.get("spearman_rho"), "cross_cohort_concordance.baseline.spearman_rho")

    fig = _new_figure(max(5.2, 1.45 * len(states) + 1.8), 4.1)
    ax = fig.add_subplot(1, 1, 1)
    x = np.arange(len(states))
    width = 0.36
    bars_rho = ax.bar(x - width / 2, rhos, width, color=OKABE_ITO["blue"], edgecolor="black",
                      linewidth=0.5, label="Spearman ρ (log$_{2}$ fold change)")
    bars_conc = ax.bar(x + width / 2, concs, width, color=OKABE_ITO["green"], edgecolor="black",
                       linewidth=0.5, hatch="///", label="Directional concordance")
    for bars in (bars_rho, bars_conc):
        for bar in bars:
            h = bar.get_height()
            ax.annotate(f"{h:.2f}", (bar.get_x() + bar.get_width() / 2, h),
                        xytext=(0, 3 if h >= 0 else -3), textcoords="offset points",
                        ha="center", va="bottom" if h >= 0 else "top", fontsize=7.5)
    handles = [bars_rho, bars_conc]
    legend_labels = [bars_rho.get_label(), bars_conc.get_label()]
    if base_value is not None:
        line = ax.axhline(base_value, color=OKABE_ITO["vermillion"], linestyle="--", linewidth=1.3)
        handles.append(line)
        legend_labels.append(f"{base_label} (ρ = {base_value:g})")

    values = rhos + concs + ([base_value] if base_value is not None else [])
    lo, hi = min(0.0, min(values)), max(0.0, max(values))
    span = (hi - lo) or 1.0
    ax.set_ylim(lo - (0.12 * span if lo < 0 else 0.0), hi + 0.14 * span)
    ax.set_xticks(x, labels)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=6))
    ax.set_ylabel(str(cfg.get("y_label") or "Cross-cohort agreement"))
    ax.axhline(0.0, color="black", linewidth=0.6)
    _outside_legend(fig, handles, legend_labels, ncol=len(handles) if len(handles) <= 2 else 2)
    _fit_categorical_xlabels(fig, ax)
    return fig


# --------------------------------------------------------------------------- #
# Figure 2 - calibration: ROC curves + AUC comparison against baselines
# --------------------------------------------------------------------------- #
def _trapezoid_auc(fpr: Sequence[float], tpr: Sequence[float]) -> float:
    order = np.argsort(fpr, kind="stable")
    return float(np.trapezoid(np.asarray(tpr)[order], np.asarray(fpr)[order]))


def _fig_calibration(raw: Any) -> Figure:
    cfg = _mapping(raw, "calibration")
    roc_raw = cfg.get("roc_curves")
    cmp_raw = cfg.get("auc_comparison")
    if roc_raw is None and cmp_raw is None:
        raise FigureDataError("calibration: provide 'roc_curves' and/or 'auc_comparison'")
    n_panels = (roc_raw is not None) + (cmp_raw is not None)
    fig = _new_figure(4.4 * n_panels + 0.6, 4.6)
    axes = fig.subplots(1, n_panels, squeeze=False)[0]
    panel_iter = iter(axes)
    letters = iter("ab")

    if roc_raw is not None:
        ax = next(panel_iter)
        drawstyle = str(cfg.get("roc_drawstyle") or "steps-post")
        if drawstyle not in {"steps-post", "default"}:
            raise FigureDataError("calibration.roc_drawstyle must be 'steps-post' or 'default'")
        handles, names = [], []
        for i, entry in enumerate(_sequence(roc_raw, "calibration.roc_curves")):
            ctx = f"calibration.roc_curves[{i}]"
            curve = _mapping(entry, ctx)
            fpr = _number_list(curve.get("fpr"), f"{ctx}.fpr", min_len=2)
            tpr = _number_list(curve.get("tpr"), f"{ctx}.tpr", min_len=2)
            if len(fpr) != len(tpr):
                raise FigureDataError(f"{ctx}: fpr and tpr must have equal length")
            if not all(0.0 <= v <= 1.0 for v in fpr + tpr):
                raise FigureDataError(f"{ctx}: fpr/tpr values must lie in [0, 1]")
            auc = _number(curve["auc"], f"{ctx}.auc") if curve.get("auc") is not None else _trapezoid_auc(fpr, tpr)
            baseline = bool(curve.get("is_baseline", False))
            color = _SERIES_COLOURS[i % len(_SERIES_COLOURS)]
            (line,) = ax.plot(fpr, tpr, color=color, linestyle="--" if baseline else "-",
                              drawstyle=drawstyle, linewidth=1.5)
            handles.append(line)
            names.append(f"{_text(curve.get('label'), ctx + '.label')} (AUC = {auc:.2f})")
        (chance,) = ax.plot([0, 1], [0, 1], color=_GREY, linestyle=":", linewidth=1.0)
        handles.append(chance)
        names.append("Chance")
        ax.set_xlim(-0.02, 1.02)
        ax.set_ylim(-0.02, 1.02)
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlabel("False-positive rate")
        ax.set_ylabel("True-positive rate")
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.legend(handles, names, loc="lower right", frameon=True, framealpha=0.95,
                  edgecolor="none", fontsize=7.2)
        _panel_label(ax, next(letters))

    if cmp_raw is not None:
        ax = next(panel_iter)
        rows = _sequence(cmp_raw, "calibration.auc_comparison")
        ylabels: list[str] = []
        for i, entry in enumerate(rows):
            ctx = f"calibration.auc_comparison[{i}]"
            row = _mapping(entry, ctx)
            auc = _number(row.get("auc"), f"{ctx}.auc")
            lo = _number(row["ci_low"], f"{ctx}.ci_low") if row.get("ci_low") is not None else None
            hi = _number(row["ci_high"], f"{ctx}.ci_high") if row.get("ci_high") is not None else None
            if (lo is None) != (hi is None):
                raise FigureDataError(f"{ctx}: provide both ci_low and ci_high or neither")
            if lo is not None and not lo <= auc <= hi:  # type: ignore[operator]
                raise FigureDataError(f"{ctx}: require ci_low <= auc <= ci_high")
            baseline = bool(row.get("is_baseline", False))
            color = _SERIES_COLOURS[i % len(_SERIES_COLOURS)]
            y = len(rows) - 1 - i
            if lo is not None:
                ax.hlines(y, lo, hi, color=color, linewidth=1.6)
                ax.vlines([lo, hi], y - 0.12, y + 0.12, color=color, linewidth=1.2)
            ax.plot([auc], [y], marker="o" if not baseline else "s", markersize=7,
                    markerfacecolor="white" if baseline else color, markeredgecolor=color,
                    markeredgewidth=1.4, linestyle="none")
            ci_txt = f" [{lo:.2f}, {hi:.2f}]" if lo is not None else ""
            n_pos = _opt_int(row.get("n_positive"), f"{ctx}.n_positive")
            n_neg = _opt_int(row.get("n_negative"), f"{ctx}.n_negative")
            n_txt = f"\nn = {n_pos}/{n_neg} (pos/neg)" if n_pos is not None and n_neg is not None else ""
            ylabels.append(f"{_wrap(_text(row.get('label'), ctx + '.label'), 26)}\nAUC {auc:.2f}{ci_txt}{n_txt}")
        ax.axvline(0.5, color=_GREY, linestyle=":", linewidth=1.0)
        ax.set_yticks(range(len(rows)), list(reversed(ylabels)))
        ax.set_ylim(-0.7, len(rows) - 0.3)
        lows = [r.get("ci_low") if r.get("ci_low") is not None else r["auc"] for r in rows]
        ax.set_xlim(min(0.5, min(float(v) for v in lows)) - 0.04, 1.03)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.set_xlabel("ROC-AUC (dotted line: chance)")
        _panel_label(ax, next(letters))
    return fig


# --------------------------------------------------------------------------- #
# Figure 3 - truncation ablation
# --------------------------------------------------------------------------- #
def _fig_truncation(raw: Any) -> Figure:
    cfg = _mapping(raw, "truncation_ablation")
    ks = _number_list(cfg.get("k"), "truncation_ablation.k", min_len=2)
    if any(k <= 0 or k != int(k) for k in ks) or sorted(set(ks)) != sorted(ks):
        raise FigureDataError("truncation_ablation.k must be strictly positive, unique integers")
    ks_sorted = sorted(ks)
    fig = _new_figure(6.4, 4.3)
    ax = fig.add_subplot(1, 1, 1)
    handles: list[Any] = []
    names: list[str] = []
    all_values: list[float] = []
    for i, entry in enumerate(_sequence(cfg.get("series"), "truncation_ablation.series")):
        ctx = f"truncation_ablation.series[{i}]"
        series = _mapping(entry, ctx)
        values = _number_list(series.get("values"), f"{ctx}.values")
        if len(values) != len(ks):
            raise FigureDataError(f"{ctx}.values must have the same length as k")
        order = np.argsort(ks)
        all_values.extend(values)
        (line,) = ax.plot(np.asarray(ks)[order], np.asarray(values)[order],
                          color=_SERIES_COLOURS[i % len(_SERIES_COLOURS)],
                          marker=_MARKERS[i % len(_MARKERS)], markersize=5.5,
                          linestyle=_LINESTYLES[i % 2])
        handles.append(line)
        names.append(_text(series.get("label"), f"{ctx}.label"))
    for j, entry in enumerate(cfg.get("reference_lines") or []):
        ctx = f"truncation_ablation.reference_lines[{j}]"
        ref = _mapping(entry, ctx)
        value = _number(ref.get("value"), f"{ctx}.value")
        all_values.append(value)
        line = ax.axhline(value, color=_GREY if j % 2 == 0 else OKABE_ITO["yellow"],
                          linestyle=_LINESTYLES[2 + (j % 2)], linewidth=1.2)
        handles.append(line)
        names.append(f"{_text(ref.get('label'), ctx + '.label')} ({value:.2f})")
    optimal = _opt_int(cfg.get("optimal_k"), "truncation_ablation.optimal_k")
    if optimal is not None:
        line = ax.axvline(optimal, color=OKABE_ITO["black"], linestyle="--", linewidth=1.0, alpha=0.7)
        handles.append(line)
        names.append(f"Selected k = {optimal}")

    log_x = bool(cfg.get("log_x", ks_sorted[-1] / ks_sorted[0] >= 4))
    if log_x:
        ax.set_xscale("log", base=2)
    ax.xaxis.set_major_locator(FixedLocator(ks_sorted))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xticklabels([f"{int(k):,}" for k in ks_sorted])
    lo, hi = min(all_values), max(all_values)
    pad = 0.08 * ((hi - lo) or 1.0)
    ax.set_ylim(lo - pad, hi + pad)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=6))
    ax.set_xlabel(str(cfg.get("x_label") or "Prefix length k (tokens)"))
    ax.set_ylabel(str(cfg.get("y_label") or "Fidelity / ROC-AUC"))
    _outside_legend(fig, handles, names, ncol=2)
    _declutter_numeric_ticks(fig, ax, "x")
    return fig


# --------------------------------------------------------------------------- #
# Figure 4 - tissue safety scatter
# --------------------------------------------------------------------------- #
def _fig_tissue_safety(raw: Any) -> Figure:
    cfg = _mapping(raw, "tissue_safety")
    points = _sequence(cfg.get("points"), "tissue_safety.points")
    threshold = _number(cfg.get("threshold"), "tissue_safety.threshold")
    denominator = _opt_int(cfg.get("y_denominator"), "tissue_safety.y_denominator")
    if denominator is not None and denominator < 1:
        raise FigureDataError("tissue_safety.y_denominator must be >= 1")
    jitter = _number(cfg.get("jitter", 0.0), "tissue_safety.jitter")
    seed = _opt_int(cfg.get("jitter_seed", 0), "tissue_safety.jitter_seed") or 0
    rng = np.random.default_rng(seed)

    xs, ys, groups, ids, flagged = [], [], [], [], []
    for i, entry in enumerate(points):
        ctx = f"tissue_safety.points[{i}]"
        p = _mapping(entry, ctx)
        xs.append(_number(p.get("x"), f"{ctx}.x"))
        ys.append(_number(p.get("y"), f"{ctx}.y"))
        groups.append(_text(p.get("group"), f"{ctx}.group"))
        ids.append(_text(p.get("id"), f"{ctx}.id"))
        flagged.append(bool(p.get("label", False)))
    x_arr, y_arr = np.asarray(xs), np.asarray(ys)
    y_plot = y_arr + (rng.uniform(-jitter, jitter, size=len(y_arr)) * (~np.asarray(flagged)) if jitter else 0.0)

    order = list(cfg.get("group_order") or [])
    order += [g for g in dict.fromkeys(groups) if g not in order]
    missing = [g for g in set(groups) if g not in order]
    if missing:
        raise FigureDataError(f"tissue_safety.group_order lacks groups: {sorted(missing)}")

    fig = _new_figure(6.4, 4.8)
    ax = fig.add_subplot(1, 1, 1)
    y_top = max(float(np.max(y_plot)), threshold)
    y_bottom = min(float(np.min(y_plot)), 0.0)
    pad = 0.10 * ((y_top - y_bottom) or 1.0)
    ax.set_ylim(y_bottom - pad, y_top + pad)
    shade = ax.axhspan(threshold, y_top + pad, color=OKABE_ITO["vermillion"], alpha=0.08, linewidth=0)
    thr_line = ax.axhline(threshold, color=OKABE_ITO["vermillion"], linestyle="--", linewidth=1.2)

    handles: list[Any] = []
    names: list[str] = []
    groups_arr = np.asarray(groups)
    flagged_arr = np.asarray(flagged)
    for gi, group in enumerate(order):
        mask = (groups_arr == group) & ~flagged_arr
        count = int(np.sum(groups_arr == group))
        color = _SERIES_COLOURS[gi % len(_SERIES_COLOURS)]
        marker = _MARKERS[gi % len(_MARKERS)]
        if mask.any():
            sc = ax.scatter(x_arr[mask], y_plot[mask], s=26, color=color, marker=marker, alpha=0.75,
                            edgecolors="white", linewidths=0.4, zorder=3)
            handles.append(sc)
            names.append(f"{group} (n = {count})")
        fmask = (groups_arr == group) & flagged_arr
        if fmask.any():
            ax.scatter(x_arr[fmask], y_plot[fmask], s=70, color=color, marker="*",
                       edgecolors="black", linewidths=0.6, zorder=4)
            if not mask.any():
                handles.append(ax.scatter([], [], s=70, color=color, marker="*", edgecolors="black"))
                names.append(f"{group} (n = {count})")
    handles += [thr_line, shade]
    names += [str(cfg.get("threshold_label") or f"Veto threshold ({threshold:g})"), "Veto zone"]

    ax.set_xlabel(str(cfg.get("x_label") or "Efficacy score"))
    y_label = str(cfg.get("y_label") or "Tissue disruption")
    ax.set_ylabel(y_label + (f" (±{jitter:g} jitter on unlabelled points)" if jitter else ""))
    ax.xaxis.set_major_locator(MaxNLocator(nbins=7))
    if denominator is not None:
        top_count = int(math.floor((y_top + pad) * denominator))
        counts = list(range(int(math.ceil(y_bottom * denominator)), top_count + 1))
        counts = [c for c in counts if c >= 0] or [0]
        ax.yaxis.set_major_locator(FixedLocator([c / denominator for c in counts]))
        ax.set_yticklabels([f"{c}/{denominator}" for c in counts])
    else:
        ax.yaxis.set_major_locator(MaxNLocator(nbins=6))
    _outside_legend(fig, handles, names, ncol=2)

    if flagged_arr.any():
        idx = np.flatnonzero(flagged_arr)
        _place_labels(ax, fig, [(x_arr[i], y_plot[i]) for i in idx], [ids[i] for i in idx],
                      np.column_stack([x_arr, y_plot]))
    return fig


# --------------------------------------------------------------------------- #
# Orchestration
# --------------------------------------------------------------------------- #
def _finalize(fig: Figure, name: str) -> None:
    for ax in fig.axes:
        _declutter_numeric_ticks(fig, ax, "y")
    pairs = _overlapping_pairs(fig)
    if pairs:
        shown = "; ".join(f"{a!r} x {b!r}" for a, b in pairs[:5])
        raise FigureLayoutError(f"{name}: overlapping text detected: {shown}")


def _save(fig: Figure, stem: Path) -> list[Path]:
    stem.parent.mkdir(parents=True, exist_ok=True)
    paths: list[Path] = []
    options: dict[str, tuple[str, dict[str, Any]]] = {
        "png": ("png", {"dpi": _DPI, "metadata": {"Software": None}}),
        "svg": ("svg", {"metadata": {"Date": None}}),
        "pdf": ("pdf", {"metadata": {"Creator": None, "Producer": None, "CreationDate": None}}),
    }
    for suffix, (fmt, kwargs) in options.items():
        path = stem.with_suffix(f".{suffix}")
        fig.savefig(path, format=fmt, bbox_inches="tight", pad_inches=_PAD_INCHES, **kwargs)
        paths.append(path)
    return paths


_BUILDERS: tuple[tuple[str, str, Callable[[Any], Figure]], ...] = (
    ("cross_cohort_concordance", "fig1_cross_cohort_concordance", _fig_concordance),
    ("calibration", "fig2_calibration_roc_baselines", _fig_calibration),
    ("truncation_ablation", "fig3_truncation_ablation", _fig_truncation),
    ("tissue_safety", "fig4_tissue_safety", _fig_tissue_safety),
)


def generate_publication_figures(metrics_json_path: Path, output_dir: Path) -> list[Path]:
    """Render every figure whose section is present in ``metrics_json_path``.

    Returns the written ``.png``/``.svg``/``.pdf`` paths (three per figure, in a
    deterministic order).  Raises :class:`FigureDataError` for missing/invalid
    data and :class:`FigureLayoutError` if text overlap could not be resolved.
    """
    metrics_json_path = Path(metrics_json_path)
    output_dir = Path(output_dir)
    try:
        data = json.loads(metrics_json_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise FigureDataError(f"{metrics_json_path}: invalid JSON ({exc})") from exc
    data = _mapping(data, str(metrics_json_path))

    written: list[Path] = []
    with mpl.rc_context(_rc_params()):
        for key, stem, builder in _BUILDERS:
            if data.get(key) is None:
                continue
            fig = builder(data[key])
            _finalize(fig, stem)
            written.extend(_save(fig, output_dir / stem))
    if not written:
        known = ", ".join(key for key, _, _ in _BUILDERS)
        raise FigureDataError(f"{metrics_json_path}: no recognised section (expected one of: {known})")
    return written
