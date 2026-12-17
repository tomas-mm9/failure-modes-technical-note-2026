"""Four journal figures of the failure-modes technical note, drawn only from ``load_metrics()``.

Every plotted value, count, interval and label comes from the metrics dictionary built from the frozen
JSON artefacts; the only constants here are layout sizes, the Okabe-Ito palette and the chance level of a
ROC curve.  Output: 300-DPI PNG plus vector SVG and PDF per figure, width 6.3 in so that LaTeX includes
them at full text width without rescaling the 7--9 pt type.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from figure_helpers import (
    OKABE_ITO,
    _GREY,
    _finalize,
    _new_figure,
    _rc_params,
    _save,
)

__all__ = ["FIGURE_STEMS", "Route", "Step", "fig4_routes", "generate_failure_modes_figures"]

FIGURE_STEMS = (
    "fig1_cellgemma_modality_collapse",
    "fig2_boltz2_chirality_inversion",
    "fig3_vina_stereo_rescue_and_thermompnn",
    "fig4_prescreening_gates_impact",
)
WIDTH_IN = 6.3
BLUE, VERMILLION, GREEN = OKABE_ITO["blue"], OKABE_ITO["vermillion"], OKABE_ITO["green"]
ORANGE, SKY, PURPLE, BLACK = OKABE_ITO["orange"], OKABE_ITO["sky"], OKABE_ITO["purple"], OKABE_ITO["black"]
CHANCE = 0.5  # ROC-AUC of a random ranking (mathematical constant)


def _letter(ax: Any, letter: str) -> None:
    ax.text(-0.02, 1.04, letter, transform=ax.transAxes, fontsize=11, fontweight="bold", va="bottom", ha="right")


def _f(x: float, nd: int = 3) -> str:
    return f"{x:.{nd}f}"


def _ci_text(auc: float, ci: Sequence[float]) -> str:
    return f"{_f(auc)} [{_f(ci[0])}, {_f(ci[1])}]"


def _forest(ax: Any, rows: Sequence[Mapping[str, Any] | None], *, xlim: tuple[float, float] = (0.0, 1.07)) -> list[float]:
    """Horizontal point-and-whisker plot, rows drawn top to bottom.

    A row may be ``None`` (blank line) or ``{"header": text}`` (a group title written in the plotting area, which
    holds no marker).  Returns the y position of each header so callers can place extra labels beside it.
    """
    n = len(rows)
    ticks, labels, header_y = [], [], []
    for y, row in zip(range(n, 0, -1), rows):
        if row is None:
            continue
        if "header" in row:
            ax.text(xlim[0], y, row["header"], ha="left", va="center", fontsize=7.8, fontweight="bold", zorder=5,
                    bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.5})
            header_y.append(float(y))
            continue
        ax.plot(row["ci"], [y, y], color=row["color"], lw=1.4, solid_capstyle="butt", zorder=2, clip_on=False)
        ax.plot([row["auc"]], [y], marker=row["marker"], ms=5.2, color=row["color"], mfc=row["color"] if row.get("filled", True) else "white",
                mew=1.2, ls="none", zorder=3, clip_on=False)
        ticks.append(y)
        labels.append(row["label"])
    ax.axvline(CHANCE, color=_GREY, lw=0.8, ls=":", zorder=1)
    ax.set_yticks(ticks)
    ax.set_yticklabels(labels, fontsize=7.8)
    ax.set_ylim(0.4, n + 0.6)
    ax.set_xlim(*xlim)
    ax.set_xticks([0.0, 0.25, 0.5, 0.75, 1.0])
    ax.spines["bottom"].set_bounds(0.0, 1.0)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    return header_y


# --------------------------------------------------------------------------- #
# Figure 1
# --------------------------------------------------------------------------- #
X_SC = 1.35  # x position of the single-cell column in Figure 1a


def _fig1(m: Mapping[str, Any]) -> Figure:
    mash = m["mash"]
    sn, sc = mash["snrna"], mash["scrna"]
    fig = _new_figure(WIDTH_IN, 4.1)
    ax_a, ax_b = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1.3, 1.3]})

    rng = np.random.default_rng(20261216)  # jitter only; no data value depends on it
    for x, tokens, colour, marker in ((0, sn["tokens"], VERMILLION, "o"), (X_SC, sc["tokens"], BLUE, "s")):
        jitter = rng.uniform(-0.27, 0.27, len(tokens))
        med = float(np.median(tokens))
        ax_a.plot([x - 0.36, x + 0.36], [med, med], color=BLACK, lw=1.2, zorder=2)
        ax_a.scatter(x + jitter, tokens, s=17, color=colour, marker=marker, alpha=0.9, edgecolors="white", linewidths=0.4, zorder=3)
    ax_a.set_yscale("log")
    ax_a.set_xlim(-0.6, X_SC + 0.65)
    ax_a.set_ylim(2, 4200)
    ax_a.set_ylabel("Generated tokens per compound (log scale)")
    gs, gc = sn["gate"], sc["gate"]
    ax_a.set_xticks([0, X_SC])
    ax_a.set_xticklabels([
        f"snRNA-seq\nmedian {sn['tokens_median']:.0f}\n{gs['core_hits_top50']}/{gs['core_panel_n']} ECM genes\nin top 50",
        f"scRNA-seq\nmedian {sc['tokens_median']:.0f}\n{gc['core_hits_top50']}/{gc['core_panel_n']} ECM genes\nin top 50",
    ], fontsize=7.6, linespacing=1.25)
    ax_a.tick_params(axis="x", length=0)
    ax_a.axhline(sn["max_tokens"], color=_GREY, lw=0.8, ls="--")
    ax_a.axhline(sc["max_tokens"], color=_GREY, lw=0.8, ls="--")
    ax_a.text(X_SC + 0.63, sn["max_tokens"] * 1.12, f"{sn['max_tokens']}-token cap", fontsize=7.2, color=_GREY, ha="right", va="bottom")
    ax_a.text(X_SC, sc["max_tokens"] * 1.45, f"{sc['n_hit_token_cap']}/{sc['n_generations']} at the cap", fontsize=7.4, ha="center", va="bottom")
    ax_a.text(-0.5, sc["max_tokens"] * 1.1, f"{sc['max_tokens']}-token cap", fontsize=7.2, color=_GREY, ha="left", va="bottom")
    _letter(ax_a, "a")

    ci = lambda blk: [blk["ci95"][0], blk["ci95"][1]]  # noqa: E731
    base, l13, l13dd = mash["baselines"], mash["baselines"]["l1000_13"], mash["baselines"]["l1000_13_dd"]
    rows = [
        {"label": f"snRNA, DD score ({sn['max_tokens']}-token cap)", "auc": sn["auc_dd_k2048"]["auc"], "ci": ci(sn["auc_dd_k2048"]), "color": VERMILLION, "marker": "o"},
        {"label": f"snRNA, ECM-panel score ({sn['max_tokens']}-token cap)", "auc": sn["auc_ecm43_k2048"]["auc"], "ci": ci(sn["auc_ecm43_k2048"]), "color": VERMILLION, "marker": "o", "filled": False},
        {"label": f"scRNA, DD score ({sc['max_tokens']}-token cap)", "auc": sc["auc_dd"]["auc"], "ci": ci(sc["auc_dd"]), "color": BLUE, "marker": "s"},
        {"label": f"scRNA, ECM-panel score ({sc['max_tokens']}-token cap)", "auc": sc["auc_ecm43"]["auc"], "ci": ci(sc["auc_ecm43"]), "color": BLUE, "marker": "s", "filled": False},
        {"label": "scRNA, DD score, shuffled sentences", "auc": sc["auc_shuffled"]["auc"], "ci": ci(sc["auc_shuffled"]), "color": _GREY, "marker": "D"},
        {"label": f"ECFP4 similarity (n = {base['ecfp4_all24']['n']})", "auc": base["ecfp4_all24"]["auc"], "ci": ci(base["ecfp4_all24"]), "color": ORANGE, "marker": "^"},
        {"header": f"The {l13['n']} compounds with L1000 signatures"},
        {"label": "L1000, ECM-panel score", "auc": l13["auc"], "ci": ci(l13), "color": GREEN, "marker": "v", "filled": False},
        {"label": "L1000, DD score", "auc": l13dd["auc"], "ci": ci(l13dd), "color": GREEN, "marker": "v"},
        {"label": "scRNA, ECM-panel score", "auc": sc["auc_ecm43_l1000_subset"]["auc"], "ci": ci(sc["auc_ecm43_l1000_subset"]), "color": BLUE, "marker": "s", "filled": False},
        {"label": "scRNA, DD score", "auc": sc["auc_dd_l1000_subset"]["auc"], "ci": ci(sc["auc_dd_l1000_subset"]), "color": BLUE, "marker": "s"},
    ]
    _forest(ax_b, rows)
    ax_b.set_xlabel("ROC-AUC (95% bootstrap CI)")
    _letter(ax_b, "b")
    return fig


# --------------------------------------------------------------------------- #
# Figure 2
# --------------------------------------------------------------------------- #
def _cut_titles(boltz: Mapping[str, Any]) -> tuple[tuple[str, str], ...]:
    """Row titles of the three pre-specified cuts, with the class sizes read from the AUC records."""
    names = (("stage1", "Stage 1"), ("acid", "Acid test"), ("full", "Full panel"))
    return tuple((key, f"{name} ({boltz[key]['iptm']['n_pos']} v {boltz[key]['iptm']['n_neg']})") for key, name in names)


_GROUPS = (
    ("positive", "Positives", lambda c: c["y"] == 1),
    ("hard", "Hard polar\nnegatives", lambda c: c["stratum"] == "negative_hard_polar_analogue"),
    ("other", "Other\nnegatives", lambda c: c["y"] == 0 and c["stratum"] != "negative_hard_polar_analogue"),
)


def _fig2(m: Mapping[str, Any]) -> Figure:
    f = m["fabry"]
    fig = _new_figure(WIDTH_IN, 3.5)
    ax_a, ax_b = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1.25, 1.0]})

    x = 0.0
    centres, names = [], []
    pos_of: dict[str, float] = {}
    for _, name, pred in _GROUPS:
        members = sorted((c for c in f["compounds"] if pred(c)), key=lambda c: c["id"])
        xs = [x + i for i in range(len(members))]
        for c, xi in zip(members, xs):
            pos_of[c["id"]] = xi
            if c["inverted"]:
                ax_a.scatter([xi], [c["iptm"]], s=34, marker="D", color=VERMILLION, zorder=3, linewidths=0)
            else:
                ax_a.scatter([xi], [c["iptm"]], s=26, marker="o", color=BLUE, zorder=3, linewidths=0)
        centres.append(float(np.mean(xs)))
        names.append(f"{name}\nn = {len(members)}")
        x = xs[-1] + 2.2
    ax_a.set_xticks(centres)
    ax_a.set_xticklabels(names, fontsize=7.4, linespacing=1.2)
    ax_a.tick_params(axis="x", length=0)
    ax_a.set_xlim(-1.0, x - 1.4)
    lo = min(c["iptm"] for c in f["compounds"])
    ax_a.set_ylim(math.floor(lo * 20) / 20 - 0.01, 1.0)
    ax_a.set_ylabel("Boltz-2 ipTM")
    handles = [Line2D([], [], marker="o", color=BLUE, ls="none", ms=5, label="Stereochemistry intact"),
               Line2D([], [], marker="D", color=VERMILLION, ls="none", ms=5.4, label="At least one CIP centre inverted")]
    n_inv = f["inversion"]["n"]
    ax_a.legend(handles=handles, loc="lower left", frameon=False, fontsize=7.4, borderaxespad=0.2, handletextpad=0.4,
                title=f"{n_inv}/{f['inversion']['of']} poses vetoed by the gate", title_fontsize=7.6, alignment="left")
    dgj = next(c for c in f["compounds"] if c["id"] == "FAB-POS-01")
    dnj = next(c for c in f["compounds"] if c["id"] == "FAB-NEG-08")
    y_free = ax_a.get_ylim()[0] + 0.62 * (1.0 - ax_a.get_ylim()[0])  # open band between the cluster and the low negatives
    ax_a.annotate(f"DGJ (crystal ligand)\nipTM {_f(dgj['iptm'])}", xy=(pos_of[dgj["id"]], dgj["iptm"] - 0.004), xytext=(pos_of[dgj["id"]] - 0.45, y_free),
                  fontsize=7.4, ha="left", va="top",
                  arrowprops={"arrowstyle": "-", "lw": 0.7, "color": BLACK, "shrinkA": 1, "shrinkB": 3, "relpos": (0.06, 1.0)})
    ax_a.annotate(f"DNJ, gluco isomer\nipTM {_f(dnj['iptm'])}; pose is DGJ", xy=(pos_of[dnj["id"]], dnj["iptm"] - 0.004),
                  xytext=(pos_of[dnj["id"]] - 5.2, y_free), fontsize=7.4, ha="left", va="top",
                  arrowprops={"arrowstyle": "-", "lw": 0.7, "color": BLACK, "shrinkA": 1, "shrinkB": 3})
    _letter(ax_a, "a")

    cuts = _cut_titles(f["boltz"])
    rows: list[Any] = []
    for cut, title in cuts:
        b = f["boltz"][cut]
        rows += [
            {"header": title},
            {"label": "ipTM", "auc": b["iptm"]["auc"], "ci": b["iptm"]["ci95"], "color": BLUE, "marker": "o"},
            {"label": "Combined", "auc": b["combined"]["auc"], "ci": b["combined"]["ci95"], "color": SKY, "marker": "s"},
            {"label": "ECFP4", "auc": b["ecfp4"]["auc"], "ci": b["ecfp4"]["ci95"], "color": ORANGE, "marker": "^"},
        ]
    _forest(ax_b, rows)
    ax_b.set_xlabel("ROC-AUC (95% bootstrap CI)")
    _letter(ax_b, "b")
    return fig


# --------------------------------------------------------------------------- #
# Figure 3
# --------------------------------------------------------------------------- #
def _fig3(m: Mapping[str, Any]) -> Figure:
    f = m["fabry"]
    fig = _new_figure(WIDTH_IN, 3.2)
    ax_a, ax_b = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1.0, 1.15]})

    cuts = _cut_titles(m["fabry"]["boltz"])
    rows: list[Any] = []
    for cut, title in cuts:
        bz, v = f["boltz"][cut], f["vina"]["roc"][cut]
        rows += [
            {"header": title},
            {"label": "Boltz-2 combined", "auc": bz["combined"]["auc"], "ci": bz["combined"]["ci95"], "color": BLUE, "marker": "o"},
            {"label": "Vina, stereo-faithful", "auc": v["combined"]["auc"], "ci": v["combined"]["ci95"], "color": GREEN, "marker": "s"},
            {"label": "Vina energy alone", "auc": v["vina_raw"]["auc"], "ci": v["vina_raw"]["ci95"], "color": GREEN, "marker": "s", "filled": False},
            {"label": "ECFP4", "auc": v["ecfp4"]["auc"], "ci": v["ecfp4"]["ci95"], "color": ORANGE, "marker": "^"},
        ]
    header_y = _forest(ax_a, rows)
    thr = f["vina"]["acid_threshold"]
    ax_a.plot([thr, thr], [0.4, len(rows) + 0.6], color=BLACK, lw=0.8, ls="--", zorder=1)
    acid_header = header_y[1]
    ax_a.text(thr + 0.015, acid_header, f"threshold {thr:.2f}", fontsize=7.4, ha="left", va="center")
    ax_a.set_xlabel("ROC-AUC (95% bootstrap CI)")
    _letter(ax_a, "a")

    st = f["stability"]
    order = (("strict_core", "Amenable"), ("catalytic_site", "Catalytic"), ("pathogenic_not_on_label", "Off-label"))
    colours = (BLUE, VERMILLION, ORANGE)
    rng = np.random.default_rng(20261216)
    for i, ((key, _), colour) in enumerate(zip(order, colours)):
        vals = np.asarray(st["by_class"][key]["values"])
        ax_b.scatter(i + rng.uniform(-0.2, 0.2, len(vals)), vals, s=11, color=colour, alpha=0.8, linewidths=0, zorder=3)
        q = st["by_class"][key]
        ax_b.plot([i - 0.3, i + 0.3], [q["median"]] * 2, color=BLACK, lw=1.8, zorder=4)
        ax_b.plot([i, i], [q["q1"], q["q3"]], color=BLACK, lw=0.9, zorder=2)
    ax_b.axhline(0.0, color=_GREY, lw=0.7, ls=":", zorder=1)
    ax_b.set_xticks(range(len(order)))
    ax_b.set_xticklabels([f"{lab}\nn = {st['by_class'][k]['n']}\nmedian {_f(st['by_class'][k]['median'])}" for (k, lab) in order], fontsize=7.4, linespacing=1.2)
    ax_b.tick_params(axis="x", length=0)
    ax_b.set_xlim(-0.6, len(order) - 0.4)
    ax_b.set_ylabel("ThermoMPNN predicted \u0394\u0394G (kcal/mol)")
    _letter(ax_b, "b")
    return fig


# --------------------------------------------------------------------------- #
# Figure 4
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class Step:
    """One box of a route: ``kind`` fixes its place in the order of checks, ``where`` says which processor runs it."""

    kind: str
    title: str
    where: str
    notes: tuple[str, ...] = ()


@dataclass(frozen=True)
class Route:
    name: str
    label: str
    steps: tuple[Step, ...]


def fig4_routes(m: Mapping[str, Any]) -> tuple[Route, ...]:
    """The two routes of Figure 4a, with every count read from the metrics.

    A pose cannot be vetoed before it exists, and the gates belong to different modalities, so the transcriptomic route holds
    only the modality gate (before any GPU time) and the structural route holds the stereochemistry gate twice: on the
    conformers before docking and on the returned 3D poses before scoring.
    """
    mash, fab = m["mash"], m["fabry"]
    gs, gc, vina, inv = mash["snrna"]["gate"], mash["scrna"]["gate"], fab["vina"], fab["inversion"]
    n = fab["panel"]["n"]
    panel = Step("panel", "Frozen panel\nand rules", "n = " + str(n))
    screening = Step("screening", "Screening", "not started")
    transcriptomic = Route("transcriptomic", "Transcriptomic route (CellGemma-E4B)", (
        panel,
        Step("gate_modality", "Modality\ngate", "CPU, before GPU time", (
            f"snRNA-seq: refused, {gs['core_hits_top50']}/{gs['core_panel_n']} ECM genes, {100 * gs['long_gene_frac_top50']:.0f}% long",
            f"scRNA-seq: accepted, {gc['core_hits_top50']}/{gc['core_panel_n']} ECM genes, {100 * gc['long_gene_frac_top50']:.0f}% long")),
        Step("calibration", "Calibration", "GPU"),
        screening,
    ))
    structural = Route("structural", "Structural route (Boltz-2 and Vina)", (
        panel,
        Step("gate_conformers", "Stereochemistry\ngate: conformers", "CPU, before docking",
             (f"{vina['ligands_all_conformers_pass']}/{n} ligands accepted",)),
        Step("calibration", "Calibration", "Boltz-2: GPU\nVina: CPU"),
        Step("gate_poses", "Stereochemistry\ngate: 3D poses", "CPU, before scoring", (
            f"Boltz-2 poses: {inv['n']}/{inv['of']} vetoed", f"Vina poses: {vina['poses_pass']}/{vina['poses_total']} accepted")),
        screening,
    ))
    return transcriptomic, structural


_FIG4_SLOT = {"panel": 0, "gate_modality": 1, "gate_conformers": 1, "calibration": 2, "gate_poses": 3, "screening": 4}
_FIG4_COLOUR = {"panel": BLACK, "gate_modality": BLUE, "gate_conformers": GREEN, "calibration": BLACK, "gate_poses": GREEN, "screening": _GREY}


def _draw_route(ax: Any, route: Route, *, y_label: float, y0: float, h: float = 25.0) -> None:
    """Boxes in fixed columns (so that the two routes align), arrows between consecutive steps, notes under the boxes."""
    slot_w = 17.0
    gap = (100.0 - 5 * slot_w) / 4
    ax.text(0.0, y_label, route.label, ha="left", va="center", fontsize=7.8, fontweight="bold")
    previous = None
    for step in route.steps:
        x = _FIG4_SLOT[step.kind] * (slot_w + gap)
        colour = _FIG4_COLOUR[step.kind]
        ax.add_patch(mpl.patches.Rectangle((x, y0), slot_w, h, fill=False, ec=colour, lw=1.3, ls="--" if step.kind == "screening" else "-"))
        ax.text(x + slot_w / 2, y0 + h - 2.0, step.title, ha="center", va="top", fontsize=7.2, linespacing=1.15)
        ax.text(x + slot_w / 2, y0 + 1.8, step.where, ha="center", va="bottom", fontsize=6.3, color="#404040", linespacing=1.1)
        if previous is not None:
            ax.annotate("", xy=(x, y0 + h / 2), xytext=(previous, y0 + h / 2),
                        arrowprops={"arrowstyle": "-|>", "lw": 0.9, "color": BLACK, "shrinkA": 0, "shrinkB": 0})
        previous = x + slot_w
        if step.notes:
            ax.text(x, y0 - 2.5, "\n".join(step.notes), ha="left", va="top", fontsize=6.8, linespacing=1.3)


def _fig4(m: Mapping[str, Any]) -> Figure:
    mash, fab = m["mash"], m["fabry"]
    cap = m["campaign_cap_ccu"]
    fig = _new_figure(WIDTH_IN, 3.55)
    ax_a, ax_b = fig.subplots(2, 1, gridspec_kw={"height_ratios": [2.15, 1.0]})

    ax_a.set_xlim(0, 100)
    ax_a.set_ylim(11, 113)
    ax_a.set_xticks([])
    ax_a.set_yticks([])
    ax_a.axis("off")
    transcriptomic, structural = fig4_routes(m)
    _draw_route(ax_a, transcriptomic, y_label=110.0, y0=81.0)
    _draw_route(ax_a, structural, y_label=57.0, y0=28.0)
    _letter(ax_a, "a")

    ys = {"Liver fibrosis": 1.0, "Fabry disease": 0.0}
    parts = {
        "Liver fibrosis": [("Aborted attempt", mash["ccu"]["aborted_attempt_1"], VERMILLION), ("Completed attempt", mash["ccu"]["completed_attempt_2"], BLUE),
                           ("Single-cell diagnostic", mash["ccu"]["option_a_k384"], ORANGE)],
        "Fabry disease": [("Smoke test", fab["ccu"]["s0"], GREEN), ("Stage 1 run", fab["ccu"]["s1"], SKY)],
    }
    totals = {"Liver fibrosis": mash["ccu"]["total"], "Fabry disease": fab["ccu"]["total"]}
    seen: set[str] = set()
    handles = []
    for name, y in ys.items():
        left = 0.0
        for label, val, colour in parts[name]:
            ax_b.barh(y, val, left=left, height=0.46, color=colour, ec="white", lw=0.8, zorder=3)
            if label not in seen:
                seen.add(label)
                handles.append(mpl.patches.Patch(color=colour, label=label))
            left += val
        ax_b.barh(y, cap, height=0.46, fill=False, ec=_GREY, lw=1.0, ls="-", zorder=2)
        pct = 100 * totals[name] / cap
        ax_b.text(cap * 0.5 + 0.0, y + 0.34, f"{totals[name]:.2f} CCU spent \u2248 {pct:.0f}% of the {cap:.0f} CCU cap", ha="center", va="bottom", fontsize=7.4)
    ax_b.set_yticks(list(ys.values()))
    ax_b.set_yticklabels(list(ys.keys()), fontsize=7.8)
    ax_b.tick_params(axis="y", length=0)
    ax_b.set_ylim(-0.55, 1.75)
    ax_b.set_xlim(0, cap)
    ax_b.set_xlabel("GPU compute units (CCU) spent before the campaign was stopped")
    ax_b.spines["left"].set_visible(False)
    ax_b.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.46), ncol=5, frameon=False, fontsize=7.4, handlelength=1.2, columnspacing=0.9)
    _letter(ax_b, "b")
    return fig


_BUILDERS = (_fig1, _fig2, _fig3, _fig4)


def generate_failure_modes_figures(metrics: Mapping[str, Any], output_dir: Path) -> list[Path]:
    """Write the four figures (PNG 300 DPI, SVG, PDF) into ``output_dir``; returns the 12 paths."""
    written: list[Path] = []
    with mpl.rc_context(_rc_params()):
        for stem, builder in zip(FIGURE_STEMS, _BUILDERS):
            fig = builder(metrics)
            _finalize(fig, stem)
            saved = _save(fig, Path(output_dir) / stem)
            for path in saved:
                if path.suffix == ".svg":
                    _readable_svg_ids(path)
            written.extend(saved)
    return written


_SVG_HASH_ID = re.compile(r"\bp[0-9a-f]{10}\b")


def _readable_svg_ids(path: Path) -> None:
    """Replace matplotlib's hashed clip-path ids by ``clip1``, ``clip2``...

    The hashes are random-looking strings that identifier scanners mistake for chemical notation, and sequential ids
    make the SVG byte-for-byte reproducible.
    """
    text = path.read_text(encoding="utf-8")
    order: dict[str, str] = {}
    for match in _SVG_HASH_ID.finditer(text):
        order.setdefault(match.group(0), f"clip{len(order) + 1}")
    path.write_text(_SVG_HASH_ID.sub(lambda m: order[m.group(0)], text), encoding="utf-8")
