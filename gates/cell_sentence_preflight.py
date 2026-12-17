"""Pre-GPU compatibility gate for cell-sentence prompts (0 CCU, CPU only, fully offline).

CHECKPOINT_02 of ``mash-fibrosis`` failed because the activated-HSC sentence came from a
single-nucleus cohort: 0/43 core liver ECM genes in its Top 50, a Top 50 made of long
intron-rich nuclear transcripts, and an early-EOS collapse of the generator. This gate refuses
to authorise a GPU run unless every sentence it would send is compatible with the whole-cell
(scRNA-seq) regime the generator was calibrated on.

Checks per state (``role`` decides which apply):

=============================  =========  =======  ========
check                          primary    control  shuffled
=============================  =========  =======  ========
modality is scRNA-seq          yes        yes      yes
core panel hits, Top 50/200    yes        no       no
long nuclear gene dominance    yes        yes      no
MT-/ribosomal/lncRNA in Top50  yes        yes      no
annotation covers the Top 50   yes        yes      no
=============================  =========  =======  ========

The gate only ever sees gene symbols and opaque state names; errors carry state names and
failure codes, never gene lists.
"""
from __future__ import annotations

import math
import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import Any, Literal

from modality_compatibility_gate import (
    GateRules,
    RankingInput,
    evaluate_gate,
)

Role = Literal["primary", "control", "shuffled"]

DEFAULT_ANNOTATION_PATH = Path(__file__).resolve().parent / "data" / "gene_span_biotype_grch38.tsv"

# Alias pairs seen across annotation vintages for the core panel.
_CORE_ALIASES = {"CCN2": "CTGF", "CTGF": "CCN2"}

_NONCODING_BIOTYPES = frozenset(
    {
        "lncRNA", "lincRNA", "antisense", "processed_transcript", "sense_intronic",
        "sense_overlapping", "bidirectional_promoter_lncRNA", "3prime_overlapping_ncrna",
        "macro_lncRNA", "miRNA", "snRNA", "snoRNA", "scaRNA", "rRNA", "misc_RNA",
        "vault_RNA", "ribozyme", "Mt_tRNA", "Mt_rRNA", "sRNA", "scRNA",
    }
)
_NUCLEAR_LNCRNAS = frozenset({"FIRRE", "FTX", "KCNQ1OT1", "MALAT1", "MEG3", "NEAT1", "TSIX", "XIST"})

_MITO_RE = re.compile(r"^(MT-|MTRNR2L\d)")
# Ribosomal proteins: RPS6, RPS27A, RPL13A, RPL36AL, RPS4Y1, RPLP0, RPSA, MRPL33, MRPS18A ...
# ``RPS6K*`` are kinases and are carved out explicitly.
_RIBO_RE = re.compile(r"^(M?RP[SL]\d+[A-Z]{0,2}\d*|RPSA|RPLP[012])$")
_NONCODING_NAME_RE = re.compile(
    r"^(LINC\d+|LOC\d+|ENSG\d+|MIR\d+(HG)?|SNOR[AD]\d+|RP\d+-\d+|(AC|AL|AP|AF)\d{6}\.\d+)"
    r"|(-AS\d+|-IT\d+|-OT\d+)$"
)


# --------------------------------------------------------------------------- #
# annotation
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class GeneAnnotation:
    """Genomic span (bp, introns included) and gene biotype, keyed by upper-case symbol."""

    span_bp: Mapping[str, int]
    biotype: Mapping[str, str]


def load_gene_annotation(path: str | Path | None = None) -> GeneAnnotation:
    """Load the versioned Ensembl-derived table (``config/gene_span_biotype_grch38.tsv.gz``)."""
    return _load_annotation_cached(str(path) if path is not None else str(DEFAULT_ANNOTATION_PATH))


@lru_cache(maxsize=4)
def _load_annotation_cached(path: str) -> GeneAnnotation:
    span: dict[str, int] = {}
    biotype: dict[str, str] = {}
    with open(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            symbol, span_bp, bt = line.rstrip("\n").split("\t")
            span[symbol] = int(span_bp)
            biotype[symbol] = bt
    if not span:
        raise ValueError(f"Gene annotation table {path} is empty.")
    return GeneAnnotation(span_bp=span, biotype=biotype)


# --------------------------------------------------------------------------- #
# vocabulary helpers
# --------------------------------------------------------------------------- #
def normalize_modality(label: str | None) -> Literal["scRNA-seq", "snRNA-seq", "unknown"]:
    """Map free-text assay labels to a canonical modality; anything unclear is ``unknown``."""
    if not label:
        return "unknown"
    t = re.sub(r"[^a-z0-9]+", "", str(label).lower())
    # Nuclei first: "single-nucleus" must never be read as "single-cell".
    if "nucle" in t or "snrna" in t:
        return "snRNA-seq"
    if "scrna" in t or "singlecell" in t or "wholecell" in t:
        return "scRNA-seq"
    return "unknown"


def classify_gene(symbol: str, annotation: GeneAnnotation | None = None) -> frozenset[str]:
    """Return the hygiene flags of a symbol: ``mitochondrial``, ``ribosomal``, ``noncoding``."""
    s = symbol.strip().upper()
    flags: set[str] = set()
    if _MITO_RE.match(s):
        flags.add("mitochondrial")
    if not s.startswith("RPS6K") and _RIBO_RE.match(s):
        flags.add("ribosomal")
    if s in _NUCLEAR_LNCRNAS or _NONCODING_NAME_RE.search(s):
        flags.add("noncoding")
    if annotation is not None and annotation.biotype.get(s) in _NONCODING_BIOTYPES:
        flags.add("noncoding")
    return frozenset(flags)


# --------------------------------------------------------------------------- #
# thresholds, specs, verdicts
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class GateThresholds:
    """Defaults calibrated on CHECKPOINT_02: GSE212837 snRNA HSC Top 50 = 0/43 core genes and
    82 % genes spanning >= 200 kb; GSE136103 scRNA HSC Top 50 = 11/43 and 4 % (genome-wide
    protein-coding base rate: 7.7 %)."""

    required_modality: str = "scRNA-seq"
    min_core_frac_top50: float = 0.10  # 5 of 43
    min_core_frac_top200: float = 0.15  # 7 of 43
    long_gene_bp: int = 200_000
    max_long_gene_frac_top50: float = 0.30
    max_long_gene_frac_top200: float = 0.30
    min_annotated_frac_top50: float = 0.70
    max_noncoding_in_top50: int = 0


@dataclass(frozen=True)
class StateSpec:
    name: str
    modality: str | None
    sentence: Sequence[str]
    role: Role = "control"


@dataclass(frozen=True)
class StateVerdict:
    name: str
    role: Role
    authorized: bool
    failures: tuple[str, ...]
    metrics: Mapping[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class GateReport:
    authorized: bool
    verdicts: tuple[StateVerdict, ...]
    failed_states: tuple[str, ...]
    run_failures: tuple[str, ...]


class ModalityGateError(RuntimeError):
    """Raised when a GPU run must not start. The message holds state names and codes only."""


# --------------------------------------------------------------------------- #
# generic gate (independent safety net, thresholds NOT derived from ``GateThresholds``)
# --------------------------------------------------------------------------- #
def _generic_gate_rules(n_core: int) -> GateRules:
    """Panel-size-scaled floors, fixed here on purpose so relaxing ``GateThresholds`` cannot lower them.

    For the 43-gene core panel they reproduce the generic defaults (block < 5 / 7, warn < 8 / 10).
    """
    def need(frac: float) -> int:
        return math.ceil(frac * n_core)

    return GateRules(
        required_modality="single_cell",
        block_min_panel_hits_top50=need(0.10),
        warn_min_panel_hits_top50=need(0.18),
        block_min_panel_hits_top200=need(0.15),
        warn_min_panel_hits_top200=need(0.23),
        excluded_prefixes=("MT-", "MTRNR2L", "RPL", "RPS"),
        excluded_symbols=_NUCLEAR_LNCRNAS,
        symbol_aliases=tuple((a, b) for a, b in _CORE_ALIASES.items() if a < b),
    )


def _generic_gate(spec: StateSpec, modality: str, core_panel: Sequence[str]):
    """Second opinion from ``modality_compatibility_gate``; ``None`` when its input cannot be formed."""
    generic_modality = {"scRNA-seq": "single_cell", "snRNA-seq": "single_nucleus"}.get(modality)
    if generic_modality is None or not core_panel:
        return None
    return evaluate_gate(
        RankingInput(ranked_symbols=tuple(spec.sentence), target_panel=tuple(core_panel), modality=generic_modality),
        _generic_gate_rules(len(core_panel)),
    )


# --------------------------------------------------------------------------- #
# evaluation
# --------------------------------------------------------------------------- #
def _core_hits(top: Iterable[str], core_panel: Sequence[str]) -> int:
    present = {g.upper() for g in top}
    hits = 0
    for gene in core_panel:
        g = gene.upper()
        if g in present or _CORE_ALIASES.get(g) in present:
            hits += 1
    return hits


def _long_frac(top: Sequence[str], annotation: GeneAnnotation, long_bp: int) -> float:
    if not top:
        return 0.0
    return sum(annotation.span_bp.get(g.upper(), 0) >= long_bp for g in top) / len(top)


def evaluate_state(
    spec: StateSpec,
    *,
    core_panel: Sequence[str],
    annotation: GeneAnnotation,
    thresholds: GateThresholds = GateThresholds(),
) -> StateVerdict:
    failures: list[str] = []
    metrics: dict[str, Any] = {}

    modality = normalize_modality(spec.modality)
    metrics["modality"] = modality
    if modality == "unknown":
        failures.append("MODALITY_UNKNOWN")
    elif modality != thresholds.required_modality:
        failures.append("MODALITY_MISMATCH")

    if spec.role != "shuffled":
        top50 = [g.upper() for g in spec.sentence[:50]]
        top200 = [g.upper() for g in spec.sentence[:200]]

        known = sum(g in annotation.span_bp for g in top50) / max(len(top50), 1)
        metrics["annotated_frac_top50"] = round(known, 4)
        if known < thresholds.min_annotated_frac_top50:
            failures.append("ANNOTATION_COVERAGE_LOW")

        n_bad = sum(bool(classify_gene(g, annotation)) for g in top50)
        metrics["noncoding_or_mt_ribo_top50"] = n_bad
        if n_bad > thresholds.max_noncoding_in_top50:
            failures.append("NONCODING_IN_TOP50")

        f50 = _long_frac(top50, annotation, thresholds.long_gene_bp)
        f200 = _long_frac(top200, annotation, thresholds.long_gene_bp)
        metrics["long_gene_frac_top50"] = round(f50, 4)
        metrics["long_gene_frac_top200"] = round(f200, 4)
        if f50 > thresholds.max_long_gene_frac_top50 or f200 > thresholds.max_long_gene_frac_top200:
            failures.append("LONG_NUCLEAR_INTRON_DOMINANCE")

        if spec.role == "primary":
            n_core = len(core_panel)
            hits50, hits200 = _core_hits(top50, core_panel), _core_hits(top200, core_panel)
            metrics.update(core_panel_n=n_core, core_hits_top50=hits50, core_hits_top200=hits200)
            if hits50 < math.ceil(thresholds.min_core_frac_top50 * n_core):
                failures.append("CORE_PANEL_TOP50_LOW")
            if hits200 < math.ceil(thresholds.min_core_frac_top200 * n_core):
                failures.append("CORE_PANEL_TOP200_LOW")

            decision = _generic_gate(spec, modality, core_panel)
            if decision is not None:
                metrics["generic_gate_policy"] = decision.policy
                metrics["generic_gate_codes"] = tuple(r.code for r in decision.reasons)
                if decision.blocked:
                    failures.append("GENERIC_GATE_BLOCK")

    return StateVerdict(
        name=spec.name,
        role=spec.role,
        authorized=not failures,
        failures=tuple(failures),
        metrics=metrics,
    )


def evaluate_gpu_run(
    specs: Sequence[StateSpec],
    *,
    core_panel: Sequence[str],
    annotation: GeneAnnotation,
    thresholds: GateThresholds = GateThresholds(),
) -> GateReport:
    verdicts = tuple(
        evaluate_state(s, core_panel=core_panel, annotation=annotation, thresholds=thresholds) for s in specs
    )
    run_failures = [] if any(s.role == "primary" for s in specs) else ["NO_PRIMARY_STATE"]
    failed = tuple(v.name for v in verdicts if not v.authorized)
    return GateReport(
        authorized=not failed and not run_failures,
        verdicts=verdicts,
        failed_states=failed,
        run_failures=tuple(run_failures),
    )


def assert_gpu_run_authorized(report: GateReport) -> None:
    """Raise :class:`ModalityGateError` unless every state passed. Opaque: names and codes only."""
    if report.authorized:
        return
    parts = [f"{v.name}: {', '.join(v.failures)}" for v in report.verdicts if not v.authorized]
    parts += list(report.run_failures)
    raise ModalityGateError("GPU run NOT authorized by cell_sentence_preflight -> " + "; ".join(parts))


# --------------------------------------------------------------------------- #
# sentence-document adapter
# --------------------------------------------------------------------------- #
def _infer_role(name: str) -> Role:
    low = name.lower()
    if "shuffled" in low:
        return "shuffled"
    if "activated" in low:
        return "primary"
    return "control"


def specs_from_sentence_document(
    doc: Mapping[str, Any],
    *,
    modality_override: str | None = None,
    roles: Mapping[str, Role] | None = None,
) -> list[StateSpec]:
    """Build specs from a ``cell_sentences_*.json`` document.

    Modality is taken from the override, else the state's own ``modality``, else the document's;
    a document that declares none yields ``unknown`` and is therefore blocked.
    """
    specs = []
    for name, state in doc["states"].items():
        modality = modality_override or state.get("modality") or doc.get("modality")
        role = (roles or {}).get(name) or _infer_role(name)
        specs.append(StateSpec(name=name, modality=modality, sentence=list(state["cell_sentence_top1000"]), role=role))
    return specs
