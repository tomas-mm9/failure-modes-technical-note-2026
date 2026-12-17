"""Modality compatibility gate for ranked symbol lists.

Decides, before an expensive batch job runs, whether an ordered list of symbols
(best first) is compatible with the distribution a downstream consumer was
calibrated on. Pure, deterministic, offline, and free of global mutable state.
"""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

__all__ = [
    "Modality",
    "GatePolicy",
    "ReasonCode",
    "Severity",
    "GateRules",
    "RankingInput",
    "GateReason",
    "GateMetrics",
    "GateDecision",
    "GateBlockedError",
    "evaluate_gate",
    "raise_if_blocked",
]

Modality = Literal["single_cell", "single_nucleus"]
GatePolicy = Literal["PASS", "WARN", "BLOCK_GPU"]
Severity = Literal["WARN", "BLOCK_GPU"]
ReasonCode = Literal[
    "MODALITY_MISMATCH",
    "PANEL_COVERAGE_TOP50_LOW",
    "PANEL_COVERAGE_TOP200_LOW",
    "EXCLUDED_FRACTION_TOP50_HIGH",
    "EXCLUDED_FRACTION_TOP200_HIGH",
    "RANKING_TOO_SHORT",
]

_MODEL_CONFIG = ConfigDict(frozen=True, extra="forbid")
_TOP_KS: tuple[int, int] = (50, 200)


def _normalise(symbol: str) -> str:
    """Strip surrounding whitespace and upper-case a symbol."""
    return symbol.strip().upper()


# --------------------------------------------------------------------------- #
# Models
# --------------------------------------------------------------------------- #
class GateRules(BaseModel):
    """Thresholds and symbol lists that parameterise the gate."""

    model_config = _MODEL_CONFIG

    required_modality: Modality = "single_cell"

    block_min_panel_hits_top50: int = Field(default=5, ge=0)
    warn_min_panel_hits_top50: int = Field(default=8, ge=0)
    block_min_panel_hits_top200: int = Field(default=7, ge=0)
    warn_min_panel_hits_top200: int = Field(default=10, ge=0)

    block_max_excluded_fraction_top50: float = Field(default=0.30, ge=0.0, le=1.0)
    warn_max_excluded_fraction_top50: float = Field(default=0.15, ge=0.0, le=1.0)
    block_max_excluded_fraction_top200: float = Field(default=0.30, ge=0.0, le=1.0)
    warn_max_excluded_fraction_top200: float = Field(default=0.15, ge=0.0, le=1.0)

    block_min_ranking_length: int = Field(default=50, ge=0)
    warn_min_ranking_length: int = Field(default=200, ge=0)

    excluded_symbols: frozenset[str] = frozenset()
    excluded_prefixes: tuple[str, ...] = ()
    symbol_aliases: tuple[tuple[str, str], ...] = ()

    @field_validator("excluded_symbols", "excluded_prefixes")
    @classmethod
    def _reject_blank_entries(cls, value: frozenset[str] | tuple[str, ...]):
        if any(not item.strip() for item in value):
            raise ValueError("blank symbols or prefixes are not allowed")
        return value

    @field_validator("symbol_aliases")
    @classmethod
    def _reject_blank_aliases(cls, value: tuple[tuple[str, str], ...]):
        if any(not a.strip() or not b.strip() for a, b in value):
            raise ValueError("blank alias symbols are not allowed")
        return value

    @model_validator(mode="after")
    def _check_threshold_ordering(self) -> "GateRules":
        min_pairs = (
            ("panel_hits_top50", self.warn_min_panel_hits_top50, self.block_min_panel_hits_top50),
            ("panel_hits_top200", self.warn_min_panel_hits_top200, self.block_min_panel_hits_top200),
            ("ranking_length", self.warn_min_ranking_length, self.block_min_ranking_length),
        )
        for name, warn, block in min_pairs:
            if warn < block:
                raise ValueError(f"warn_min_{name} must be >= block_min_{name}")
        max_pairs = (
            (
                "excluded_fraction_top50",
                self.warn_max_excluded_fraction_top50,
                self.block_max_excluded_fraction_top50,
            ),
            (
                "excluded_fraction_top200",
                self.warn_max_excluded_fraction_top200,
                self.block_max_excluded_fraction_top200,
            ),
        )
        for name, warn, block in max_pairs:
            if warn > block:
                raise ValueError(f"warn_max_{name} must be <= block_max_{name}")
        return self


class RankingInput(BaseModel):
    """An ordered symbol ranking (best first) plus the reference panel."""

    model_config = _MODEL_CONFIG

    ranked_symbols: tuple[str, ...]
    target_panel: tuple[str, ...]
    modality: Modality

    @field_validator("target_panel")
    @classmethod
    def _validate_panel(cls, value: tuple[str, ...]) -> tuple[str, ...]:
        if not value:
            raise ValueError("target_panel must be non-empty")
        if any(not item.strip() for item in value):
            raise ValueError("target_panel must not contain blank symbols")
        return value


class GateReason(BaseModel):
    """A single triggered rule. ``detail`` never contains input symbols."""

    model_config = _MODEL_CONFIG

    code: ReasonCode
    severity: Severity
    detail: str


class GateMetrics(BaseModel):
    """Observed numbers the decision was based on."""

    model_config = _MODEL_CONFIG

    n_ranked: int
    n_duplicates_dropped: int
    panel_size: int
    panel_hits_top50: int
    panel_hits_top200: int
    excluded_fraction_top50: float
    excluded_fraction_top200: float
    excluded_count_top50: int
    excluded_count_top200: int


class GateDecision(BaseModel):
    """Outcome of the gate."""

    model_config = _MODEL_CONFIG

    policy: GatePolicy
    reasons: tuple[GateReason, ...]
    metrics: GateMetrics

    @property
    def blocked(self) -> bool:
        return self.policy == "BLOCK_GPU"


class GateBlockedError(RuntimeError):
    """Raised when a decision blocks the GPU job. Message lists reason codes only."""

    def __init__(self, codes: tuple[str, ...]) -> None:
        self.codes = codes
        listed = ", ".join(codes) if codes else "none"
        super().__init__(f"GPU batch blocked by modality compatibility gate; reason codes: {listed}")


# --------------------------------------------------------------------------- #
# Internals
# --------------------------------------------------------------------------- #
def _deduplicate(symbols: tuple[str, ...]) -> tuple[tuple[str, ...], int]:
    """Normalise, drop blanks silently, keep the first occurrence of each symbol."""
    seen: set[str] = set()
    ordered: list[str] = []
    duplicates = 0
    for raw in symbols:
        symbol = _normalise(raw)
        if not symbol:
            continue
        if symbol in seen:
            duplicates += 1
            continue
        seen.add(symbol)
        ordered.append(symbol)
    return tuple(ordered), duplicates


def _alias_classes(pairs: tuple[tuple[str, str], ...]) -> dict[str, frozenset[str]]:
    """Map each aliased symbol to its (transitive, symmetric) equivalence class."""
    parent: dict[str, str] = {}

    def find(x: str) -> str:
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in pairs:
        root_a, root_b = find(_normalise(a)), find(_normalise(b))
        if root_a != root_b:
            low, high = sorted((root_a, root_b))
            parent[high] = low

    groups: dict[str, set[str]] = {}
    for symbol in parent:
        groups.setdefault(find(symbol), set()).add(symbol)
    return {symbol: frozenset(groups[find(symbol)]) for symbol in parent}


def _min_reason(
    code: ReasonCode, observed: int, block_min: int, warn_min: int, label: str
) -> GateReason | None:
    if observed < block_min:
        severity: Severity = "BLOCK_GPU"
    elif observed < warn_min:
        severity = "WARN"
    else:
        return None
    detail = f"{label} = {observed}; block if < {block_min}, warn if < {warn_min}"
    return GateReason(code=code, severity=severity, detail=detail)


def _max_reason(
    code: ReasonCode,
    fraction: float,
    count: int,
    window: int,
    block_max: float,
    warn_max: float,
    k: int,
) -> GateReason | None:
    if fraction > block_max:
        severity: Severity = "BLOCK_GPU"
    elif fraction > warn_max:
        severity = "WARN"
    else:
        return None
    detail = (
        f"excluded fraction in top {k} = {fraction:.4f} ({count}/{window}); "
        f"block if > {block_max}, warn if > {warn_max}"
    )
    return GateReason(code=code, severity=severity, detail=detail)


# --------------------------------------------------------------------------- #
# Public API
# --------------------------------------------------------------------------- #
def evaluate_gate(inp: RankingInput, rules: GateRules = GateRules()) -> GateDecision:
    """Evaluate a ranking against the gate rules. Pure and deterministic."""
    ranked, n_duplicates = _deduplicate(inp.ranked_symbols)
    n_ranked = len(ranked)

    panel = tuple(dict.fromkeys(_normalise(s) for s in inp.target_panel))
    aliases = _alias_classes(rules.symbol_aliases)
    excluded_symbols = frozenset(_normalise(s) for s in rules.excluded_symbols)
    excluded_prefixes = tuple(_normalise(p) for p in rules.excluded_prefixes)

    def is_excluded(symbol: str) -> bool:
        return symbol in excluded_symbols or symbol.startswith(excluded_prefixes)

    hits: dict[int, int] = {}
    excluded_counts: dict[int, int] = {}
    fractions: dict[int, float] = {}
    windows: dict[int, int] = {}
    for k in _TOP_KS:
        top = ranked[: min(k, n_ranked)]
        top_set = frozenset(top)
        hits[k] = sum(
            1 for member in panel if not top_set.isdisjoint(aliases.get(member, (member,)))
        )
        excluded_counts[k] = sum(1 for symbol in top if is_excluded(symbol))
        windows[k] = len(top)
        fractions[k] = excluded_counts[k] / len(top) if top else 0.0

    candidates: list[GateReason | None] = []
    if inp.modality != rules.required_modality:
        candidates.append(
            GateReason(
                code="MODALITY_MISMATCH",
                severity="BLOCK_GPU",
                detail=(
                    f"input modality '{inp.modality}' does not match "
                    f"required modality '{rules.required_modality}'"
                ),
            )
        )
    candidates.append(
        _min_reason(
            "PANEL_COVERAGE_TOP50_LOW",
            hits[50],
            rules.block_min_panel_hits_top50,
            rules.warn_min_panel_hits_top50,
            f"panel hits in top 50 (panel size {len(panel)})",
        )
    )
    candidates.append(
        _min_reason(
            "PANEL_COVERAGE_TOP200_LOW",
            hits[200],
            rules.block_min_panel_hits_top200,
            rules.warn_min_panel_hits_top200,
            f"panel hits in top 200 (panel size {len(panel)})",
        )
    )
    candidates.append(
        _max_reason(
            "EXCLUDED_FRACTION_TOP50_HIGH",
            fractions[50],
            excluded_counts[50],
            windows[50],
            rules.block_max_excluded_fraction_top50,
            rules.warn_max_excluded_fraction_top50,
            50,
        )
    )
    candidates.append(
        _max_reason(
            "EXCLUDED_FRACTION_TOP200_HIGH",
            fractions[200],
            excluded_counts[200],
            windows[200],
            rules.block_max_excluded_fraction_top200,
            rules.warn_max_excluded_fraction_top200,
            200,
        )
    )
    candidates.append(
        _min_reason(
            "RANKING_TOO_SHORT",
            n_ranked,
            rules.block_min_ranking_length,
            rules.warn_min_ranking_length,
            "ranking length after de-duplication",
        )
    )
    reasons = tuple(r for r in candidates if r is not None)

    if any(r.severity == "BLOCK_GPU" for r in reasons):
        policy: GatePolicy = "BLOCK_GPU"
    elif reasons:
        policy = "WARN"
    else:
        policy = "PASS"

    metrics = GateMetrics(
        n_ranked=n_ranked,
        n_duplicates_dropped=n_duplicates,
        panel_size=len(panel),
        panel_hits_top50=hits[50],
        panel_hits_top200=hits[200],
        excluded_fraction_top50=fractions[50],
        excluded_fraction_top200=fractions[200],
        excluded_count_top50=excluded_counts[50],
        excluded_count_top200=excluded_counts[200],
    )
    return GateDecision(policy=policy, reasons=reasons, metrics=metrics)


def raise_if_blocked(decision: GateDecision) -> None:
    """Raise :class:`GateBlockedError` iff the decision blocks the GPU job."""
    if decision.blocked:
        raise GateBlockedError(tuple(r.code for r in decision.reasons))
