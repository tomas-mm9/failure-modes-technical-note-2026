#!/usr/bin/env python3
"""Recompute the headline statistics of the failure-modes technical note from the public per-item score tables.

Inputs (JSON, opaque item identifiers only, no structures):
  public_data/liver_item_scores.json   per-item scores of the liver campaign
  public_data/gla_item_scores.json     per-item scores of the GLA campaign
  public_data/note_metrics.json        the values printed in the note

For every row that can be rebuilt from the per-item tables the script recomputes the ROC-AUC (ties count one half), the
stratified percentile bootstrap interval and the exact one-sided permutation p-value, and compares them with the value
printed in the note. Rows that depend on chemical structures (ECFP4 of the liver panel, the shuffled-sentence control)
are not rebuilt here; their values are carried in note_metrics.json only.

Requires Python 3.9+ and NumPy. Usage: python reproduce_failure_modes_statistics.py [--data DIR] [--quick]
Exit status 0 when every compared value agrees within the rounding of the printed value, 1 otherwise.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

LIVER_BOOT, LIVER_SEED = 2000, 42
GLA_BOOT, GLA_SEED = 10000, 20261216
TIE_DECIMALS = 9


# ----------------------------------------------------------------------------------------------- statistics
def auc(pos, neg, decimals=None):
    p, q = np.asarray(pos, dtype=float), np.asarray(neg, dtype=float)
    if decimals is not None:
        p, q = np.round(p, decimals), np.round(q, decimals)
    p, q = p[:, None], q[None, :]
    return float(((p > q).sum() + 0.5 * (p == q).sum()) / (p.size * q.size))


def average_ranks(x):
    x = np.asarray(x, dtype=float)
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(len(x))
    i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and x[order[j + 1]] == x[order[i]]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1.0
        i = j + 1
    return ranks


def exact_p(pos, neg, decimals=None):
    """One-sided exact permutation p-value of the AUC (positives expected higher), mid-ranks, dynamic programming."""
    allv = np.concatenate([np.asarray(pos, dtype=float), np.asarray(neg, dtype=float)])
    if decimals is not None:
        allv = np.round(allv, decimals)
    m, n = len(pos), len(allv)
    r2 = np.rint(average_ranks(allv) * 2).astype(int)
    observed, top = int(r2[:m].sum()), int(r2.sum())
    ways = [np.zeros(top + 1, dtype=object) for _ in range(m + 1)]
    ways[0][0] = 1
    for v in r2:
        for k in range(min(m, n), 0, -1):
            ways[k][v:] = ways[k][v:] + ways[k - 1][: top + 1 - v]
    return float(sum(ways[m][observed:]) / sum(ways[m]))


def bootstrap(pos, neg, n, seed, decimals=None, widen=False):
    """Stratified percentile 95% interval; ``widen`` keeps the point estimate inside the interval (liver scripts)."""
    rng = np.random.default_rng(seed)
    p, q = np.asarray(pos, dtype=float), np.asarray(neg, dtype=float)
    vals = np.empty(n)
    for k in range(n):
        vals[k] = auc(rng.choice(p, p.size), rng.choice(q, q.size), decimals)
    lo, hi = np.percentile(vals, [2.5, 97.5])
    if widen:
        point = auc(p, q, decimals)
        lo, hi = min(lo, point), max(hi, point)
    return float(lo), float(hi)


# ----------------------------------------------------------------------------------------------- cases
def split(items, key, subset=None, order=None):
    """Positives and negatives of ``key``; ``order`` names the field that gives the order the original run used (the bootstrap
    draws positions, so its interval depends on it)."""
    rows = [r for r in items if subset is None or subset(r)]
    if order:
        rows = sorted(rows, key=lambda r: r[order])
    return [r[key] for r in rows if r["label"] == 1], [r[key] for r in rows if r["label"] == 0]


def liver_cases(data):
    items = data["items"]
    on13 = lambda r: r.get("l1000_dd") is not None  # noqa: E731
    return [
        ("liver single-nucleus DD", "mash.snrna.auc_dd_k2048", split(items, "dd_snrna"), "liver"),
        ("liver single-nucleus ECM panel", "mash.snrna.auc_ecm43_k2048", split(items, "ecm43_snrna"), "liver"),
        ("liver single-cell DD", "mash.scrna.auc_dd", split(items, "dd_scrna"), "liver"),
        ("liver single-cell ECM panel", "mash.scrna.auc_ecm43", split(items, "ecm43_scrna"), "liver"),
        ("liver single-cell DD, 13 items", "mash.scrna.auc_dd_l1000_subset", split(items, "dd_scrna", on13), "liver"),
        ("liver single-cell ECM panel, 13 items", "mash.scrna.auc_ecm43_l1000_subset", split(items, "ecm43_scrna", on13), "liver"),
        ("liver L1000 ECM panel, 13 items", "mash.baselines.l1000_13", split(items, "l1000_ecm43", on13, "l1000_position"), "liver"),
        ("liver L1000 DD, 13 items", "mash.baselines.l1000_13_dd", split(items, "l1000_dd", on13, "l1000_position"), "liver"),
    ]


def gla_cases(data):
    items = data["items"]
    hard = lambda r: r["stratum"] == "negative_hard_polar_analogue"  # noqa: E731
    cuts = {
        "stage1": lambda r: r["label"] == 1 or not hard(r),
        "acid": lambda r: r["label"] == 1 or hard(r),
        "full": None,
    }
    out = []
    for cut, subset in cuts.items():
        for key, label, path, order in (
            ("boltz_iptm", "ipTM", f"fabry.boltz.{cut}.iptm", None),
            ("boltz_combined", "Boltz-2 combined", f"fabry.boltz.{cut}.combined", None),
            ("ecfp4_loo", "ECFP4", f"fabry.boltz.{cut}.ecfp4", None),
            ("vina_combined", "Vina combined", f"fabry.vina.roc.{cut}.combined", "vina_position"),
            ("vina_energy", "Vina energy alone", f"fabry.vina.roc.{cut}.vina_raw", "vina_position"),
        ):
            out.append((f"GLA {cut}, {label}", path, split(items, key, subset, order), "gla"))
    return out


def lookup(metrics, path):
    node = metrics
    for part in path.split("."):
        node = node[part]
    return node


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", type=Path, default=Path(__file__).resolve().parent.parent / "public_data")
    ap.add_argument("--quick", action="store_true", help="skip the bootstrap intervals (AUC and p-value only)")
    args = ap.parse_args(argv)

    liver = json.loads((args.data / "liver_item_scores.json").read_text(encoding="utf-8"))
    gla = json.loads((args.data / "gla_item_scores.json").read_text(encoding="utf-8"))
    metrics = json.loads((args.data / "note_metrics.json").read_text(encoding="utf-8"))

    failures, rows = 0, 0
    print(f"{'row':44s} {'AUC':>7s} {'CI low':>7s} {'CI high':>7s} {'p':>9s}   verdict")
    for name, path, (pos, neg), campaign in liver_cases(liver) + gla_cases(gla):
        printed = lookup(metrics, path)
        dec = None if campaign == "liver" else TIE_DECIMALS
        a = auc(pos, neg, dec)
        p = exact_p(pos, neg, dec)
        if args.quick:
            lo, hi = printed["ci95"]
        elif campaign == "liver":
            lo, hi = bootstrap(pos, neg, LIVER_BOOT, LIVER_SEED, widen=True)
        else:
            lo, hi = bootstrap(pos, neg, GLA_BOOT, GLA_SEED, dec)
        p_key = next((k for k in ("p_exact_perm", "p_exact_one_sided") if k in printed), None)
        checks = [abs(a - printed["auc"]) <= 6e-5, abs(lo - printed["ci95"][0]) <= 6e-5, abs(hi - printed["ci95"][1]) <= 6e-5]
        if p_key is not None:
            checks.append(abs(p - printed[p_key]) <= 6e-5)
        ok = all(checks)
        failures += 0 if ok else 1
        rows += 1
        print(f"{name:44s} {a:7.4f} {lo:7.4f} {hi:7.4f} {p:9.6f}   {'ok' if ok else 'MISMATCH vs printed ' + json.dumps(printed)}")
    print(f"\n{rows - failures}/{rows} rows agree with the values printed in the note")
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
