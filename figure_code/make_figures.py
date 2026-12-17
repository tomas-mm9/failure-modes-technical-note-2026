#!/usr/bin/env python3
"""Regenerate the four figures of the note (PNG 300 DPI, SVG, PDF) from public_data/note_metrics.json."""
import argparse
import json
from pathlib import Path

from failure_modes_figures import generate_failure_modes_figures

if __name__ == "__main__":
    here = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser()
    ap.add_argument("--metrics", type=Path, default=here / "public_data" / "note_metrics.json")
    ap.add_argument("--out", type=Path, default=here / "figures_rebuilt")
    args = ap.parse_args()
    paths = generate_failure_modes_figures(json.loads(args.metrics.read_text(encoding="utf-8")), args.out)
    print("\n".join(str(p) for p in paths))
