# Failure modes of CellGemma-E4B and Boltz-2 in two pre-specified calibration campaigns

Technical note (preprint, not peer reviewed) and the material needed to check it.
Author: Tomás Mallaina Montalbán, Independent Researcher. ORCID 0009-0000-6823-4741.
Zenodo: concept DOI `10.5281/zenodo.25310643` (always the latest version); this version, v2.0: `10.5281/zenodo.25462409`; previous version, v1: `10.5281/zenodo.25310644`; repository: https://github.com/tomas-mm9/failure-modes-technical-note-2026.
Licence: Apache-2.0 for the code, data tables and figures of this repository; the note itself is CC BY 4.0 on Zenodo.

## Contents

| Path | What it holds |
| --- | --- |
| `technical_note_failure_modes_2026.pdf`, `.md`, `.tex` | The note: compiled PDF, Markdown mirror and LaTeX source. |
| `abstract_biorxiv.txt` | Plain-text abstract. |
| `figures/` | Figures 1 to 4 as PNG (300 DPI), SVG and PDF. |
| `public_data/` | Per-item score tables of both campaigns as JSON and CSV, with the panel identifier, public name and PubChem CID of each control compound (no structures, InChIKeys or other database identifiers), the PubChem check of the CIDs, and the metrics the note prints. |
| `reproduce/` | `reproduce_failure_modes_statistics.py` recomputes the AUCs, bootstrap intervals and exact permutation p-values from `public_data/`. |
| `figure_code/` | `make_figures.py` rebuilds the four figures from `public_data/note_metrics.json`. |
| `gates/` | The modality compatibility gate, the gene-list preflight with its GRCh38 gene-span table (`data/`) and the stereochemistry integrity gate, as standalone modules with a self-test. |
| `metadata/` | Zenodo and bioRxiv submission fields. |
| `SHA256SUMS.json` | SHA-256 of every file in this tree except itself. |

## Reproduce the statistics

```
python reproduce/reproduce_failure_modes_statistics.py
```

NumPy is the only dependency. The script prints one line per rebuilt row and exits with status 0 when every value agrees with
the one printed in the note. The ECFP4 scores of the liver panel and the shuffled-sentence control need chemical structures
that are not redistributed; their values are carried in `public_data/note_metrics.json` only.

## Rebuild the figures

```
python figure_code/make_figures.py --out figures_rebuilt
```

Requires Matplotlib and NumPy. The fonts used by the note are Times-like; Matplotlib falls back to its default serif otherwise.

## Gates

```
cd gates
python -I selftest.py
```

`modality_compatibility_gate.py` needs Pydantic. `cell_sentence_preflight.py` applies it to cell sentences and reads the plain-text
table `gates/data/gene_span_biotype_grch38.tsv` (Ensembl BioMart, `hsapiens_gene_ensembl`, GRCh38, retrieved 2026-12-16; one
gene per line: symbol, span in bp, biotype), so it runs from this tree without any other file. `stereochemistry_integrity_gate.py`
needs NumPy and RDKit. The self-test exercises all three, the preflight on sentences assembled from the shipped table.

## Control compounds

All 48 controls (24 per campaign) are public compounds. Each row of `public_data/*_item_scores.*` gives the panel identifier, the
public name and the PubChem CID. On 2026-12-16 each CID was requested from PubChem on its own and its InChIKey compared with the one
recorded in the frozen panel: 48 of 48 agree in the 14-character connectivity block of the InChIKey and 38 also in the
stereochemical layer, because the record PubChem holds for a CID may carry a different stereochemical layer from the panel entry. The other 10 differ in the stereochemical layer only (`public_data/pubchem_cid_check.json`
lists them). Use a CID to find the compound, not to recover its stereochemistry: the exact structure of every control is fixed by the
SHA-256 digest of its frozen panel (full digests in `public_data/note_metrics.json`).

## Changes since v1

Version 2.0 (Zenodo `10.5281/zenodo.25462409`, tag `v2.0`) regenerates Figure 3a so that the lower bound of the 95% CI of the full-panel ECFP4 ROC AUC agrees with Table 2 and the text (0.680 instead of 0.674 in v1). No change to the text or to any other result: `public_data/note_metrics.json` carries the corrected interval and a `v2_amendments` record, `reproduce/` still agrees on all 23 rows, the gates are unchanged, and the DOI printed on the cover and in the availability statement is the one of this version. The `.gitignore` is now a generic Python and LaTeX one. Version 1 (`10.5281/zenodo.25310644`) stays available on Zenodo and at commit `899c3c8` of this repository.

## Known limits

Confidence intervals are stratified percentile bootstrap intervals and p-values are exact one-sided permutation p-values, all
computed by the scripts in this tree. The environment record of the single-cell liver run was rebuilt from the virtual-machine
log without a full package list. Both gates were written after the failures they now stop, so their verdicts on the frozen
inputs are retrospective. Both panels hold 24 compounds.
