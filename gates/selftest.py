#!/usr/bin/env python3
"""Self-test of the standalone gates shipped with the failure-modes technical note.

Run it from the ``gates`` directory with ``python -I selftest.py``. It needs NumPy, Pydantic and RDKit and no network. The chiral
test molecule is built atom by atom, so the script holds no structure strings; the isomeric string is derived at run time.
The gene-list preflight is exercised with the GRCh38 annotation table shipped in ``data/``; its test sentences are assembled
from that table, so the check uses no file other than the ones in this directory.
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

import cell_sentence_preflight as pre  # noqa: E402
import modality_compatibility_gate as mcg  # noqa: E402
import stereochemistry_integrity_gate as sig  # noqa: E402


# ------------------------------------------------------------------------------------------- modality gate
def check_modality_gate() -> None:
    panel = tuple(f"PANEL{i:02d}" for i in range(1, 13))
    filler = [f"FILLER{i:04d}" for i in range(1, 301)]
    rules = mcg.GateRules()

    # a ranking with no panel member near the top is blocked before any GPU time is spent
    blocked = mcg.evaluate_gate(mcg.RankingInput(ranked_symbols=tuple(filler), target_panel=panel, modality="single_cell"), rules)
    assert blocked.blocked, "a ranking without panel members must be blocked"

    # the same ranking with ten panel members in the first 50 places passes the panel and length rules
    ranked = list(filler)
    for k, symbol in enumerate(panel[:10]):
        ranked[3 * k] = symbol
    passed = mcg.evaluate_gate(mcg.RankingInput(ranked_symbols=tuple(ranked), target_panel=panel, modality="single_cell"), rules)
    assert not passed.blocked, f"a well-formed ranking must not be blocked: {passed.reasons}"

    # a ranking declared as single-nucleus is refused when the rules require single-cell input
    wrong = mcg.evaluate_gate(mcg.RankingInput(ranked_symbols=tuple(ranked), target_panel=panel, modality="single_nucleus"), rules)
    assert wrong.blocked, "the declared modality must match the required modality"
    print("modality gate: ok")


# ------------------------------------------------------------------------------------------- stereochemistry gate
def _alanine_like():
    """A chiral four-substituent carbon built atom by atom (no structure string)."""
    rw = Chem.RWMol()
    methyl, centre, amine, acid = (rw.AddAtom(Chem.Atom(z)) for z in (6, 6, 7, 6))
    o_double, o_single = (rw.AddAtom(Chem.Atom(8)) for _ in range(2))
    for a, b, order in ((methyl, centre, Chem.BondType.SINGLE), (centre, amine, Chem.BondType.SINGLE), (centre, acid, Chem.BondType.SINGLE),
                        (acid, o_double, Chem.BondType.DOUBLE), (acid, o_single, Chem.BondType.SINGLE)):
        rw.AddBond(a, b, order)
    rw.GetAtomWithIdx(centre).SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    return mol


def _pose_text(mol, xyz) -> str:
    lines = []
    for i, atom in enumerate(mol.GetAtoms()):
        el = atom.GetSymbol().upper()
        lines.append(f"HETATM{i + 1:5d} {el + str(i + 1):<4} LIG L   1    {xyz[i][0]:8.3f}{xyz[i][1]:8.3f}{xyz[i][2]:8.3f}  1.00 90.00          {el:>2}")
    lines += ["CONECT%5d%5d" % (b.GetBeginAtomIdx() + 1, b.GetEndAtomIdx() + 1) for b in mol.GetBonds()] + ["END"]
    return "\n".join(lines) + "\n"


def check_stereochemistry_gate() -> None:
    heavy = _alanine_like()
    assert len(Chem.FindMolChiralCenters(heavy, includeUnassigned=True, useLegacyImplementation=False)) == 1
    requested = Chem.MolToSmiles(heavy)
    full = Chem.AddHs(heavy)
    assert AllChem.EmbedMolecule(full, randomSeed=7) == 0
    xyz = full.GetConformer().GetPositions()[: heavy.GetNumAtoms()]

    same = sig.stereochemistry_integrity_gate(_pose_text(heavy, xyz), requested)
    assert same["stereochem_integrity_pass"] is True and same["veto"] is None, same

    mirrored = sig.stereochemistry_integrity_gate(_pose_text(heavy, xyz * np.array([1.0, 1.0, -1.0])), requested)
    assert mirrored["stereochem_integrity_pass"] is False, mirrored
    assert mirrored["veto"] == sig.VETO_CHIRALITY_INVERSION and len(mirrored["chiral_centers_inverted"]) == 1, mirrored
    assert sig.gate_adjusted_score(0.97, mirrored) == float("-inf"), "a vetoed pose can never keep its score"
    assert sig.gate_adjusted_score(0.97, same) == 0.97

    other = Chem.RWMol(heavy)
    other.AddAtom(Chem.Atom(9))
    mismatch = sig.stereochemistry_integrity_gate(_pose_text(heavy, xyz), Chem.MolToSmiles(other.GetMol()))
    assert mismatch["veto"] == sig.VETO_POSE_LIGAND_MISMATCH, "a pose that is another molecule must fail closed"
    print("stereochemistry gate: ok")


# ------------------------------------------------------------------------------------------- gene-list preflight
_ECM_PANEL = ("COL1A1", "COL1A2", "COL3A1", "COL6A1", "COL6A2", "FN1", "LUM", "DCN", "TIMP1", "TIMP3", "SPARC", "BGN", "MGP", "VIM",
              "THY1", "IGFBP7", "LGALS1", "TAGLN", "ACTA2")  # generic extracellular-matrix and stromal genes, all under 200 kb
_EXCLUDED_PREFIXES = ("RPL", "RPS", "MT-", "MTRNR2L")


def _coding_symbols(annotation, low_bp: int, high_bp: int | None) -> list[str]:
    """Protein-coding symbols with a clean name whose span lies in ``[low_bp, high_bp)``, in alphabetical order."""
    return sorted(
        s for s, bp in annotation.span_bp.items()
        if annotation.biotype[s] == "protein_coding" and bp >= low_bp and (high_bp is None or bp < high_bp)
        and not pre.classify_gene(s, annotation) and not s.startswith(_EXCLUDED_PREFIXES) and s not in _ECM_PANEL
    )


def _spread(symbols: list[str], n: int) -> list[str]:
    step = max(len(symbols) // n, 1)
    return symbols[::step][:n]


def check_preflight() -> None:
    assert pre.DEFAULT_ANNOTATION_PATH.is_file(), f"annotation table missing: {pre.DEFAULT_ANNOTATION_PATH}"
    annotation = pre.load_gene_annotation()
    assert len(annotation.span_bp) > 40000, "the shipped table must cover the human gene set"
    assert annotation.biotype["GLA"] == "protein_coding" and annotation.span_bp["TTN"] >= 200_000
    assert all(g in annotation.span_bp and annotation.span_bp[g] < 200_000 for g in _ECM_PANEL)

    short = _spread(_coding_symbols(annotation, 5_000, 150_000), 250)
    long_genes = _spread(_coding_symbols(annotation, 200_000, None), 25)
    assert len(short) == 250 and len(long_genes) == 25
    core = list(_ECM_PANEL)

    def sentence(core_in_top50: int, long_in_top50: int) -> list[str]:
        head = core[:core_in_top50] + long_genes[:long_in_top50]
        head += [g for g in short if g not in head][: 50 - len(head)]
        return head + [g for g in short if g not in head][: 150]

    def verdict(modality: str, **counts):
        spec = pre.StateSpec("state", modality, sentence(**counts), "primary")
        return pre.evaluate_gpu_run([spec], core_panel=core, annotation=annotation)

    good = verdict("scRNA-seq", core_in_top50=10, long_in_top50=0)
    assert good.authorized, good
    pre.assert_gpu_run_authorized(good)

    nuclei = verdict("snRNA-seq", core_in_top50=10, long_in_top50=0)
    assert not nuclei.authorized and "MODALITY_MISMATCH" in nuclei.verdicts[0].failures, nuclei
    try:
        pre.assert_gpu_run_authorized(nuclei)
    except pre.ModalityGateError:
        pass
    else:
        raise AssertionError("an unauthorised run must raise ModalityGateError")

    long_dominated = verdict("scRNA-seq", core_in_top50=10, long_in_top50=20)
    assert "LONG_NUCLEAR_INTRON_DOMINANCE" in long_dominated.verdicts[0].failures, long_dominated

    no_core = verdict("scRNA-seq", core_in_top50=0, long_in_top50=0)
    assert "CORE_PANEL_TOP50_LOW" in no_core.verdicts[0].failures, no_core
    print("preflight with the shipped annotation table: ok")


if __name__ == "__main__":
    check_modality_gate()
    check_stereochemistry_gate()
    check_preflight()
    print("all gate self-tests passed")
