"""Stereochemistry integrity gate (standalone).

Re-derives CIP (R/S) labels and E/Z double-bond geometry from the coordinates of a predicted pose (PDB or mmCIF) and
compares them with the isomeric SMILES the pose was requested with. A pose whose labels differ, or that is not the
requested molecule, is vetoed. Extracted verbatim from the research code base; requires NumPy and RDKit.
"""
# SPDX-License-Identifier: Apache-2.0

from __future__ import annotations
import math
import re
from dataclasses import dataclass
from typing import Any, Callable, Iterable, NamedTuple, Sequence
import numpy as np

WATER = {"HOH", "WAT", "DOD"}

_COV_RADIUS = {"C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07, "F": 0.57, "CL": 1.02, "BR": 1.20, "H": 0.31}

def _adjacency(elements: Sequence[str], xyz: np.ndarray) -> list[set[int]]:
    n = len(elements)
    adj: list[set[int]] = [set() for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            lim = 1.25 * (_COV_RADIUS.get(elements[i], 0.8) + _COV_RADIUS.get(elements[j], 0.8))
            if np.linalg.norm(xyz[i] - xyz[j]) <= lim:
                adj[i].add(j)
                adj[j].add(i)
    return adj

VETO_CHIRALITY_INVERSION = "VETO_CHIRALITY_INVERSION"

VETO_POSE_LIGAND_MISMATCH = "VETO_POSE_LIGAND_MISMATCH"

VETO_STEREO_UNSPECIFIED = "VETO_STEREO_UNSPECIFIED"

_MMCIF_NEEDED = ("_atom_site.group_PDB", "_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z")

def _read_ligand_pdb(text: str) -> dict[str, Any]:
    serial_to_idx: dict[int, int] = {}
    elements: list[str] = []
    names: list[str] = []
    xyz: list[tuple[float, float, float]] = []
    bfac: list[float] = []
    for line in text.splitlines():
        if line[:6].strip() != "HETATM" or line[17:20].strip() in WATER:
            continue
        serial_to_idx[int(line[6:11])] = len(elements)
        name = line[12:16].strip()
        names.append(name)
        elements.append((line[76:78].strip() or re.sub(r"[^A-Za-z]", "", name)[:1]).upper())
        xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
        bfac.append(float(line[60:66]) if line[60:66].strip() else 0.0)
    bonds: set[tuple[int, int]] = set()
    for line in text.splitlines():
        if line[:6].strip() == "CONECT":
            serials = [int(line[k:k + 5]) for k in range(6, len(line.rstrip()), 5) if line[k:k + 5].strip()]
            for other in serials[1:]:
                if serials[0] in serial_to_idx and other in serial_to_idx:
                    a, b = serial_to_idx[serials[0]], serial_to_idx[other]
                    bonds.add((min(a, b), max(a, b)))
    return {"elements": elements, "names": names, "xyz": np.array(xyz, dtype=float), "bfactors": bfac, "bonds": bonds}

def _read_ligand_mmcif(text: str) -> dict[str, Any]:
    import shlex

    lines = text.splitlines()
    cols: list[str] = []
    rows: list[list[str]] = []
    i = 0
    while i < len(lines):
        if lines[i].strip() == "loop_":
            j = i + 1
            hdr: list[str] = []
            while j < len(lines) and lines[j].startswith("_"):
                hdr.append(lines[j].strip())
                j += 1
            if all(c in hdr for c in _MMCIF_NEEDED):
                cols = hdr
                while j < len(lines) and lines[j].strip() and not lines[j].startswith(("#", "loop_", "_", "data_")):
                    try:
                        rows.append(shlex.split(lines[j]))
                    except ValueError:
                        rows.append(lines[j].split())
                    j += 1
                break
            i = j
        else:
            i += 1
    if not cols:
        raise ValueError("no _atom_site loop in the mmCIF text")
    ix = {c: k for k, c in enumerate(cols)}
    comp = ix.get("_atom_site.label_comp_id", ix.get("_atom_site.auth_comp_id"))
    name = ix.get("_atom_site.label_atom_id", ix.get("_atom_site.auth_atom_id"))
    elements, names, xyz, bfac = [], [], [], []
    for r in rows:
        if len(r) < len(cols) or r[ix["_atom_site.group_PDB"]] != "HETATM" or (comp is not None and r[comp] in WATER):
            continue
        nm = r[name] if name is not None else ""
        el = (r[ix["_atom_site.type_symbol"]] if "_atom_site.type_symbol" in ix else re.sub(r"[^A-Za-z]", "", nm)[:1]).upper()
        elements.append(el)
        names.append(nm)
        xyz.append((float(r[ix["_atom_site.Cartn_x"]]), float(r[ix["_atom_site.Cartn_y"]]), float(r[ix["_atom_site.Cartn_z"]])))
        bfac.append(float(r[ix["_atom_site.B_iso_or_equiv"]]) if "_atom_site.B_iso_or_equiv" in ix else 0.0)
    return {"elements": elements, "names": names, "xyz": np.array(xyz, dtype=float), "bfactors": bfac, "bonds": set()}  # mmCIF carries no CONECT: bonds are perceived

def read_pose_ligand(text: str) -> dict[str, Any]:
    """Ligand atoms (HETATM, no water) of a PDB or mmCIF pose, in file order, with the CONECT bonds (PDB only) in ligand-atom indices."""
    lig = _read_ligand_mmcif(text) if (text.lstrip().startswith("data_") or "_atom_site." in text) else _read_ligand_pdb(text)
    if not lig["elements"]:
        raise ValueError("no ligand atoms in the pose")
    return lig

def _ligand_skeleton(elements: Sequence[str], xyz: np.ndarray | None, bonds: set[tuple[int, int]] | None = None):
    """Single-bond, non-aromatic RDKit graph (bond set given, or perceived from covalent radii) with a conformer when coordinates are given."""
    from rdkit import Chem

    pt = Chem.GetPeriodicTable()
    rw = Chem.RWMol()
    for el in elements:
        rw.AddAtom(Chem.Atom(pt.GetAtomicNumber(el.capitalize())))
    if bonds is None:
        assert xyz is not None
        bonds = {(i, j) for i, nb in enumerate(_adjacency(list(elements), np.asarray(xyz))) for j in nb if j > i}
    for a, b in sorted(bonds):
        rw.AddBond(int(a), int(b), Chem.BondType.SINGLE)
    mol = rw.GetMol()
    mol.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(mol)
    if xyz is not None:
        conf = Chem.Conformer(len(elements))
        for i, p in enumerate(np.asarray(xyz, dtype=float)):
            conf.SetAtomPosition(i, tuple(float(x) for x in p))
        mol.AddConformer(conf, assignId=True)
    return mol

def map_ligand_to_smiles(lig: dict[str, Any], template) -> dict[str, Any]:
    """``index[k]`` = position in the pose ligand of SMILES atom k. Boltz writes ligand atoms in SMILES order, so the identity mapping is tried first and
    accepted only if elements AND connectivity agree; otherwise the molecular graph is matched (permuted files, mmCIF without CONECT)."""
    t_el = [a.GetSymbol().upper() for a in template.GetAtoms()]
    t_bonds = {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx())) for b in template.GetBonds()}
    if len(t_el) != len(lig["elements"]):
        raise ValueError(f"ligand does not match the SMILES: {len(lig['elements'])} atoms in the pose vs {len(t_el)} in the SMILES")
    if list(lig["elements"]) == t_el and set(lig["bonds"]) == t_bonds:
        return {"method": "order", "index": list(range(len(t_el))), "connectivity_verified": True}
    if list(lig["elements"]) == t_el and not lig["bonds"]:
        # no CONECT (mmCIF): the identity mapping is accepted only if the bonds perceived from the coordinates are exactly the SMILES bonds
        perceived = _ligand_skeleton(lig["elements"], lig["xyz"], None)
        p_bonds = {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx())) for b in perceived.GetBonds()}
        if p_bonds == t_bonds:
            return {"method": "order", "index": list(range(len(t_el))), "connectivity_verified": True}
    pose_skel = _ligand_skeleton(lig["elements"], lig["xyz"], set(lig["bonds"]) or None)
    t_skel = _ligand_skeleton(t_el, None, t_bonds)
    match = pose_skel.GetSubstructMatch(t_skel)
    if len(match) != len(t_el):
        raise ValueError("ligand does not match the SMILES (no graph isomorphism)")
    return {"method": "graph", "index": list(match), "connectivity_verified": True}

def _stereo_compare(template, xyz: np.ndarray) -> dict[str, Any]:
    """CIP labels / E-Z of ``template`` (from its SMILES) against the same labels re-derived from the coordinates ``xyz`` (SMILES atom order)."""
    from rdkit import Chem

    m = Chem.Mol(template)
    m.RemoveAllConformers()
    conf = Chem.Conformer(m.GetNumAtoms())
    for i, p in enumerate(np.asarray(xyz, dtype=float)):
        conf.SetAtomPosition(i, tuple(float(x) for x in p))
    m.AddConformer(conf, assignId=True)
    Chem.AssignStereochemistry(m, cleanIt=True, force=True)
    before = dict(Chem.FindMolChiralCenters(m, includeUnassigned=True, useLegacyImplementation=False))
    m3 = Chem.Mol(m)
    Chem.AssignStereochemistryFrom3D(m3)
    Chem.AssignStereochemistry(m3, cleanIt=True, force=True)
    after = dict(Chem.FindMolChiralCenters(m3, includeUnassigned=True, useLegacyImplementation=False))
    # E/Z by plain geometry: the two stereo atoms of each specified double bond are trans (|dihedral| > 90 deg) for E/TRANS and cis for Z/CIS
    pts = np.asarray(xyz, dtype=float)
    trans_stereo = (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOTRANS)
    cis_stereo = (Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOCIS)
    db_specified = [b for b in template.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE and b.GetStereo() in (*trans_stereo, *cis_stereo) and len(list(b.GetStereoAtoms())) == 2]
    db_inv = 0
    for b in db_specified:
        a0, a1 = list(b.GetStereoAtoms())
        v1, v2, v3 = pts[b.GetBeginAtomIdx()] - pts[a0], pts[b.GetEndAtomIdx()] - pts[b.GetBeginAtomIdx()], pts[a1] - pts[b.GetEndAtomIdx()]
        n1, n2 = np.cross(v1, v2), np.cross(v2, v3)
        dih = math.degrees(math.atan2(float(np.dot(np.cross(n1, n2), v2 / np.linalg.norm(v2))), float(np.dot(n1, n2))))
        if (abs(dih) > 90.0) != (b.GetStereo() in trans_stereo):
            db_inv += 1
    db_before = db_specified
    expected = [{"atom_index": i, "element": m.GetAtomWithIdx(i).GetSymbol(), "cip_smiles": lab} for i, lab in sorted(before.items()) if lab != "?"]
    inverted = [{**c, "cip_pose": after.get(c["atom_index"], "?")} for c in expected if after.get(c["atom_index"]) != c["cip_smiles"]]
    return {"chiral_centers_expected": expected, "chiral_centers_unspecified": sorted(i for i, lab in before.items() if lab == "?"), "chiral_centers_inverted": inverted,
            "double_bonds_expected": len(db_before), "double_bonds_inverted": db_inv}

def stereochemistry_integrity_gate(pose_text: str, smiles: str, *, require_specified: bool = False) -> dict[str, Any]:
    """Deterministic CIP (R/S) + E/Z check of a predicted pose (PDB or mmCIF) against the isomeric SMILES it was requested with.

    Returns ``chiral_centers_expected`` / ``chiral_centers_inverted`` (atom indices in SMILES order), ``double_bonds_inverted``, ``stereochem_integrity_pass`` and a
    ``veto`` label: ``VETO_CHIRALITY_INVERSION`` (any centre or E/Z bond differs), ``VETO_POSE_LIGAND_MISMATCH`` (the pose is not that molecule: fails closed),
    ``VETO_STEREO_UNSPECIFIED`` (only with ``require_specified``). A SMILES with unspecified centres cannot be checked there: ``verifiable`` is then False.
    """
    from rdkit import Chem

    out: dict[str, Any] = {"ligand_mapping": "none", "connectivity_verified": False, "chiral_centers_expected": [], "chiral_centers_unspecified": [], "chiral_centers_inverted": [],
                           "double_bonds_expected": 0, "double_bonds_inverted": 0, "verifiable": False, "stereochem_integrity_pass": False, "veto": None, "error": None}
    template = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) and smiles else None
    if template is None:
        return {**out, "veto": VETO_POSE_LIGAND_MISMATCH, "error": "unparseable SMILES; the pose cannot be matched to it"}
    try:
        lig = read_pose_ligand(pose_text)
        mp = map_ligand_to_smiles(lig, template)
    except ValueError as exc:
        return {**out, "veto": VETO_POSE_LIGAND_MISMATCH, "error": str(exc) if "does not match" in str(exc) else f"pose ligand does not match the SMILES: {exc}"}
    xyz = np.asarray(lig["xyz"])[mp["index"]]
    cmp = _stereo_compare(template, xyz)
    out.update(cmp, ligand_mapping=mp["method"], connectivity_verified=mp["connectivity_verified"], verifiable=not cmp["chiral_centers_unspecified"])
    if cmp["chiral_centers_inverted"] or cmp["double_bonds_inverted"]:
        out["veto"] = VETO_CHIRALITY_INVERSION
    elif require_specified and cmp["chiral_centers_unspecified"]:
        out["veto"] = VETO_STEREO_UNSPECIFIED
    out["stereochem_integrity_pass"] = out["veto"] is None
    return out

@dataclass(frozen=True)
class StereoGatePolicy:
    """What a failed gate does to a score: ``veto`` (default, hard) or ``penalty`` (subtract ``penalty_per_inverted_centre`` per inverted centre / E-Z bond)."""

    mode: str = "veto"
    penalty_per_inverted_centre: float = 1.0

    def __post_init__(self) -> None:
        if self.mode not in ("veto", "penalty") or not self.penalty_per_inverted_centre > 0:
            raise ValueError(f"invalid stereochemistry gate policy: mode={self.mode!r}, penalty={self.penalty_per_inverted_centre!r}")

def gate_adjusted_score(score: float, gate: dict[str, Any], policy: StereoGatePolicy | None = None) -> float:
    pol = policy or StereoGatePolicy()
    if gate.get("stereochem_integrity_pass") is True:
        return score
    # a pose that is not the requested molecule, or is missing, can never be merely penalised
    if pol.mode == "veto" or gate.get("veto") != VETO_CHIRALITY_INVERSION:
        return -math.inf
    n = len(gate.get("chiral_centers_inverted", [])) + int(gate.get("double_bonds_inverted", 0))
    return score - pol.penalty_per_inverted_centre * max(n, 1)
