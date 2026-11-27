"""SCARdock bonding-atom evaluation (v5 warhead table).

For every docked pose (conformer) of a ligand, locate the covalent
warhead(s) by SMARTS substructure matching, identify the reactive
(bonding) atom, and measure its distance to the stored wild-type
bonding-atom coordinate (from scar.json). This reproduces the
original SCARdock 2023 step 62/63 semantics:

* atom indices are 0-based ranks in the (non-H) ligand;
* a ligand may yield several matches; all are reported;
* some warheads report more than one candidate bonding atom; all are
  measured and reported (per the original protocol).
"""
from __future__ import annotations

import csv
import math
import os

from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")




def load_warheads(path: str = None):
    """[(num, smarts, [key atoms])...] — bundled table by default (in-code,
    encoded since 2.0.1; the CSV is no longer shipped), or an explicit user
    CSV (columns Number/SMARTS)."""
    if path is not None:
        warheads = []
        with open(path) as f:
            for row in csv.DictReader(f):
                num = int(row["Number"])
                try:
                    patt = Chem.MolFromSmarts(row["SMARTS"])
                except Exception:
                    patt = None
                if patt is None:
                    continue
                from .warheads import KEY_ATOMS
        warheads.append((num, patt, KEY_ATOMS.get(num, [1])))
        return warheads
    # bundled table (in-code since 2.0.1)
    from . import warheads as _w
    warheads = []
    for w in _w.WARHEADS:
        try:
            patt = Chem.MolFromSmarts(w["smarts"])
        except Exception:
            patt = None
        if patt is None:
            continue
        from .warheads import KEY_ATOMS
        warheads.append((w["num"], patt, KEY_ATOMS.get(w["num"], [w["key_pos"]])))
    return warheads


_WARHEADS_CACHE = None


def all_warheads():
    global _WARHEADS_CACHE
    if _WARHEADS_CACHE is None:
        _WARHEADS_CACHE = load_warheads()
    return _WARHEADS_CACHE


def _dist(a, b) -> float:
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def analyze_smiles(smiles: str, conformers, ref_coords, warhead_num=None, top_N=None):
    """Evaluate bonding-atom distances for one ligand.

    smiles: the ligand SMILES as docked (input to the run)
    conformers: list of [(x, y, z), ...] per pose (atoms in ligand order)
    ref_coords: (x, y, z) from scar.json
    warhead_num: restrict to this v5 warhead (1-based) if given
    top_N: only report poses with index <= top_N

    Returns a list of dicts:
        {pose, bond_atom_rank (1-based in match), bond_atom_idx (0-based mol idx),
         symbol, distance, warhead}
    """
    mol = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else smiles
    if mol is None:
        return []
    tables = all_warheads()
    if warhead_num is not None:
        tables = [t for t in tables if t[0] == warhead_num] or tables
    out = []
    for pi, conf in enumerate(conformers, 1):
        if top_N is not None and pi > top_N:
            break
        for num, patt, keys in tables:
            try:
                matches = mol.GetSubstructMatches(patt)
            except Exception:
                matches = ()
            for match in matches:
                for n, idx in enumerate(match, 1):
                    if n in keys and idx < len(conf):
                        d = _dist(conf[idx], ref_coords)
                        out.append({
                            "pose": pi,
                            "bond_atom_rank": n,
                            "bond_atom_idx": int(idx),
                            "symbol": mol.GetAtomWithIdx(idx).GetSymbol(),
                            "distance": round(d, 3),
                            "warhead": num,
                        })
    return out


def conformers_from_sdf_multimodel(sdf_text: str):
    """[(x, y, z) per atom] list for each MODEL block (H-free SDF assumed)."""
    confs = []
    cur = None
    for ln in sdf_text.splitlines():
        if ln.startswith("MODEL") or ln.startswith("BEGIN"):
            if cur:
                confs.append(cur)
            cur = []
        elif ln == "ENDMDL" or ln == "END":
            if cur:
                confs.append(cur)
            cur = None
        elif cur is not None and ln.strip():
            parts = ln[:36].split()
            if len(parts) >= 3 and parts[0].lstrip("-").replace(".", "", 1).replace("E", "").isdigit():
                try:
                    cur.append((float(parts[0]), float(parts[1]), float(parts[2])))
                except ValueError:
                    cur = None
    return [c for c in confs if c]
