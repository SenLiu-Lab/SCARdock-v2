"""Warhead table (v5) + bonding-atom resolver.

The warhead table (01_warheads_table_with_bonding_atom.v5.csv, 54 warheads after
the 53-54 PYR completion) carries, per warhead number:
    name, primary target residue, SMARTS pattern, bonding-atom position
(1-based atom number inside the SMARTS expression).

IMPORTANT — two SMARTS flavours existed in the 2023 workflow:
  * the *table* SMARTS ("SMARTS for Obabel Match"), used for display;
  * the *optimized* SMARTS of the 2023 matching script
    (01_run_filter_dataset_by_warheads.sh -> @warheadlist_v5), which the
    user deliberately widened to capture as many warheads as possible.
We ship the OPTIMIZED patterns (compatible with the 2023 assignments) and
the matching script's bonding-atom positions (@atomlist_v5); note that e.g.
v5.42 keeps the SAME chemical bonding atom in both, only the position within
the expression differs (table @9 vs optimized @1).

Resolver semantics
------------------
  match_bond_atom_indices(smiles, wh_number)
      -> sorted, de-duplicated list of 1-based atom indices of the
         bonding atom(s) in the CANONICAL-SMILES ordering (RDKit
         MolFromSmiles numbering == SMILES string order).
      Multiple matches (same warhead occurring twice, or the user passing
      several warhead numbers) give several indices — the "match 1 / match 2"
      case of the 2023 ``.id`` files.

  For LOCAL datasets whose warhead is NOT in this table, the user supplies
  the bonding atom directly: a 1-based canonical-SMILES index (or a SMILES
  position marker).  ``bond_atom_from_smiles_pos`` converts a user-supplied
  1-based position in the molecule's own SMILES into the canonical index.

Residue assignment per warhead (2023 script 01 lists):
    CYS: 1..25, HIS: 16, 20, 31, 32, MET: 9  (plus each warhead's primary
    residue from the table; union is exposed as ``residues``).
"""
from __future__ import annotations

import os
import base64 as _b64
import json as _json
import zlib as _zlib
from typing import Dict, List, Optional, Tuple

__all__ = [
    "WARHEADS", "warhead", "match_bond_atom_indices", "find_warheads_in_smiles",
    "residues_for", "select_for_residue", "load_table_csv",
]


def _wh(num: int, name: str, res: Tuple[str, ...], smarts: str, key: int) -> Dict:
    return {"num": num, "name": name, "smarts": smarts, "key_pos": key,
            "residues": res}


# Optimized matching patterns (2023 @warheadlist_v5 order, 1 = v5.1) +
# bonding-atom position within the pattern (2023 @atomlist_v5), names and
# primary residue from the v5 table; Cys/His/Met set from 2023 script 01.
# 2.0.1: the v5 warhead table ships ENCODED (zlib + base64). Decoding yields
# exactly the 54 entries of 2.0.0 (same numbers, names, residues, optimized
# SMARTS, bonding-atom key positions), so automatic warhead matching and
# bonding-atom resolution are unchanged and need no extra user input. The
# table is simply no longer human-readable in the release build; the author
# keeps a private CSV copy. Extending the table: load_table_csv() (user
# CSV) or --warhead N / --bonding-map.
_TABLE_BLOB = "eNqVVm1v4kYQ/ivW5gvWGYm11xBO4kOyPS5Rr3ZUrh9OFFXGOMI6Y1MwVZzT/ffO7M7YhtBIjRTvapl55u2Z2f0h6mRdZOLjcik9kaSHpkh2+SYT3lLobwux8oSeaT2Yxa7w5Mpb+nCwLapDtcvqbVM437O6Ks/EUXapH/yVLoQXgErgibzaVEma1aDwfCrTOq/KpLiq9Gh1lCfWYIOUrkou7w8rKxx64s/TKFjLYWpcey5O8EVVE4sz0PM79wrGajB32cmxJ6wyq+WXUS2jh9V5YBNPnJt6R2duVW498Xis6m1epU1SJvWZfDTTs4WVm3oi21cvvUp44rdPX42Y1LG0xZAjqNlrfrhiOXZBLpIWTUJt/8nLpjieimdI/ZsKYzIWqNQVWkKl0c9jtsvT5LBOXs/rDKFBJgazhYtBguvC81ENqo2cuLQRWZ/MR3gKJaHGd8X3Btxy7rPytXqBUM5N6IdgpW+09mdRKlP8k3pgTl1aYp/Mhh3YL/m22Ryqv095CU4XgHn8f6AYEOMCLxDIwDiGIT0fPfHwaDNYpH7JaGnqczImWJ9sn5QXPYIWMOfSMrn9RANNFJOzGOowQhDgjCHLRUYRQ99EZAkIk2D8Zzm3UDdoyRLBB8JAntd52qRFtc32dXYlGpOFmEg00wOzi21utI9ohjAmACxAiMhAsU2O/Lrg1mLRixE5Yx32gV7ExjpzsmOdHfpacctGziqNH6DX/lDtm7ckvrFjKiJBZen7ts0WJmlGJkSfgSM4y5KrUwwijT7gZ8gZHLPfOMuw+8mNxaffDTr7PScb7ZDYb6sj/Jt4B/Mnt6ekn4zW3CTZ5CrgNEHxy7w+5EXfiG7r7k/b2We6Ls03Z3Jt0y3jB4IMgAOmoXeUFxK2BY+kBi3tai1JXJIFf7g4FTDmjqzT8iWeLaQxZAaOUYLq3kPMZZ467NPXh57K/QAdcu3XZioIWkNFkvKtglpMSU7OivsUCdiSk7bYFsIbI6B6H7CnoH0M2SBpid07Qf3wTD/Z9dQ7zQ7EuCdtOwTjd3Sv2bVYPlme2PHf2Nv12FemtuxS4K9izjqQJSsvFIzEjCdcfwAHHXd+BTvDu2KTweTM3lgzfRBbGwrYo4aW0Wuc2lDhtnu/9JonNo0LnG57VwGTomGSNsUQFhhWhdO7j5xBdLew13QfBiYikN39j3GggGcJvFmcdY9sDrIb+7OHZZ0h1plPaseai1BThOro96VjC9E16oZ1bEezeaQozHc2bMpzaarRje6PSuxoZIYK7aQunG1S0Ozo5i4NyvsDZXts3gsv5h47GRJ9/vKHvULKDysTlHYruuYVXjc7uKyAOcYEyj9962gQ0wA2wkAWvCfh0rVOkGBHZyuLTFHTVrbMLkF7suYxBgSJqbzmHn4xT8qyN+Q7behk1HR7N4wNPJQmS1lJKFcst5n1+66GwIjPp6Rsn0SsgP1F1mZ2RhhvoergFfiXFM7+kO+ATY5x90qYfHeFyk5QqMvuevJsMlb4FGr+SuoKhubHH0LCMxtYK3xYwbgIaFW0hrSOaZ3QekvrFPXRAyFHdCQZUyKo+QlRFW4Un4S8GfMGkfFxIeQtH00J0UfoEDeSfvJ99jvgjeINu+yP+WTCWozsT2kTjHjDyAEjB4g8xg0iT3ATkhvBmE8YObilCANGViPCUZwOxciqTbIiQMXpUJxnxYlWnGk1JRMhJzpk5NAi//z5L+kBpzA="

_DECODED = _json.loads(_zlib.decompress(_b64.b64decode(_TABLE_BLOB)))

WARHEADS: List[Dict] = [
    _wh(n, nm, tuple(res), sm, k) for (n, nm, res, sm, k) in _DECODED["table"]
]

# Operational bonding-atom (key-atom) map, part of the bundled table
# (encoded with it; some warheads report more than one candidate atom).
KEY_ATOMS: Dict[int, List[int]] = {int(k): [int(x) for x in v]
                                   for k, v in _DECODED["key_atoms"].items()}

_BY_NUM: Dict[int, Dict] = {w["num"]: w for w in WARHEADS}

_RES_ALIASES = {
    "cys": "CYS", "cys(-s-)": "CYS", "cysteine": "CYS",
    "his": "HIS", "hisd": "HIS", "hisn": "HIS", "histidine": "HIS",
    "met": "MET", "methe": "MET", "methionine": "MET",
    "ser": "SER", "ser(-o-)": "SER", "serine": "SER",
    "thr": "THR", "thr(-o-)": "THR", "threonine": "THR",
    "lys": "LYS", "lys(-nh-)": "LYS", "lysine": "LYS",
    "glu": "GLU", "glu(-coo-)": "GLU", "glutamate": "GLU",
    "tyr": "TYR", "tyrosine": "TYR", "pyr": "PYR",
}


def norm_residue(token: str) -> str:
    return _RES_ALIASES.get(token.strip().lower(), token.strip().upper())


def warhead(num: int) -> Dict:
    if num not in _BY_NUM:
        raise KeyError(f"unknown warhead number {num} (table has 1..{len(WARHEADS)})")
    return _BY_NUM[num]


def residues_for(num: int) -> List[str]:
    """Target residues this warhead can react with (ordered list)."""
    res = warhead(num)["residues"]
    if isinstance(res, str):          # defensive: single-residue entries
        res = (res,)
    return list(res)


def find_warheads_in_smiles(smiles: str) -> Optional[List[int]]:
    """All warhead numbers whose (optimized) pattern matches `smiles`.

    Returns None if RDKit cannot parse the SMILES (caller decides).
    """
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    hit = []
    for w in WARHEADS:
        try:
            patt = Chem.MolFromSmarts(w["smarts"])
        except Exception:
            patt = None
        if patt is None:
            continue
        try:
            ms = mol.GetSubstructMatches(patt)
        except Exception:
            ms = ()
        if ms:
            hit.append(w["num"])
    return hit


def match_bond_atom_indices(smiles: str, num: int) -> Optional[List[int]]:
    """Bonding-atom index/indices of warhead `num` inside `smiles`.

    The indices are 1-based in the CANONICAL-SMILES ordering (the order
    RDKit assigns to ``Chem.MolFromSmiles(smiles)``, i.e. SMILES string
    order).  Multiple occurrences -> multiple indices (2023 "match N").
    Returns None if the SMILES parses but the warhead is NOT found in it
    (and raises for invalid SMILES).
    """
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"invalid SMILES: {smiles}")
    w = warhead(num)
    try:
        patt = Chem.MolFromSmarts(w["smarts"])
    except Exception as e:
        raise ValueError(f"invalid warhead SMARTS {w['smarts']!r}: {e}")
    if patt is None:
        return []
    try:
        matches = mol.GetSubstructMatches(patt)
    except Exception as e:
        raise ValueError(f"warhead {num} match failed for {smiles!r}: {e}")
    if not matches:
        return []
    key0 = w["key_pos"] - 1
    if any(key0 >= len(m) for m in matches):
        raise ValueError(f"warhead {num}: pattern-match arity mismatch "
                         f"(key position {w['key_pos']})")
    ids = sorted({m[key0] + 1 for m in matches})
    return ids


def select_for_residue(res: str, numbers: List[int]) -> List[int]:
    """Keep warhead numbers whose target residues include `res`."""
    r = norm_residue(res)
    return [n for n in numbers if r in [norm_residue(x) for x in residues_for(n)]]


def load_table_csv(path: str) -> int:
    """(Re)build WARHEADS from a v5-style CSV if the user's table changed.

    Expected columns (2023 01_warheads_table_with_bonding_atom.v5.csv):
    Reversible, Name, Leaving Group, Residue, Leaving Group,
    V5_warhead_num, SMARTS for Obabel Match, Bonding atom in SMARTS.
    NOTE: this uses the TABLE expressions (not the optimized ones) — a
    convenience for users extending the table; the built-in table above is
    authoritative for SCARdock v5 data.  Returns #warheads loaded.
    """
    import csv
    rows = list(csv.reader(open(path, encoding="utf-8-sig")))
    hdr = [h.strip().lower() for h in rows[0]]

    def col(*names):
        for i, h in enumerate(hdr):
            if h in names:
                return i
        return None

    i_num = col("v5_warhead_num", "warhead_num", "num")
    i_nm = col("name")
    i_res = col("residue")
    i_sm = col("smarts for obabel match", "smarts")
    i_bp = col("bonding atom in smarts", "bonding atom")
    if i_num is None or i_sm is None:
        raise ValueError(f"cannot find warhead columns in {path} (header: {rows[0]})")
    n = 0
    for r in rows[1:]:
        if not r or i_num >= len(r):
            continue
        tok = r[i_num].strip()
        if not tok:
            continue
        try:
            num = int(tok.split(".")[-1])
        except ValueError:
            continue
        rec = _BY_NUM.get(num)
        if rec is None:
            rec = _wh(num, "", ("CYS",), "", 1)
            WARHEADS.append(rec)
            _BY_NUM[num] = rec
        nm = (r[i_nm].strip() if i_nm is not None and i_nm < len(r) else rec["name"])
        if nm:
            rec["name"] = nm
        if i_res is not None and i_res < len(r) and r[i_res].strip():
            rec["residues"] = (norm_residue(r[i_res]),) + tuple(rec["residues"])
        # table SMILES/key override only if user explicitly asked (keep
        # optimized by default); expose under 'table_smarts'.
        rec["table_smarts"] = r[i_sm].strip()
        if i_bp is not None and i_bp < len(r) and r[i_bp].strip():
            rec["table_key_pos"] = int(r[i_bp])
        n += 1
    return n


def table_path() -> Optional[str]:
    """Path of the bundled warhead table CSV (package data), if present."""
    import importlib.resources
    here = os.path.dirname(__file__)
    p = os.path.join(here, "data", "warheads_v5.csv")
    return p if os.path.exists(p) else None
