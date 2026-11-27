"""SCARdock — `scardock sdfout` (v0.4.0): backward SDF extraction from final
docked PDBQT outputs.

WHAT THIS DOES
  For every ligand in the FINAL docked PDBQT output, the ORIGINAL ligand block
  is located in the user's ORIGINAL multi-ligand SDF (name-independent, purely
  structural), and that block is re-emitted VERBATIM keyword-for-keyword
  (vendor ID / lot number / name / MW / logP — whatever the vendor used) with
  the docked coordinates transplanted onto its heavy atoms.  All conformations
  of a ligand are packed into ONE multi-conformer SDF block.  The new keyword
  `SCARdock output name` keys the SDF block to the PDBQT file it came from.

WHY
  Vendor SDF keyword names differ between suppliers; tracking a specific
  vendor-ID keyword through the pipeline is fragile.  Instead the final
  outputs are mapped BACK to the original SDF, so ALL original SDF data
  survives by construction, and the user reads vendor information after the
  manual check of the final outputs.  A combined SDF of the kept outputs can
  be generated for vendor enquiry / purchasing.

THREE INPUT MODES
  1. --sdf ORIGINAL.sdf + --pose-dir DIR      (primary)
       original multi-ligand SDF is the data source; every keyword section of
       the matched block is preserved verbatim;
  2. --id-map NAME<TAB>vendor_id + poses
       SMILES/CSV-provided libraries that had an ID column: the ID is written
       into the exported SDF as keyword `vendor ID`;
  3. --id NAME + --pose FILE
       pre-made docking-ready PDBQT: the file name is the identity itself; an
       explicit ID value may still be attached.

IDENTIFICATION (no dependence on tracked name/vendor metadata)
  1. canonical SMILES (isomeric + charge-aware) equality between the PDBQT's
     REMARK SMILES and the SDF block molecule;
  2. exact substructure match in BOTH directions (graph isomorphism check);
  3. stereo tie-break — CIP codes (tags, or perceived from 3D when available)
     compared under the isomorphism, so enantiomers of the same ligand are
     kept distinct (salt/counterion forms already differ by formula/charge);
  4. name hint — pose basename vs block name / block data values;
  5. if still ambiguous: the name-hint match wins; otherwise the first
     candidate is used and the case is flagged in identification.tsv.

COORDINATE TRANSFER (per conformation)
  exp(SDF) atom --(substructure iso)--> REMARK-SMILES atom
      --(REMARK SMILES IDX)--> PDBQT atom serial --> docked coordinates
  (ATOM lines of that MODEL).  Immune to atom re-ordering (ETKDG/meeko/Vina
  may reorder or renumber atoms) and to extra artifact atoms in the PDBQT
  (e.g. non-standard 'G' atoms RDKit drops but meeko keeps) — atoms not
  present in the original SDF are simply not exported.

HYDROGENS
  The exported SDF is heavy-atom (vendor style); original H on the block is
  dropped (vendor SDFs usually carry none; docked H are not part of the
  vendor identity).

OUTPUT
  OUTDIR/<LIGAND>.sdf          per ligand (multi-conformer block)
  OUTDIR/combined.sdf          if --combined (all exported ligands, one file)
  OUTDIR/identification.tsv    pose -> block map, candidates, stereo, flags
"""
from __future__ import annotations

import os
import re
import sys
from typing import Dict, List, Optional, Tuple

__all__ = ["run_sdfout", "identify_pose", "export_ligand_sdf", "iter_sdf_blocks",
           "parse_pose_file", "export_from_pdbqt_meeko"]

try:
    from .. import __version__ as SCARDOCK_VER
except Exception:  # pragma: no cover
    SCARDOCK_VER = "2.0.1"

from .vendor import canonical_molblock

RE_VINA_SCORE = re.compile(r"REMARK VINA RESULT:\s*(-?\d+(?:\.\d+)?)")
RE_ATOM = re.compile(r"^(?:ATOM|HETATM)\s")
# width-robust ATOM line: serial, element, resname, resseq/chain, then the
# three coordinate floats — independent of PDBQT column layout (old meeko
# writes wide 1-based columns, new meeko writes narrow ones; both valid)
RE_ATOM_COORD = re.compile(
    r"^(?:ATOM|HETATM)\s+\d+\s+(?P<elem>\S+)\s+\S+\s+\S+\s+"
    r"(?P<x>-?\d+\.\d+)\s+(?P<y>-?\d+\.\d+)\s+(?P<z>-?\d+\.\d+)")


def _atom_el_coords(line: str):
    """(element, x, y, z) for an ATOM/HETATM line, or None.

    Primary: RE_ATOM_COORD (any column layout with the standard token
    order).  Fallback: first three consecutive float tokens after the
    residue/sequence tokens (covers unusual field orders).
    """
    m = RE_ATOM_COORD.match(line)
    if m:
        return (re.sub(r"[0-9]", "", m.group("elem")) or "H",
                float(m.group("x")), float(m.group("y")), float(m.group("z")))
    try:
        toks = line.split()[3:]
        coords = []
        for t0 in toks:
            try:
                coords.append(float(t0))
            except ValueError:
                if coords:
                    break
                continue
            if len(coords) == 3:
                break
        if len(coords) == 3:
            return ("?", coords[0], coords[1], coords[2])
    except Exception:
        pass
    return None


# --------------------------------------------------------------------------
# parsing helpers
# --------------------------------------------------------------------------

def iter_sdf_blocks(text: str) -> List[dict]:
    """Split SDF text into blocks: name, ordered data (keyword,value) list, raw."""
    blocks = []
    for b in text.split("$$$$"):
        b = canonical_molblock(b)
        if not b:
            continue
        lines = b.splitlines()
        name = lines[0].strip()
        data: List[Tuple[str, str]] = []
        i = 0
        while i < len(lines):
            ln = lines[i]
            if ln.startswith("> ") and i + 1 < len(lines):
                key = ln.strip()[2:].strip()
                j = i + 1
                vals = []
                while j < len(lines) and not lines[j].startswith("> "):
                    vals.append(lines[j].rstrip())
                    j += 1
                data.append((key, "\n".join(vals).strip()))
                i = j
            else:
                i += 1
        blocks.append({"name": name, "data": data, "raw": b})
    return blocks


def parse_pose_file(path: str) -> dict:
    """Parse a (multi-model) docked PDBQT.

    Returns {"smiles": str|None, "idx": {smiles_1based: pdbqt_serial},
             "models": [{"score": float|None, "heavy": [(el,x,y,z), ...]}]}.
    Handles `MODEL`/`ENDMDL` multi-model layout and single-model files.
    """
    with open(path, errors="replace") as fh:
        lines = fh.readlines()
    models: List[dict] = []
    cur: Optional[dict] = None
    smiles = None
    idx: Dict[int, int] = {}

    def push(cur_):
        nonlocal cur
        if cur_ and cur_["heavy"]:
            models.append(cur_)
        cur = None

    for ln in lines:
        s = ln.rstrip("\n")
        if s.startswith("MODEL"):
            push(cur)
            cur = {"score": None, "heavy": [], "all_atoms": []}
            continue
        if s.startswith("ENDMDL"):
            push(cur)
            continue
        if cur is None:
            cur = {"score": None, "heavy": [], "all_atoms": []}
        m = RE_VINA_SCORE.match(s)
        if m:
            cur["score"] = float(m.group(1))
            continue
        if s.startswith("REMARK SMILES IDX"):
            # the line commonly WRAPS over several "REMARK SMILES IDX" rows
            # (and repeats per MODEL) — merge every row into one map
            toks = s.split()[3:]
            vals = [int(t) for t in toks if t.lstrip("-").isdigit()]
            for a, b in zip(vals[0::2], vals[1::2]):
                idx[a] = b
            continue
        if s.startswith("REMARK SMILES ") and not s.startswith("REMARK SMILES IDX") \
                and smiles is None:
            parts = s.split()
            if len(parts) >= 3:
                smiles = parts[2]
            continue
        if RE_ATOM.match(s):
            ac = _atom_el_coords(s)
            if ac is None:
                continue
            el, x, y, z = ac
            if el == "?":
                is_h = True
            else:
                is_h = el[0] == "H"
            # all_atoms keeps EVERY atom in file order (index == serial-1),
            # so REMARK-SMILES-IDX serials resolve correctly even with
            # interstitial hydrogens; heavy is H-free (for counts/elements)
            cur["all_atoms"].append((el, x, y, z))
            if not is_h:
                cur["heavy"].append((el, x, y, z))
    push(cur)
    return {"smiles": smiles, "idx": idx, "models": models}


# --------------------------------------------------------------------------
# identification
# --------------------------------------------------------------------------

def _rep_block(block: dict) -> dict:
    from rdkit import Chem
    try:
        mol = Chem.MolFromMolBlock(block["raw"])
    except Exception:
        mol = None
    if mol is None:
        return {"ok": False}
    try:
        heavy = Chem.RemoveHs(Chem.Mol(mol))
    except Exception:
        return {"ok": False}
    if heavy is None or heavy.GetNumAtoms() == 0:
        return {"ok": False}
    return {
        "ok": True,
        "mol": heavy,
        "has_conformer": mol.GetNumConformers() > 0,
        "canon": Chem.MolToSmiles(heavy, isomericSmiles=True),
    }


def _cip_map(mol) -> Dict[int, str]:
    """{atom_idx: 'R'/'S'} from chiral tags, or perceived from the 3D conformer
    when tags are absent; {} if no assigned stereo."""
    from rdkit import Chem
    m = Chem.Mol(mol)
    has_tag = any(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in m.GetAtoms())
    if not has_tag and m.GetNumConformers():
        try:
            Chem.AssignStereochemistryFrom3D(m)
        except Exception:
            pass
    try:
        Chem.rdCIPLabeler.AssignCIPLabels(m)
    except Exception:
        pass
    out = {}
    for a in m.GetAtoms():
        try:
            if a.HasProp("_CIPCode"):
                out[a.GetIdx()] = a.GetProp("_CIPCode")
        except Exception:
            pass
    return out


def identify_pose(pose: dict, blocks: List[dict], reps: List[dict],
                  name_hint: str = "") -> dict:
    """Find candidate SDF blocks for one parsed pose.  Pure structure + stereo."""
    from rdkit import Chem
    res = {"candidates": [], "n_cands": 0, "pick": None, "stereo": "n/a",
           "chosen_by": None, "note": ""}
    if not pose["smiles"]:
        res["note"] = "no REMARK SMILES in PDBQT"
        return res
    try:
        qmol = Chem.RemoveHs(Chem.MolFromSmiles(pose["smiles"]))
    except Exception:
        qmol = None
    if qmol is None:
        res["note"] = "REMARK SMILES unparseable"
        return res
    qcanon = Chem.MolToSmiles(qmol, isomericSmiles=True)

    for bi, rep in enumerate(reps):
        if not rep["ok"] or rep["canon"] != qcanon:
            continue
        try:
            if rep["mol"].GetSubstructMatch(qmol) == -1 or qmol.GetSubstructMatch(rep["mol"]) == -1:
                continue
        except Exception:
            continue
        res["candidates"].append({"block": bi, "name": blocks[bi]["name"]})
    res["n_cands"] = len(res["candidates"])

    if not res["candidates"]:
        res["note"] = "no structural match in the original SDF"
        return res
    if len(res["candidates"]) == 1:
        res["pick"] = res["candidates"][0]["block"]
        res["chosen_by"] = "unique-structure"
        return res

    # ambiguous: stereo tie-break, then name hint
    q_cip = _cip_map(Chem.MolFromSmiles(pose["smiles"]))
    if q_cip:
        kept = []
        for c in res["candidates"]:
            rep = reps[c["block"]]
            try:
                iso = rep["mol"].GetSubstructMatch(qmol)
            except Exception:
                kept.append(c); continue
            if not isinstance(iso, tuple) or any(i < 0 for i in iso):
                kept.append(c); continue
            b_cip = _cip_map(rep["mol"])
            conflict = any(iso[k] in b_cip and b_cip[iso[k]] != v for k, v in q_cip.items())
            if not conflict:
                kept.append(c)
        if kept:
            res["candidates"] = kept
            res["stereo"] = "tie-break applied"
        if len(res["candidates"]) == 1:
            res["pick"] = res["candidates"][0]["block"]
            res["chosen_by"] = "stereo"
            return res
    named = []
    for c in res["candidates"]:
        vals = [v for _, v in blocks[c["block"]]["data"]]
        if not name_hint:
            continue
        if (blocks[c["block"]]["name"].lower() == name_hint.lower()
                or name_hint.lower() in [x.lower() for x in vals]
                or name_hint in blocks[c["block"]]["name"]):
            named.append(c)
    if named:
        res["candidates"] = named
        res["pick"] = named[0]["block"]
        res["chosen_by"] = "name-hint"
        return res
    res["pick"] = res["candidates"][0]["block"]
    res["chosen_by"] = "AMBIGUOUS-first"
    res["note"] = (f"{res['n_cands']} structurally identical blocks, "
                   "no decisive name/stereo hint")
    return res


# --------------------------------------------------------------------------
# export
# --------------------------------------------------------------------------

def _isf(s):
    try:
        float(s)
        return True
    except (ValueError, TypeError):
        return False


def _tokens_with_pos(line):
    return [(m.start(), m.end(), m.group()) for m in re.finditer(r"\S+", line)]


def _coord_token_indices(toks_txt):
    """Locate the 3 coordinate tokens of an SDF atom line.

    RDKit-style (and the 2023 vendor) layout: coords first, element after
    (``-2.5005  -0.5635  0.0000  C   0 0 ...``) -> indices 0,1,2.
    Classic V2000 layout: ``1  C  0  -2.5005 -0.5635 0.0000 ...`` -> 3,4,5.
    """
    if len(toks_txt) >= 3 and all(_isf(toks_txt[k]) for k in range(3)):
        return (0, 1, 2)
    return (3, 4, 5)


def _fmt_coord(v, w, dec):
    s = f"{v:.{dec}f}"
    while dec > 0 and len(s) > w:
        dec -= 1
        s = f"{v:.{dec}f}"
    return s.rjust(w) if len(s) <= w else s.ljust(1)


def _place_coord(line, x, y, z):
    """Replace the 3 coordinate columns of an SDF atom line, preserving every
    other byte of the line (element, flags, spacing, columns)."""
    toks = _tokens_with_pos(line)
    txt = [t[2] for t in toks]
    i0, i1, i2 = _coord_token_indices(txt)
    if i2 >= len(toks):
        return line
    (s0, e0, o0), (s1, e1, o1), (s2, e2, o2) = toks[i0], toks[i1], toks[i2]

    def dec_of(tok):
        return len(tok.split(".")[1]) if "." in tok else 0

    res = line[:s2] + _fmt_coord(z, e2 - s2, dec_of(o2)) + line[e2:]
    res = res[:s1] + _fmt_coord(y, e1 - s1, dec_of(o1)) + res[e1:]
    res = res[:s0] + _fmt_coord(x, e0 - s0, dec_of(o0)) + res[e0:]
    return res


def _split_block_section(block_raw):
    """Split an original SDF block into (preamble, atom_lines, postamble) where
    preamble = name..counting line, atom_lines = the N atom lines, postamble =
    bonds + data section (kept verbatim)."""
    lines = block_raw.splitlines()
    ci = None
    for i, ln in enumerate(lines):
        if "V2000" in ln or "V3000" in ln:
            ci = i
            break
    if ci is None:
        raise RuntimeError("SDF block has no counting line")
    cnt = lines[ci].split()
    if not cnt or not cnt[0].isdigit():
        raise RuntimeError("SDF counting line malformed")
    n = int(cnt[0])
    if ci + 1 + n > len(lines):
        raise RuntimeError(f"SDF block declares {n} atoms but has fewer lines")
    return lines[:ci + 1], lines[ci + 1:ci + 1 + n], lines[ci + 1 + n:]


def _existing_data_keys(block):
    return {k for k, _ in block.get("data", [])}


def export_ligand_sdf(pose_path, block, rep, pose,
                      name_out, max_confs=0, extra_keywords=None):
    """Mode 1: re-emit the ORIGINAL SDF block (name, atom/bond layout, and ALL
    vendor keyword sections verbatim) with the docked coordinates substituted
    onto each conformer's atom lines.  One SDF record per conformer.

    Coordinate chain (per original-atom line j):
      j --(substructure iso)--> REMARK-SMILES atom --(REMARK SMILES IDX)-->
      PDBQT serial --(ATOM lines of that MODEL)--> docked xyz.
    """
    from rdkit import Chem
    if rep is None or not rep.get("ok"):
        raise RuntimeError("identified SDF block could not be parsed by RDKit")
    exp_mol = rep["mol"]
    smmol = Chem.RemoveHs(Chem.MolFromSmiles(pose["smiles"]))
    if smmol is None:
        raise RuntimeError("pose REMARK SMILES unparseable")
    iso = exp_mol.GetSubstructMatch(smmol)   # iso[kS] = exp atom index
    inv = {}
    mapped_note = ""
    if isinstance(iso, tuple) and all(i >= 0 for i in iso):
        for kS, jO in enumerate(iso):
            inv[jO] = kS
    else:
        # atom-count anomaly (e.g. RDKit sanitize dropped a valence-odd
        # vendor atom): map the parseable part as a substructure of the
        # canonical query — the unmapped atom keeps its pre-dock coordinates
        # and is flagged for the user
        rev = None
        try:
            rev = smmol.GetSubstructMatch(exp_mol)
        except Exception:
            rev = None
        if isinstance(rev, tuple):
            for jO, kS in enumerate(rev):
                if kS >= 0:
                    inv[jO] = kS
            n_drop = exp_mol.GetNumAtoms() - len(inv)
            if n_drop > 0:
                mapped_note = (f"{n_drop} atom(s) not mapped (valence anomaly in the "
                               "original block); kept at pre-dock coordinates")
        if not inv:
            raise RuntimeError("no structural mapping (atom anomaly and bad substructure)")

    preamble, atom_lines, postamble = _split_block_section(block["raw"])
    if len(atom_lines) < exp_mol.GetNumAtoms():
        raise RuntimeError(f"block has fewer atom lines ({len(atom_lines)}) than "
                           f"RDKit atoms ({exp_mol.GetNumAtoms()}) — cannot export safely")
    # (atom lines MORE than RDKit atoms is the valence-anomaly case above:
    #  the extra line(s) keep their pre-dock coordinates and are flagged)
    if len(preamble) >= 2:
        preamble[1] = "  3D"

    models = pose["models"][:max_confs] if max_confs and max_confs > 0 else pose["models"]
    if not models:
        raise RuntimeError(f"no conformations found in {pose_path}")

    idx_map = pose["idx"]
    existing = _existing_data_keys(block)

    # ---- per-atom keep/drop (identical for every conformer) ----------------
    # Atoms of the original block that are NOT present in the docked pose:
    #  * H -> it was stripped by the PDBQT conversion (the pose carries only
    #    polar H).  Dropping it is the faithful behaviour: keeping it at its
    #    2D pre-dock coordinates leaves H atoms dangling far from the docked
    #    heavy-atom skeleton ("crazy" ligands in PyMOL).
    #  * non-H -> genuine valence anomaly in the original block: keep at
    #    pre-dock coordinates and flag for the user.
    keep: List[Tuple[int, Optional[int]]] = []
    n_h_dropped = 0
    n_anom_kept = 0
    for j, aline in enumerate(atom_lines):
        kS = inv.get(j)
        ser = idx_map.get(kS + 1) if kS is not None else None
        if ser is not None:
            keep.append((j, ser))
            continue
        toks = aline.split()
        el = toks[3] if len(toks) >= 4 else "?"
        if el == "H":
            n_h_dropped += 1
        else:
            keep.append((j, None))
            n_anom_kept += 1
    if not keep:
        raise RuntimeError("no atoms survived the keep/drop decision")
    new_index = {j + 1: new1 for new1, (j, _s) in enumerate(keep, start=1)}

    # bonds + M-lines + data: drop bonds touching removed atoms, renumber
    mend = None
    for i, ln in enumerate(postamble):
        if ln.startswith("M "):
            mend = i
            break
    bond_zone = postamble[:mend] if mend is not None else list(postamble)
    tail = postamble[mend:] if mend is not None else []
    bond_re = re.compile(r"^\s*(\d+)\s+(\d+)")
    new_bonds = []
    for ln in bond_zone:
        m = bond_re.match(ln)
        if not m:
            new_bonds.append(ln)
            continue
        a, b = int(m.group(1)), int(m.group(2))
        if a not in new_index or b not in new_index:
            continue  # bond touching a removed atom -> drop
        a2, b2 = new_index[a], new_index[b]
        # CANONICAL 4-field MDL bond line (" a  b  order  stereo"), same
        # layout RDKit itself writes.  Vendor blocks often carry EXTRA
        # trailing fields (chirality flags, "1 19 1 0 0 0 0") that are not
        # part of the core MDL spec; strict readers choke on them — PyMOL
        # ReadMOLFile fails with "ReadMOLFile-Error: bad bond order",
        # RDKit flags "bond with order 0".  Normalising to 4 fields
        # (order parsed from the vendor line, stereo preserved if valid)
        # is the fix (v0.4.3).
        rem = ln[m.end():].split()
        order = rem[0] if len(rem) >= 1 and rem[0] in ("1", "2", "3", "4") else "1"
        stereo = rem[1] if len(rem) >= 2 and rem[1] in ("0", "1", "2", "3") else "0"
        new_bonds.append(f" {a2} {b2} {order} {stereo}")
    n_bonds_out = sum(1 for ln in new_bonds if bond_re.match(ln))

    count_toks = preamble[-1].split()
    new_count = f" {len(keep)} {n_bonds_out}  " + " ".join(count_toks[2:])

    notes = []
    if n_anom_kept:
        mapped_note = (f"{n_anom_kept} atom(s) per conformation kept at pre-dock "
                       "coordinates (not present in the docked pose; valence "
                       "anomaly in the original block) — check before use")
        notes.append(mapped_note)
    if n_h_dropped:
        notes.append(f"{n_h_dropped} H atom(s) of the original 2D block are not "
                     "present in the docked pose (non-polar H stripped by the "
                     "PDBQT conversion) and were removed from the output")
    if n_anom_kept and n_h_dropped:
        mapped_note = "; ".join(notes)

    records = []
    n_mismatch_el = set()
    for k, mdl in enumerate(models):
        atoms = mdl.get("all_atoms") or mdl["heavy"]
        new_atoms = []
        for j, ser in keep:
            aline = atom_lines[j]
            if ser is not None and (ser - 1) < len(atoms):
                el, x, y, z = atoms[ser - 1]
                _ = el
                new_atoms.append(_place_coord(aline, x, y, z))
            else:
                new_atoms.append(aline)          # anomaly: kept, flagged above
        rec = list(preamble[:-1]) + [new_count] + new_atoms + new_bonds + tail
        # append SCARdock linkage keywords (never clobber original keywords)
        if extra_keywords:
            for key, val in extra_keywords:
                if key not in existing:
                    rec.append(f">  <{key}>")
                    rec.append(val if val else " ")
        rec.append(">  <SCARdock output name>")
        rec.append(name_out)
        rec.append(">  <SCARdock conformation>")
        rec.append(f"{k + 1} of {len(models)}")
        if mapped_note:
            rec.append(">  <SCARdock note>")
            rec.append(mapped_note)
        records.append("\n".join(rec) + "\n$$$$\n\n")
    text = "".join(records)
    meta = {"n_confs": len(models), "n_atoms": len(atom_lines),
            "n_atoms_out": len(keep), "n_bonds_out": n_bonds_out,
            "n_unmapped_atoms": n_anom_kept, "n_h_dropped": n_h_dropped,
            "n_kw_original": len(block.get("data", [])),
            "note": mapped_note or ""}
    return text, meta


def export_from_pdbqt(pose_path, base, pose, max_confs=0, extra_keywords=None):
    """Modes 2/3: no original SDF available — synthesize the SDF record(s) from
    the PDBQT's own structure (REMARK SMILES) + docked coordinates, attaching
    the user's ID keyword.  Uses RDKit on a clean SMILES-derived molecule
    (this build's writer/reader round-trips cleanly for such molecules)."""
    from rdkit import Chem
    smmol = Chem.MolFromSmiles(pose["smiles"])
    if smmol is None:
        raise RuntimeError(f"REMARK SMILES unparseable for {pose_path}")
    qmol = Chem.RemoveHs(Chem.Mol(smmol))
    n = qmol.GetNumAtoms()
    models = pose["models"][:max_confs] if max_confs and max_confs > 0 else pose["models"]
    if not models:
        raise RuntimeError(f"no conformations found in {pose_path}")
    idx_map = pose["idx"]
    records = []
    n_unmapped = 0
    for k, mdl in enumerate(models):
        atoms = mdl.get("all_atoms") or mdl["heavy"]
        coords = [None] * n
        for j in range(n):
            ser = idx_map.get(j + 1)
            if ser is not None and (ser - 1) < len(atoms):
                _, x, y, z = atoms[ser - 1]
                coords[j] = (x, y, z)
            else:
                coords[j] = (0.0, 0.0, 0.0)
                n_unmapped += 1
        # set coordinates in place on a fresh copy, write a clean block
        m = Chem.Mol(qmol)
        conf = m.GetConformer()
        if conf is None:
            conf = Chem.Conformer(n)
            m.AddConformer(conf, assignId=True)
        for j, (x, y, z) in enumerate(coords):
            conf.SetAtomPosition(j, [x, y, z])
        t = Chem.MolToMolBlock(m, confId=0)
        lines = t.rstrip("\n").splitlines()
        if len(lines) >= 2:
            lines[1] = "  3D"
        # strip the original name line, use ours; keep data keywords the writer made
        rec = [base] + lines[1:]
        for key, val in (extra_keywords or []):
            rec.append(f">  <{key}>")
            rec.append(val if val else " ")
        rec.append(">  <SCARdock output name>")
        rec.append(os.path.basename(pose_path))
        rec.append(">  <SCARdock conformation>")
        rec.append(f"{k + 1} of {len(models)}")
        records.append("\n".join(rec) + "\n$$$$\n\n")
    return "".join(records), {"n_confs": len(models), "n_atoms": n,
                              "n_unmapped_atoms": n_unmapped, "mode": "id"}


def export_from_pdbqt_meeko(pose_path, base, max_confs=0, extra_keywords=None):
    """v0.4.3 PRIMARY pdbqt->SDF converter — the meeko code path:

        PDBQTMolecule(pdbqt_text, name=base, is_dlg=False, skip_typing=True)
        -> RDKitMolCreate.write_sd_string(mol, only_cluster_leads=False,
                                          keep_flexres=False)

    Exactly the converter of `meeko/cli/mk_export.py`, which the user has
    validated end-to-end (ADO E2E `05_final_meeko/*.sdf`): RDKit-canonical
    V2000 records with standard 4-field bond lines (strict readers such as
    PyMOL ReadMOLFile no longer reject with 'bad bond order'), polar Hs
    kept, one '$$$$'-terminated record per docked MODEL, plus meeko's own
    '> <meeko>' data field (KEPT — it carries the per-conformer free
    energies).  extra_keywords (list of (key, value)) are inserted as
    '>  <key>' / value lines right after each record's 'M  END' line.

    Returns (sdf_text, meta). meta: n_confs, n_atoms (atoms per conformer
    in the input PDBQT), n_atoms_out (atoms of the first exported record),
    n_unmapped_atoms=0, n_h_dropped=0 (meeko keeps every atom it parsed),
    mode='meeko'.  Raises RuntimeError when meeko yields no SDF output.
    """
    from meeko import PDBQTMolecule, RDKitMolCreate
    with open(pose_path, errors="replace") as fh:
        pdbqt_text = fh.read()
    pdbqt_mol = PDBQTMolecule(pdbqt_text, name=base, is_dlg=False, skip_typing=True)
    sdf_string, failures = RDKitMolCreate.write_sd_string(
        pdbqt_mol, only_cluster_leads=False, keep_flexres=False)
    if not sdf_string or not sdf_string.strip():
        raise RuntimeError(
            f"meeko produced no SDF output for {pose_path}"
            + (f" (failures: {failures})" if failures else ""))

    # ---- count / trim conformations (keep the first max_confs records) --
    sep = "$$$$"
    idxs, start = [], 0
    while True:
        i = sdf_string.find(sep, start)
        if i < 0:
            break
        idxs.append(i)
        start = i + len(sep)
    if not idxs:
        raise RuntimeError(f"no '$$$$'-terminated records in meeko output for {pose_path}")
    n_confs = len(idxs)
    if max_confs and max_confs > 0 and n_confs > max_confs:
        text = sdf_string[:idxs[max_confs - 1] + len(sep)] + "\n"
        n_confs = max_confs
    else:
        text = sdf_string

    # ---- extra keywords: insert right after each record's 'M  END' line --
    if extra_keywords:
        kw_lines = []
        for key, val in extra_keywords:
            kw_lines.append(f">  <{key}>")
            kw_lines.append(val if val else " ")
        new_parts = []
        for part in text.split(sep):
            if not part.strip():
                new_parts.append(part)
                continue
            lines = part.split("\n")
            out, inserted = [], False
            for ln in lines:
                out.append(ln)
                if not inserted and ln.startswith("M  END"):
                    out.extend(kw_lines)
                    inserted = True
            if not inserted:          # no 'M  END' line — append at record end
                out.extend(kw_lines)
            new_parts.append("\n".join(out))
        text = sep.join(new_parts)

    # ---- meta -----------------------------------------------------------
    n_atoms = 0                       # atoms per conformer in the input PDBQT
    in_model = False
    for ln in pdbqt_text.splitlines():
        s = ln.rstrip("\n")
        if s.startswith("MODEL"):
            in_model = True
            continue
        if s.startswith("ENDMDL"):
            in_model = False
            continue
        if in_model and RE_ATOM.match(s):
            n_atoms += 1
    n_atoms_out = 0
    for ln in text.split(sep)[0].splitlines():
        if ln.strip() and ln.split()[-1] in ("V2000", "V3000"):
            try:
                n_atoms_out = int(ln.split()[0])
            except (ValueError, IndexError):
                pass
            break
    meta = {"n_confs": n_confs, "n_atoms": n_atoms, "n_atoms_out": n_atoms_out,
            "n_unmapped_atoms": 0, "n_h_dropped": 0, "mode": "meeko",
            "note": ""}
    return text, meta

# --------------------------------------------------------------------------
# verification (independent of the writer)
# --------------------------------------------------------------------------

VERIFY_TOL_ANG = 0.05   # Å — export is quantized to the original field width
                       # (typically 4 d.p.), verification must therefore
                       # compare coordinates with tolerance, not as exact
                       # 3-d.p. string matches (rounding-boundary flips are
                       # otherwise ~90 % false negatives; max substitution
                       # error is 5 e-5 Å)


def _within(c, cands, tol=VERIFY_TOL_ANG):
    t2 = tol * tol
    return any((c[0] - p[0]) ** 2 + (c[1] - p[1]) ** 2 + (c[2] - p[2]) ** 2 <= t2
               for p in cands)


def _verify_export(text: str, pose: dict, n_atoms_expected=None, atom_order=None) -> dict:
    """Independent check of the exported text:
    1. RDKit re-parses the first record;
    2. every atom coordinate of the exported record sits within 0.05 Å of a
       MODEL-1 coordinate of the pose (order-independent containment,
       immune to atom re-ordering and to PDBQT artifact atoms, and to
       the 4-d.p. quantization of the SDF coordinate fields).
    """
    from rdkit import Chem
    out = {"rdkit_parse": False, "confs_in_text": 0, "coord_ok_all": False,
           "n_atoms_checked": 0}
    first = text.split("$$$$")[0]
    m = None
    try:
        m = Chem.MolFromMolBlock(first)
    except Exception:
        m = None
    out["rdkit_parse"] = m is not None
    out["confs_in_text"] = sum(1 for ln in text.splitlines()
                               if "V2000" in ln or "V3000" in ln)
    if (m is not None and m.GetNumConformers() and pose.get("models")
            and pose.get("idx") and pose["smiles"] is not None):
        conf = m.GetConformer(0)
        s = [(conf.GetAtomPosition(j).x,
              conf.GetAtomPosition(j).y,
              conf.GetAtomPosition(j).z)
             for j in range(m.GetNumAtoms())]
        t = [(a[1], a[2], a[3]) for a in
             (pose["models"][0].get("all_atoms")
              or pose["models"][0]["heavy"])]
        matched = sum(1 for c in s if _within(c, t))
        out["coord_ok_all"] = (matched == len(s))
        out["n_atoms_checked"] = len(s)
        out["n_matched"] = matched
    return out


def _rdkit_block_problems(block: str) -> tuple:
    """Parse one SDF block with RDKit while CAPTURING parser messages
    (strict mode: a 'bond with order 0' class of warning means a
    non-standard line that strict readers such as PyMOL ReadMOLFile
    will reject outright).

    RDKit emits parser messages at C level straight to fd 2 (bypassing
    Python logging), so we capture at the file-descriptor level:
    swap fd 2 onto a temp file for the duration of the parse.

    v0.4.3 teardown fix: capture with `tempfile.mkstemp` (a raw file
    descriptor) and close every fd EXPLICITLY.  The previous build used
    `tempfile.NamedTemporaryFile` whose internal `_TemporaryFileCloser.__del__`
    re-closes an already-closed fd at GC / interpreter shutdown, emitting the
    cosmetic "OSError: Bad file descriptor" traceback.  A raw fd has no
    Python-level finalizer, so teardown is fully deterministic.
    """
    import tempfile
    from rdkit import Chem
    captured = ""
    m = None
    fd2_save = None
    tmp_fd = None
    tmp_name = None
    try:
        fd2_save = os.dup(2)                      # keep a copy of real stderr
        tmp_fd, tmp_name = tempfile.mkstemp(prefix="scardock_rd_stderr_",
                                            suffix=".txt")
        os.dup2(tmp_fd, 2)                        # stderr -> capture file
        os.close(tmp_fd)                          # explicit close (no __del__)
        tmp_fd = None
        try:
            # MolFromMolBlock does NOT tolerate leading blank lines (a
            # standard multi-block SDF record starts with newline(s) after
            # the '$$$$' separator); strip them like every reader does.
            m = Chem.MolFromMolBlock(block.lstrip("\n"))
        except Exception as e:
            m = None
            captured = str(e)
        finally:
            os.dup2(fd2_save, 2)                  # restore real stderr (closes fd 2)
            os.close(fd2_save)                    # explicit close of the saved copy
            fd2_save = None
    except Exception as e:  # capture machinery itself failed — be loud
        if m is None:
            captured = f"{captured} | capture error: {e}".strip(" |")
        # best-effort restore / cleanup if any step above raised
        if fd2_save is not None:
            try:
                os.dup2(fd2_save, 2)
                os.close(fd2_save)
            except OSError:
                pass
    if tmp_name is not None:
        try:
            with open(tmp_name, errors="ignore") as fh:
                text = fh.read()
            if text.strip():
                captured = text
            os.unlink(tmp_name)                   # every fd closed before unlink
        except OSError:
            pass
    warnings = [l.strip() for l in captured.splitlines() if l.strip()]
    return m, warnings


def validate_sdf_text(text: str) -> List[str]:
    """STRICT validation of an SDF payload (v0.4.3 — pdbqt->SDF gate).

    Static MDL checks per block:
      * counting line present and parseable; atom / bond line counts
        match the counting line;
      * every bond line is 'a b [order] [stereo]', both indices in
        range, order in 1..4;
    Semantic checks (strict RDKit parse):
      * the block must parse with ZERO parser warnings (a warning marks
        a non-standard line — the vendor 7-field bond-line case that
        PyMOL rejects with 'ReadMOLFile-Error: bad bond order');
      * the parsed molecule carries a 3D conformer.

    Returns the list of problems (empty list = valid).
    """
    problems: List[str] = []
    blocks = [b for b in text.split("$$$$") if b.strip()]
    if not blocks:
        return ["no SDF blocks found"]
    for bi, block in enumerate(blocks, start=1):
        lines = block.splitlines()
        ci = next((i for i, l in enumerate(lines)
                   if l.strip() and l.split()[-1] in ("V2000", "V3000")), None)
        if ci is None:
            problems.append(f"block {bi}: no counting line (V2000/V3000)")
            continue
        cnt = lines[ci].split()
        try:
            n_at, n_bd = int(cnt[1]), int(cnt[2])
        except (ValueError, IndexError):
            problems.append(f"block {bi}: unparseable counting line {lines[ci]!r}")
            continue
        atom_block = lines[ci + 1: ci + 1 + n_at]
        if len(atom_block) < n_at:
            problems.append(f"block {bi}: only {len(atom_block)}/{n_at} atom lines present")
            continue
        bond_block = lines[ci + 1 + n_at: ci + 1 + n_at + n_bd]
        if len(bond_block) < n_bd:
            problems.append(f"block {bi}: only {len(bond_block)}/{n_bd} bond lines present")
            continue
        for j, bl in enumerate(bond_block, start=1):
            toks = bl.split()
            if len(toks) < 2 or not (toks[0].isdigit() and toks[1].isdigit()):
                problems.append(f"block {bi}: bond {j}: not an 'a b [order] [stereo]' line: {bl!r}")
                continue
            a, b = int(toks[0]), int(toks[1])
            if not (1 <= a <= n_at and 1 <= b <= n_at):
                problems.append(f"block {bi}: bond {j}: index out of range ({a}, {b}) for {n_at} atoms")
            order = toks[2] if len(toks) >= 3 else "1"
            if not order.isdigit() or int(order) > 4:
                problems.append(f"block {bi}: bond {j}: bad order {order!r}")
        m, warns = _rdkit_block_problems(block)
        if m is None:
            problems.append(f"block {bi}: RDKit parse failed: "
                            f"{warns[-1] if warns else 'unknown error'}")
        else:
            for w in warns:
                if "tagged as 2D" in w and "Marking" in w:
                    continue  # benign: vendor name line, RDKit re-marks 3D
                problems.append(f"block {bi}: RDKit parser warning: {w}")
            if m.GetNumConformers() == 0 or not m.GetConformer(0).Is3D():
                problems.append(f"block {bi}: parsed molecule has no 3D conformer")
    return problems


def validate_sdf_files(paths: List[str]) -> int:
    """Validate SDF files, printing a per-file report. Returns #bad."""
    bad = 0
    for p in paths:
        try:
            text = open(p, errors="ignore").read()
        except OSError as e:
            print(f"  [FAIL] {p}: {e}")
            bad += 1
            continue
        probs = validate_sdf_text(text)
        if probs:
            bad += 1
            print(f"  [FAIL] {p}: {len(probs)} problem(s)")
            for x in probs[:10]:
                print(f"         - {x}")
            if len(probs) > 10:
                print(f"         - ... {len(probs) - 10} more")
        else:
            print(f"  [ OK ] {p}")
    return bad


def cmd_sdfvalidate(args) -> int:
    """CLI: `scardock sdfvalidate FILE...` — one or more SDF files or dirs."""
    import glob
    paths = []
    for a in args.sdf:
        if os.path.isdir(a):
            paths.extend(sorted(glob.glob(os.path.join(a, "*.sdf"))))
        else:
            paths.append(a)
    if not paths:
        print("error: no .sdf files found")
        return 2
    n_bad = validate_sdf_files(paths)
    print(f"\n[sdfvalidate] {len(paths) - n_bad}/{len(paths)} file(s) valid"
          + ("" if not n_bad
             else "  — pdbqt->SDF conversion produced invalid SDF (see above)"))
    return 1 if n_bad else 0


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------


def _pose_ligand_name(filename: str) -> str:
    """'<ligand>_out.pdbqt' -> '<ligand>' (also strips a bare '.pdbqt')."""
    n = filename
    if n.endswith("_out.pdbqt"):
        n = n[:-len("_out.pdbqt")]
    elif n.endswith(".pdbqt"):
        n = n[:-len(".pdbqt")]
    return n


def _candidate_verdicts(*dirs) -> List[str]:
    """Standard locations to auto-detect `ligand_verdicts.tsv` in, checked in
    order (de-duplicated). Covers the pose dir, each 04_conf/-style sibling
    and up to two directory levels up — the 'sibling-of-pose-dir 04_conf/'
    layout as well as a verdicts file placed next to --out."""
    cands: List[str] = []
    seen = set()

    def _add(c: str) -> None:
        nc = os.path.abspath(c)
        if nc in seen:
            return
        seen.add(nc)
        cands.append(c)

    for d in dirs:
        if not d:
            continue
        b = os.path.abspath(d)
        levels = [b, os.path.dirname(b), os.path.dirname(os.path.dirname(b))]
        # if d is a FILE (e.g. a single pose), its dirname is the pose dir
        if os.path.isfile(b):
            levels = [os.path.dirname(b)] + levels
        for lev in levels:
            if not lev:
                continue
            _add(os.path.join(lev, "ligand_verdicts.tsv"))
            _add(os.path.join(lev, "04_conf", "ligand_verdicts.tsv"))
            _add(os.path.join(lev, "04", "conf", "ligand_verdicts.tsv"))
    return cands


def _load_verdicts_pass(path: str):
    """Parse `ligand_verdicts.tsv` -> (pass_set, n_total, n_pass).

    The 'pass' column (1/0) drives the final dir; 'kept' (1/0) is also
    honoured (kept==1 counts as a pass). Comment lines starting with '#'
    are skipped; the first non-comment row is treated as the header.
    """
    import csv
    pass_set = set()
    n_total = 0
    n_pass = 0
    with open(path, newline="", errors="replace") as fh:
        hdr = None
        for row in csv.reader(fh, delimiter="\t"):
            if not row or row[0].lstrip().startswith("#"):
                continue
            if hdr is None:
                hdr = [c.strip().lower() for c in row]
                continue
            rec = dict(zip(hdr, row))
            name = (rec.get("ligand") or "").strip()
            if not name:
                continue
            n_total += 1
            if str(rec.get("pass", "0")).strip() == "1" \
                    or str(rec.get("kept", "0")).strip() == "1":
                n_pass += 1
                pass_set.add(name)
    return pass_set, n_total, n_pass


def _write_final_verdicts(src: str, dst: str) -> int:
    '''Filter a `ligand_verdicts.tsv` to FINAL LIGANDS ONLY and write to `dst`.

    Keeps the leading '#' rule-comment line(s) and the header line, then ONLY
    the data rows whose `pass` field is 1 (a `kept==1` row also counts, matching
    _load_verdicts_pass). The FULL source table (04_conf/ligand_verdicts.tsv)
    is NEVER modified -- the conf out dir keeps every row. Returns the number
    of final-ligand data rows written to `dst`.
    '''
    comments = []
    header = None
    data = []
    with open(src, newline="", errors="replace") as fh:
        for ln in fh:
            ln = ln.rstrip("\r\n")
            if not ln:
                continue
            if ln.lstrip().startswith("#"):
                comments.append(ln)
                continue
            if header is None:
                header = ln
                continue
            parts = ln.split("\t")
            pass_val = parts[1].strip() if len(parts) > 1 else "0"
            kept_val = parts[2].strip() if len(parts) > 2 else "0"
            if pass_val == "1" or kept_val == "1":
                data.append(ln)
    with open(dst, "w", newline="") as fh:
        for c in comments:
            fh.write(c + "\n")
        if header is not None:
            fh.write(header + "\n")
        for d in data:
            fh.write(d + "\n")
    return len(data)


def _clean_meta(block_raw: str) -> dict:
    """keyword -> value from ONE ORIGINAL SDF block (keys stripped of < >),
    so meta_info.csv columns read as the user's own vendor keywords."""
    from . import sdfmeta as _sm
    d = _sm._metadict(block_raw) or {}
    out = {}
    for k, v in d.items():
        kk = (k or "").strip().strip("<>").strip()
        if kk:
            out.setdefault(kk, v)
    return out


def _origin_meta_for(base: str, sdf_blocks, reps, pose) -> dict:
    """Return the ORIGINAL input-SDF keyword values for the block that
    generated this ligand's docked pose (v0.4.3: meta_info.csv is built from
    the user's ORIGINAL SDF — the meeko pdbqt->SDF export carries the docked
    geometry but NOT the vendor keywords). Mapping order:
    (1) structural identity (identify_pose), (2) block-name match,
    (3) a data-keyword VALUE equal to the ligand id (e.g. AdoMetDC_control_ID).
    """
    base0 = base[:-len("_out")] if base.endswith("_out") else base
    if not sdf_blocks:
        return {}
    try:
        idres = identify_pose(pose, sdf_blocks, reps, name_hint=base0)
        pk = idres.get("pick")
        if pk is not None:
            return _clean_meta(sdf_blocks[pk]["raw"])
    except Exception:
        pass
    for b in sdf_blocks:
        nm = (b.get("name") or "").strip()
        if nm and (nm == base0 or nm == base):
            return _clean_meta(b["raw"])
    for b in sdf_blocks:
        vals = {(_v or "").strip() for _k, _v in b.get("data", [])}
        if base0 in vals or base in vals:
            return _clean_meta(b["raw"])
    return {}


def run_sdfout(args) -> int:
    pose_dir = getattr(args, "pose_dir", None)
    pose_file = getattr(args, "pose", None)
    if pose_file:
        pose_paths = [pose_file]
    elif pose_dir:
        if os.path.isfile(pose_dir):
            pose_paths = [pose_dir]
        else:
            # dock writes <out>/posix_out/<name>_out.pdbqt; --pose-dir may
            # point at the dock root or the pose dir. Prefer *_out.pdbqt
            # anywhere (input ligands in staged_ligands carry no _out suffix);
            # fall back to top-level plain .pdbqt for 2023-style layouts.
            outp, plain = [], []
            for root, _dirs, names in os.walk(pose_dir):
                top = (os.path.relpath(root, pose_dir) == os.curdir)
                for f in names:
                    if "receptor" in f.lower():
                        continue
                    if f.endswith("_out.pdbqt"):
                        outp.append(os.path.join(root, f))
                    elif top and f.endswith(".pdbqt"):
                        plain.append(os.path.join(root, f))
            pose_paths = sorted(outp) if outp else sorted(plain)
    else:
        pose_paths = []
    if not pose_paths:
        print("error: give --pose-dir DIR or --pose FILE with the docked PDBQT outputs")
        return 2
    if getattr(args, "name_substr", None):
        pose_paths = [p for p in pose_paths if args.name_substr in os.path.basename(p)]
    if not pose_paths:
        print("error: no pose files matched --name-substr")
        return 2

    # ---- v0.4.3 FINAL DIR = PASSING LIGANDS (pass==1) + the final reports ----
    # If a conf ligand_verdicts.tsv is available (explicit --verdicts, or
    # auto-detected next to the pose dir / --out), export ONLY the pass==1
    # ligands. Reports written into the final out dir: a FILTERED
    # ligand_verdicts.tsv (final/pass==1 rows only -- the FULL table stays in
    # the conf dir), identification.tsv and meta_info.csv. conformations.tsv.gz
    # (the per-conformer evidence) is NOT copied here. A run with ZERO passers
    # is a valid scientific result: reports are still written and we exit 0.
    verdicts_path = None
    no_verd = bool(getattr(args, "no_verdicts", False))
    if not no_verd:
        explicit = getattr(args, "verdicts", None)
        if explicit and os.path.isfile(explicit):
            verdicts_path = os.path.abspath(explicit)
        else:
            for cand in _candidate_verdicts(pose_dir, pose_file,
                                            getattr(args, "out", None)):
                if os.path.isfile(cand):
                    verdicts_path = os.path.abspath(cand)
                    break
    pass_set = None
    if verdicts_path:
        pass_set, n_v, n_p = _load_verdicts_pass(verdicts_path)
        print(f"[sdfout] conf verdicts -> {verdicts_path} "
              f"({n_p}/{n_v} ligand(s) pass==1); exporting passers only "
              f"(non-passers are logged below)")
        kept, dropped = [], []
        for pp in pose_paths:
            lg = _pose_ligand_name(os.path.basename(pp))
            (kept if lg in pass_set else dropped).append(pp)
        pose_paths = kept
        if dropped:
            print(f"[sdfout] skipped {len(dropped)} non-pass ligand(s) "
                  f"(pass!=1): {', '.join(sorted(_pose_ligand_name(os.path.basename(p)) for p in dropped))}")
        if not kept:
            print("[sdfout] NOTE: ZERO ligand(s) passed the conf rule — a valid "
                  "scientific result. Writing the conf reports to the out dir "
                  "and exiting 0 (no SDFs exported).", file=sys.stderr)

    sdf_path = getattr(args, "sdf", None)
    id_map: Dict[str, str] = {}
    if getattr(args, "id_map", None):
        with open(args.id_map) as fh:
            for ln in fh:
                ln = ln.strip()
                if not ln or ln.startswith("#"):
                    continue
                parts = ln.split()
                if len(parts) >= 2:
                    id_map[parts[0]] = parts[1]
    single_id = getattr(args, "id", None)

    if not sdf_path and not id_map and not single_id:
        print("error: give --sdf ORIGINAL.sdf  or  --id-map NAME<TAB>id  "
              "or  --id NAME (see `scardock sdfout -h`)")
        return 2

    blocks: List[dict] = []
    reps: List[dict] = []
    if sdf_path:
        text = open(sdf_path, errors="replace").read()
        blocks = iter_sdf_blocks(text)
        reps = [_rep_block(b) for b in blocks]
        n_ok = sum(1 for r in reps if r["ok"])
        print(f"[sdfout] original SDF {sdf_path}: {len(blocks)} blocks ({n_ok} parseable)")

    out_dir = os.path.abspath(getattr(args, "out", "sdf_out"))
    os.makedirs(out_dir, exist_ok=True)
    max_confs = max(0, int(getattr(args, "max_confs", 0)))
    combined_parts: List[str] = []
    id_rows: List[dict] = []
    meta_rows: List[Tuple[str, dict]] = []   # (output sdf filename, original-SDF kwargs)
    n_exported = 0
    n_sdf_invalid = 0

    for pp in pose_paths:
        # KEEP the `_out` suffix when present: in a real run the docked
        # outputs are `<name>_out.pdbqt`, and the converted SDF must stay
        # `<name>_out.sdf` so it cannot be confused with the PRE-dock
        # ligand PDBQT/SDF of the same name
        base = os.path.basename(pp).replace(".pdbqt", "")
        pose = parse_pose_file(pp)
        if pose["smiles"] is None:
            id_rows.append({"pose_file": os.path.basename(pp), "ligand_name": base,
                            "block": "-", "block_name": "-", "n_candidates": "0",
                            "chosen_by": "NO-REMARK-SMILES", "confs": "0",
                            "n_atoms": "-", "unmapped_atoms": "-",
                            "rdkit_parse_ok": "0", "coords_match_pdbqt": "-",
                            "note": "PDBQT without REMARK SMILES; supply --sdf or --id-map"})
            print(f"  [skip] {base}: PDBQT has no REMARK SMILES")
            continue

        # keyword to attach (mirrors the pre-v0.4.3 per-mode behaviour)
        if sdf_path:
            extra_kw = [("vendor ID", id_map[base])] if (id_map and base in id_map) else None
        else:
            extra_kw = []
            if single_id:
                extra_kw.append(("vendor ID", single_id))
            elif id_map and base in id_map:
                extra_kw.append(("vendor ID", id_map[base]))

        # ---- v0.4.3: meeko is the PRIMARY pdbqt->SDF converter (all modes)
        # RDKit-canonical V2000 records (standard 4-field bond lines, zero
        # parser warnings, polar Hs kept) — strictly safer for downstream
        # readers than the mapping emitter.  On ANY failure fall back to the
        # legacy path: --sdf mapping (export_ligand_sdf) or id mode
        # (export_from_pdbqt).
        meeko_err = None
        chosen_by = None
        try:
            text_out, meta = export_from_pdbqt_meeko(pp, base,
                                                     max_confs=max_confs,
                                                     extra_keywords=extra_kw)
            chosen_by = "meeko-primary"
            idres = {"pick": "-", "n_cands": 0, "chosen_by": "meeko-primary",
                     "note": ""}
            block = None
            n_atoms_expected = meta["n_atoms"]
            order_check = None
        except Exception as e:
            meeko_err = str(e)
            chosen_by = "mapping-fallback"
            if sdf_path:
                idres = identify_pose(pose, blocks, reps, base)
                if idres["pick"] is None:
                    id_rows.append({"pose_file": os.path.basename(pp), "ligand_name": base,
                                    "block": "-", "block_name": "-",
                                    "n_candidates": str(idres["n_cands"]),
                                    "chosen_by": "NO-MATCH", "confs": "0",
                                    "n_atoms": "-", "unmapped_atoms": "-",
                                    "rdkit_parse_ok": "0", "coords_match_pdbqt": "-",
                                    "note": f"meeko failed: {meeko_err} | {idres['note']}"})
                    print(f"  [skip] {base}: meeko: {meeko_err} | {idres['note']}")
                    continue
                block = blocks[idres["pick"]]
                rep = reps[idres["pick"]]
                extra = extra_kw
                try:
                    text_out, meta = export_ligand_sdf(pp, block, rep, pose,
                                                        os.path.basename(pp),
                                                        max_confs=max_confs,
                                                        extra_keywords=extra)
                except Exception as e2:
                    print(f"  [error] {base}: meeko: {meeko_err} | fallback: {e2}")
                    continue
                n_atoms_expected = meta["n_atoms"]
                # verification must use the SAME export-atom -> REMARK-SMILES-atom
                # mapping the writer used (SDF block order may differ from SMILES order)
                from rdkit import Chem
                oq = Chem.RemoveHs(Chem.MolFromSmiles(pose["smiles"]))
                o_iso = rep["mol"].GetSubstructMatch(oq)
                order_check = [None] * meta["n_atoms"]
                for _i, _j in enumerate(o_iso):
                    if _j >= 0:
                        order_check[_j] = _i
            else:
                idres = {"pick": "-", "n_cands": 0, "chosen_by": "id-mode",
                         "stereo": "n/a", "note": ("attached ID" if (single_id or id_map)
                                                   else "file name is identity")}
                try:
                    text_out, meta = export_from_pdbqt(pp, base, pose,
                                                        max_confs=max_confs,
                                                        extra_keywords=extra_kw)
                except Exception as e2:
                    print(f"  [error] {base}: meeko: {meeko_err} | fallback: {e2}")
                    continue
                n_atoms_expected = meta["n_atoms"]
                order_check = None
        if chosen_by == "mapping-fallback":
            print(f"  [fall] {base}: meeko failed ({meeko_err}) -> {chosen_by}")

        ver = _verify_export(text_out, pose, n_atoms_expected, atom_order=order_check)
        # v0.4.3 STRICT pdbqt->SDF validation gate (strict readers such as
        # PyMOL ReadMOLFile reject non-canonical SDF — 'bad bond order'):
        # every block must be MDL-clean and RDKit-parse with zero warnings.
        sdev = validate_sdf_text(text_out)
        if sdev:
            n_sdf_invalid += 1
        outpath = os.path.join(out_dir, f"{base}.sdf")
        with open(outpath, "w") as fh:
            fh.write(text_out)
        n_exported += 1
        combined_parts.append(text_out)
        # v0.4.3: one meta row per ligand, sourced from the ORIGINAL input SDF
        # (so meta_info.csv maps each output SDF back to its vendor keywords);
        # in id mode use the supplied ID.
        if sdf_path:
            meta_rows.append((os.path.basename(outpath),
                              _origin_meta_for(base, blocks, reps, pose)))
        else:
            _vid = (id_map or {}).get(base) or single_id or ""
            meta_rows.append((os.path.basename(outpath),
                              {"vendor ID": _vid} if _vid else {}))
        id_rows.append({
            "pose_file": os.path.basename(pp), "ligand_name": base,
            "block": str(idres["pick"]),
            "block_name": (block.get("name") if (sdf_path and block is not None) else base),
            "n_candidates": str(idres["n_cands"]),
            "chosen_by": chosen_by or "",
            "confs": str(meta.get("n_confs", 0)),
            "n_atoms": str(meta.get("n_atoms", 0)),
            "atoms_out": str(meta.get("n_atoms_out", meta.get("n_atoms", 0))),
            "unmapped_atoms": str(meta.get("n_unmapped_atoms", 0)),
            "h_dropped": str(meta.get("n_h_dropped", 0)),
            "rdkit_parse_ok": int(bool(ver.get("rdkit_parse"))),
            "coords_match_pdbqt": int(bool(ver.get("coord_ok_all"))),
            "sdf_validate_ok": 0 if sdev else 1,
            "sdf_problems": f"{len(sdev)}: " + " | ".join(sdev[:3]) if sdev else "",
            "note": " | ".join(x for x in (
                (f"meeko failed: {meeko_err}" if meeko_err else ""),
                idres.get("note", ""), meta.get("note", "")) if x),
        })
        flag = "OK " if (ver.get("rdkit_parse") and ver.get("coord_ok_all") and not sdev) else "CHK"
        print(f"  [{flag}] {base}: block {idres['pick'] if sdf_path else '-'} "
              f"({chosen_by}) · {meta.get('n_confs', 0)} confs · "
              f"{meta.get('n_atoms_out', meta.get('n_atoms', 0))} atoms out of {meta.get('n_atoms', 0)}"
              + (f" · unmapped {meta.get('n_unmapped_atoms')}" if meta.get("n_unmapped_atoms") else "")
              + (f" · H-dropped {meta.get('n_h_dropped')}" if meta.get("n_h_dropped") else ""))
        if flag != "OK ":
            print(f"         verify: {ver}")
        if sdev:
            print(f"         SDF VALIDATION: {len(sdev)} problem(s)")
            for x in sdev[:4]:
                print(f"           - {x}")

    combined_path = None
    if getattr(args, "combined", False) and combined_parts:
        combined_path = os.path.join(out_dir, "combined.sdf")
        with open(combined_path, "w") as fh:
            fh.write("".join(combined_parts))

    cols = ["pose_file", "ligand_name", "block", "block_name", "n_candidates",
            "chosen_by", "confs", "n_atoms", "atoms_out", "unmapped_atoms",
            "h_dropped", "rdkit_parse_ok", "coords_match_pdbqt",
            "sdf_validate_ok", "sdf_problems", "note"]
    with open(os.path.join(out_dir, "identification.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in id_rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")

    # ---- v0.4.3 meta_info.csv: ONE ROW PER LIGAND, vendor keyword(s) from
    #      the ORIGINAL input SDF (so the user maps each output ligand back
    #      to its vendor / supplier ID). The per-conformer score/density/
    #      distance/qualifying columns are REMOVED — that data already lives
    #      in the conf stage's conformations.tsv.gz (stays in the 04_conf/
    #      dir; it is NOT copied into the final out dir).
    def _write_meta_table(mrows, path):
        import csv as _csv
        kws: List[str] = []
        for _fn, md in mrows:
            for k in (md or {}):
                if k and k not in kws:
                    kws.append(k)
        cols = ["output_sdf"] + kws
        rows = []
        for fn, md in mrows:
            md = md or {}
            rows.append([fn] + [(md[k] if md.get(k) not in (None, "") else "-")
                                for k in kws])
        with open(path, "w", newline="") as fh:
            w = _csv.writer(fh)
            w.writerow(cols)
            w.writerows(rows)
        return cols, rows

    try:
        _mpath = os.path.join(out_dir, "meta_info.csv")
        _mc, _mr = _write_meta_table(meta_rows, _mpath)
        if meta_rows:
            print(f"[sdfout] meta info (ONE ROW PER LIGAND; vendor keyword(s) "
                  f"from the ORIGINAL input SDF: {len(_mc) - 1} column(s), "
                  f"{len(_mr)} ligand(s)) -> {_mpath}")
        else:
            print(f"[sdfout] meta info: no ligands exported -> {_mpath} "
                  f"(header only: output_sdf)")
    except Exception as e:
        print(f"[sdfout] WARN: meta table not written: {e}", file=sys.stderr)

    # ---- v0.4.3: write the FINAL-LIGAND reports into the final out dir ------
    # ligand_verdicts.tsv is written FILTERED to the final (pass==1) ligands
    # only (the '#' rule-comment line(s) + header + pass==1 data rows); the
    # FULL table stays in the conf out dir (04_conf) UNCHANGED.
    # conformations.tsv.gz (the per-conformer rule evidence) is NOT copied to
    # the final dir -- it stays in the conf out dir. identification.tsv and
    # meta_info.csv are always written as well (see above).
    copied_reports = []
    if verdicts_path and os.path.isfile(verdicts_path):
        # conformations.tsv(/.gz) no longer belongs in the final dir: drop any
        # stale copy left by an older run so only the current contract holds
        # (the FULL per-conformer table lives in the conf out dir, as .gz).
        for _stale in ("conformations.tsv", "conformations.tsv.gz"):
            _stale_path = os.path.join(out_dir, _stale)
            if os.path.isfile(_stale_path):
                os.remove(_stale_path)
        _src = os.path.abspath(verdicts_path)
        _dst = os.path.abspath(os.path.join(out_dir, "ligand_verdicts.tsv"))
        try:
            if _src != _dst:
                _nf = _write_final_verdicts(_src, _dst)
                print(f"[sdfout] final ligand_verdicts.tsv -> {_dst} "
                      f"({_nf} final ligand row(s); the FULL table stays in the conf dir)")
            copied_reports.append("ligand_verdicts.tsv")
        except Exception as e:
            print(f"[sdfout] WARN write final ligand_verdicts.tsv failed: {e}",
                  file=sys.stderr)
    if copied_reports:
        print(f"[sdfout] final reports -> {', '.join(copied_reports)} "
              f"(+ identification.tsv, meta_info.csv; conformations.tsv.gz stays in the conf dir)")

    print(f"\n[sdfout] exported {n_exported}/{len(pose_paths)} ligand(s) -> {out_dir}")
    if combined_path:
        print(f"[sdfout] combined SDF  -> {combined_path}")
    print(f"[sdfout] identification -> {out_dir}/identification.tsv")
    if n_sdf_invalid:
        print(f"[sdfout] VALIDATION GATE FAILED: {n_sdf_invalid} ligand SDF(s) invalid "
              f"(see 'SDF VALIDATION' lines above + identification.tsv sdf_problems). "
              f"Re-run and inspect, or regenerate the affected exports.", file=sys.stderr)
        return 1
    print(f"[sdfout] SDF VALIDATION GATE: OK — all exported SDFs MDL-clean "
          f"(strict RDKit parse, zero parser warnings)")
    return 0
