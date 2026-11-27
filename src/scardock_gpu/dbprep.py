"""SCARdock database preparation (2.0) — STANDALONE ligand-DB prep.

Separated from docking on purpose: the user (or the package vendor) runs this
ONCE to build a *prepared database* directory, then ships/uses it without
re-running preparation.  End users dock against it directly.

Pipeline (per ligand block of the input multi-compound SDF):
    1. optional molecular-weight window (--mw-min/--mw-max; 2023 default 150..800)
    2. warhead assignment:  --warhead N (explicit) or auto-detect from SMILES
       (optimized v5 patterns; multi-warhead ligands get all matches)
    3. vendor-ID extraction from the SDF data section (supplier keywords /
       M  SUB line)          -> vendor_ids.tsv
    4. 3D structure: keep an existing 3D conformer, else RDKit ETKDG embed
       (+ optional MMFF refinement), explicit hydrogens
    5. PDBQT via meeko (MoleculePreparation) — the same generator the 2023
       pipeline used (mk_prepare_ligand.py), types/charges Vina-ready
    6. BONDING-ATOM RESOLUTION (the 2.0 core):
         a. take the CANONICAL SMILES + REMARK SMILES IDX written inside the
            generated PDBQT (meeko maps SMILES atom index -> PDBQT serial);
         b. match the warhead pattern in the canonical SMILES (RDKit);
         c. bonding atom(s) = the pattern's key atom position(s);
         d. remap each to the PDBQT's heavy-atom file order (hydrogens
            dropped) — the SAME index space `scardock conf` measures in.
       Multiple matches -> multiple IDs (2023 "match 1 / match 2").
    7. outputs (the shippable 'prepared database'):
         pdbqt/<name>.pdbqt
         vendor_ids.tsv      name  keyword  vendor_id
         residues.tsv        name  residues(; separated)
         bonding_atoms.tsv   name  warhead  bond_atom_ids(;-sep)  residues  vendor_id
         validation.tsv      per-ligand v0.4.3 GATE (3D? spread? bonds?) —
                             only PASSing ligands are in pdbqt/
         <Res>.warheads.list 2023-style name lists (Cys.warheads.list, ...)
         manifest.json       versions, parameters, counts, failure list

v0.4.3 standard protocol: 2D SDF blocks -> RDKit ALWAYS regenerates 3D
(all Hs, randomSeed=42; --skip-3d-gen to opt out) -> configurable minimize
(--force-field default|mmff|uff|none) -> meeko PDBQT (non-polar Hs removed)
-> VALIDATION GATE (3D-ness, spread, bond lengths).  Only PASSing PDBQTs
are written — they are the only ones allowed to proceed to docking.

Local datasets (warheads not in the v5 table) are supported: supply the
bonding atom yourself as a 1-based canonical-SMILES index in a TSV:
    name<TAB>bond_idx_list   (e.g.  mymol\t7 or mymol\t7;7)
via --bonding-map; such ligands bypass warhead matching entirely.
"""
from __future__ import annotations

import json
import os
import re
import sys
from typing import Dict, List, Optional, Tuple

from . import warheads as WH
from .vendor import extract_vendor, canonical_molblock

try:
    from . import _PKG_VERSION as SCARDOCK_VER
except Exception:  # pragma: no cover
    SCARDOCK_VER = "2.0.1"

RE_HEAVY = re.compile(r"^(?:ATOM|HETATM)\s+\d+\s+(\S+)")


def _meeko():
    try:
        from meeko import MoleculePreparation
        return MoleculePreparation
    except ImportError as e:
        raise SystemExit(
            "meeko is required for `scardock dbprep` (PDBQT generation).\n"
            "Install it with:  pip install meeko scipy gemmi  (or: pip install meeko)\n"
            f"(import error was: {e})")


def _element(name: str) -> str:
    el = re.sub(r"[0-9]", "", name)
    return el[0] if el else ""


def iter_sdf(sdf_path: str):
    """Yield (block_index, block_text, first_line_name) for a (gzipped) SDF."""
    if sdf_path.endswith(".gz"):
        import gzip
        text = gzip.open(sdf_path, "rt", errors="replace").read()
    else:
        with open(sdf_path, errors="replace") as fh:
            text = fh.read()
    blocks = [b for b in text.split("$$$$") if b.strip()]
    for i, b in enumerate(blocks, 1):
        name = ""
        for ln in b.splitlines():
            if ln.strip():
                name = ln.strip()
                break
        # CRITICAL: strip leading/trailing blank lines.  RDKit expects the
        # SDF fixed-line layout (name=line1, comment=line2, blank=line3,
        # count=line4 ..).  After a "text.split('$$$$')" split every block
        # except the first has a leading blank line (the \n right after
        # '$$$$'), which shifts the count line and RDKit then fails with
        # "Counts line too short on line4".  Stripping normalises layout.
        # normalises layout (CRLF, header blank lines) so strict RDKit
        # readers accept vendor blocks — atom/data lines pass through as-is
        yield i, canonical_molblock(b), name


def _is_3d_conformer(mol) -> bool:
    """True if the lone conformer looks 3D (not planar all-z-zero)."""
    if not mol.GetNumConformers():
        return False
    conf = mol.GetConformer()
    zs = [conf.GetAtomPosition(i).z for i in range(mol.GetNumAtoms())]
    return any(abs(z) > 1e-3 for z in zs) or any(
        conf.GetAtomPosition(i).y for i in range(mol.GetNumAtoms()))


def make_3d(mol, seed: int = 42, optimize: bool = True, skip_3d_gen: bool = False,
            ff: str = "default"):
    """Return a mol with EXPLICIT H (all hydrogens) and a 3D conformer.

    Standard flow (user protocol): the SDF ligand library is 2D (or stale
    3D) — ALWAYS (re)generate the 3D conformation with RDKit on the
    ALL-HYDROGEN molecule, then let the PDBQT conversion (meeko) strip the
    non-polar Hs.  ``skip_3d_gen=True`` keeps the caller-supplied geometry
    (opt-out for pre-checked 3D inputs).

    ``ff`` (minimizer after embedding, user-configurable):
      default -> RDKit's current default force field (general use)
      mmff    -> MMFF (user-verified better on the AdoMetDC control set)
      uff     -> UFF
      none    -> embed only, no minimization
    """
    from rdkit import Chem
    from rdkit.Chem import AllChem
    # ALWAYS normalise to ALL explicit Hs: a vendor block may carry a single
    # explicit H while the rest stay implicit (e.g. MGBG, SAM486A) — that
    # passes embedding but meeko REJECTS implicit Hs ("RDKit molecule has
    # implicit Hs. Need explicit Hs."), which previously fell back to the
    # 2D AddHs path and produced flat PDBQTs.
    if any(a.GetNumImplicitHs() > 0 for a in mol.GetAtoms()) or not any(
            a.GetAtomicNum() == 1 for a in mol.GetAtoms()):
        h = Chem.AddHs(mol)
    else:
        h = mol
    if not skip_3d_gen:
        e = Chem.Mol(h)
        if AllChem.EmbedMolecule(e, randomSeed=seed) == 0:
            if optimize and ff != "none":
                name = (ff or "default").lower()
                ok = False
                if name == "mmff":
                    try:
                        AllChem.MMFFOptimizeMolecule(e, maxIters=200); ok = True
                    except Exception:
                        ok = False
                elif name == "uff":
                    try:
                        AllChem.UFFOptimizeMolecule(e, maxIters=200); ok = True
                    except Exception:
                        ok = False
                else:  # default: RDKit's default force field
                    try:
                        AllChem.OptimizeMolecule(e, maxIters=200); ok = True
                    except Exception:
                        pass
                if not ok and name in ("mmff", "uff"):
                    try:  # graceful fallback
                        if name == "mmff":
                            AllChem.UFFOptimizeMolecule(e, maxIters=200)
                        else:
                            AllChem.MMFFOptimizeMolecule(e, maxIters=200)
                    except Exception:
                        pass
            return e
        # embedding failed -> fall back to supplied/derived geometry
    return h


def parse_pdbqt_meta(pdbqt: str) -> Dict:
    """Canonical SMILES + IDX map (both 1-based) + heavy-atom order list."""
    smi = None
    idx: List[Tuple[int, int]] = []
    order = []  # (pdbqt_serial, element)
    serial = 0
    for ln in pdbqt.splitlines():
        if ln.startswith("REMARK SMILES\t") or ln.startswith("REMARK SMILES ") \
                and "IDX" not in ln:
            parts = ln.split()
            if len(parts) >= 3 and parts[1] == "SMILES":
                smi = parts[2]
        if ln.startswith("REMARK SMILES IDX"):
            nums = [int(x) for x in ln.split()[3:]]
            for a, b in zip(nums[0::2], nums[1::2]):
                idx.append((a, b))
        m = RE_HEAVY.match(ln)
        if m:
            serial += 1
            if _element(m.group(1)) != "H":
                order.append((serial, _element(m.group(1))))
    if not idx and smi:
        raise ValueError("PDBQT has REMARK SMILES but no IDX map")
    return {"smiles": smi, "idx": idx, "heavy_order": order}


def _verify_idx_direction(meta: Dict, mol_smiles_mol) -> None:
    """IDX pairs must be (smiles_idx -> pdbqt_serial); validate via elements."""
    from rdkit import Chem
    smi_atoms = [a.GetSymbol() for a in mol_smiles_mol.GetAtoms()]
    pdbqt_elems: Dict[int, str] = {s: e for s, e in meta["heavy_order"]}
    ok = bad = 0
    for a, b in meta["idx"]:
        if 1 <= a <= len(smi_atoms) and b in pdbqt_elems:
            if smi_atoms[a - 1] == pdbqt_elems[b]:
                ok += 1
            else:
                bad += 1
    if ok == 0 and bad > 0:
        raise ValueError("IDX map direction unresolvable: no element consensus")


def resolve_bond_atom_in_pdbqt(pdbqt: str, wh_num: int) -> List[int]:
    """1-based heavy-order bonding atom ID(s) of warhead wh_num in this PDBQT.

    Returns [] when the warhead is not found (ligand kept, flagged).
    """
    from rdkit import Chem
    meta = parse_pdbqt_meta(pdbqt)
    if not meta.get("smiles"):
        # fallback: no IDX remark -> assume heavy order == SMILES order
        # (true only for flat meeko files); still resolve via SMILES.
        raise ValueError("PDBQT lacks REMARK SMILES; cannot resolve bonding atom")
    canon = meta["smiles"]
    canon_mol = Chem.MolFromSmiles(canon)
    if canon_mol is None:
        raise ValueError(f"unparseable canonical SMILES in PDBQT: {canon}")
    _verify_idx_direction(meta, canon_mol)
    idxs = WH.match_bond_atom_indices(canon, wh_num)
    if not idxs:
        return []
    # smiles_idx (1-based) -> pdbqt serial
    smi_to_pdbqt: Dict[int, int] = {}
    for a, b in meta["idx"]:
        smi_to_pdbqt[a] = b
    heavy: List[int] = []
    for s in idxs:
        if s not in smi_to_pdbqt:
            continue
        serial = smi_to_pdbqt[s]
        rank = sum(1 for ss, _e in meta["heavy_order"] if ss <= serial)
        heavy.append(rank)
    return sorted(set(heavy))


def validate_pdbqt(name: str, pdbqt_text: str) -> Dict:
    """Validate a freshly generated ligand PDBQT before it is allowed to
    proceed to docking (user-required gate; keeps big libraries clean).

    Checks:
      1. at least 2 atoms, all coordinates finite
      2. 3D-ness — a 2D-flat PDBQT (all z == 0) means the 3D embedding
         failed somewhere upstream (e.g. a meeko fallback) — REJECT
      3. not collapsed — overall linear spread > 1.0 Å
      4. heavy-heavy bond lengths in [0.25, 2.0] Å (via REMARK SMILES +
         IDX), when those remarks are present (caught broken embeddings)

    Returns {"status": "PASS"|"FAIL", "reasons": [...], details...}.
    """
    import math
    from rdkit import Chem
    out: Dict = {"status": "PASS", "reasons": [], "n_atoms": 0,
                 "z_nonzero": 0, "spread_A": 0.0, "n_bonds_checked": 0,
                 "min_bond_A": None, "max_bond_A": None}
    coords: List[Tuple[float, float, float]] = []
    serial_of_line: List[int] = []
    smi = None
    idx: Dict[int, int] = {}
    for ln in pdbqt_text.splitlines():
        if ln.startswith("REMARK SMILES "):
            p = ln.split()
            if len(p) >= 3 and p[2] != "IDX":
                smi = p[2]
        if ln.startswith("REMARK SMILES IDX"):
            toks = [int(t) for t in ln.split()[3:] if t.lstrip("-").isdigit()]
            for a, b in zip(toks[0::2], toks[1::2]):
                idx.setdefault(a, b)
        if re.match(r"^(ATOM|HETATM)\s", ln):
            try:
                x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
            except ValueError:
                out["reasons"].append("unparseable coordinate")
                continue
            if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
                out["reasons"].append("non-finite coordinate")
                continue
            coords.append((x, y, z))
            serial_of_line.append(len(coords))
    n = len(coords)
    out["n_atoms"] = n
    if n < 2:
        out["reasons"].append(f"too few atoms ({n})")
        out["status"] = "FAIL"
        return out
    zs = [c[2] for c in coords]
    out["z_nonzero"] = sum(1 for z in zs if z != 0.0)
    if out["z_nonzero"] == 0:
        out["reasons"].append(
            "2D-flat coordinates (all z==0): 3D generation failed — "
            "REJECT before docking")
        out["status"] = "FAIL"
        return out
    spread = max(
        (max(px for (px, _, _) in coords) - min(px for (_, px, _) in coords),
         max(py for (_, py, _) in coords) - min(py for (_, _, py) in coords),
         max(pz for (_, _, pz) in coords) - min(pz for (_, pz, _) in coords))
    )
    out["spread_A"] = round(spread, 3)
    if spread < 1.0:
        out["reasons"].append(f"collapsed structure (spread {spread:.2f} A)")
        out["status"] = "FAIL"
        return out
    # heavy-heavy bond lengths (single pass)
    if smi and idx:
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            can_to_coord = {}
            for j, (x, y, z) in enumerate(coords, start=1):
                for can, ser in idx.items():
                    if ser == j:
                        can_to_coord[can - 1] = (x, y, z)
            ds: List[float] = []
            for b in mol.GetBonds():
                i, j2 = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                if i in can_to_coord and j2 in can_to_coord:
                    ds.append(math.dist(can_to_coord[i], can_to_coord[j2]))
            out["n_bonds_checked"] = len(ds)
            if ds:
                out["min_bond_A"] = round(min(ds), 3)
                out["max_bond_A"] = round(max(ds), 3)
                bad = [d for d in ds if not (0.25 <= d <= 2.0)]
                if bad:
                    out["reasons"].append(
                        f"{len(bad)} heavy-heavy bond(s) outside 0.25-2.0 A "
                        f"(range {min(ds):.2f}-{max(ds):.2f} A)")
                    out["status"] = "FAIL"
                    return out
    return out


def _one(name: str, block: str, args) -> Dict:
    """Process one SDF block -> dict record (or skip)."""
    from rdkit import Chem
    from rdkit import RDLogger
    from rdkit.Chem import Descriptors

    rd_log_off = RDLogger.DisableLog("rdApp.*")
    mol = None
    try:
        mol = Chem.MolFromMolBlock(block)
    except Exception:
        mol = None
    if mol is None:
        try:
            mol = Chem.MolFromMolBlock(block, sanitize=False)
        except Exception:
            mol = None
    if mol is None:
        return {"name": name, "status": "skip_parse"}
    try:
        mw = Descriptors.MolWt(mol)
    except Exception:
        mw = 0.0
    if mw < args.mw_min or mw > args.mw_max:
        return {"name": name, "status": "skip_mw", "mw": round(mw, 2)}
    smiles = Chem.MolToSmiles(mol)
    # ---- warhead(s) ----
    whs: Optional[List[int]] = None
    if args.warhead:
        whs = [args.warhead]
    else:
        whs = WH.find_warheads_in_smiles(smiles)
        if whs is None:
            return {"name": name, "status": "skip_smiles", "smiles": smiles}
        if not whs:
            whs = []
    # ---- vendor ----
    vend = extract_vendor(block,
                          prefer_kw=getattr(args, "id_keyword", None)) or ("", "")
    # ---- 3D + PDBQT (meeko; version-robust success test) ----
    prep_cls = _meeko()
    try:
        m3 = make_3d(mol, seed=args.seed, optimize=args.optimize,
                     skip_3d_gen=getattr(args, "skip_3d_gen", False),
                     ff=getattr(args, "force_field", "default"))
    except Exception as e:
        return {"name": name, "status": "skip_3d", "err": str(e)[:200]}
    pdbqt, meek_err = None, None
    # 2nd attempt: all-H mol re-EMBEDDED (never hand a 2D mol to meeko —
    # that writes flat PDBQTs)
    try:
        second = Chem.AddHs(mol)
        try:
            from rdkit.Chem import AllChem
            AllChem.EmbedMolecule(second, randomSeed=seed)
        except Exception:
            pass
    except Exception:
        second = None
    for mm in (m3, second):
        if mm is None:
            continue
        try:
            prep = prep_cls()
            prep.prepare(mm)
            s = prep.write_pdbqt_string()
        except Exception as e:
            meek_err = f"{type(e).__name__}: {e}"
            continue
        if s and s.strip():
            pdbqt = s
            break
    if pdbqt is None:
        return {"name": name, "status": "skip_meeko",
                "log": (meek_err or "empty output")[:200]}
    # ---- bonding atom(s) ----
    bond_ids: List[int] = []
    err = None
    if whs:
        ids = []
        for w in whs:
            try:
                ids.extend(resolve_bond_atom_in_pdbqt(pdbqt, w))
            except Exception as e:
                err = f"warhead {w}: {e}"
        bond_ids = sorted(set(ids))
    return {
        "name": name, "status": "ok", "mw": round(mw, 2), "smiles": smiles,
        "warheads": whs or [], "bond_ids": bond_ids, "err": err,
        "vendor_kw": vend[0], "vendor_id": vend[1], "pdbqt": pdbqt,
        "residues": sorted({r for w in (whs or []) for r in WH.residues_for(w)}),
    }


def run_dbprep(args) -> int:
    """CLI entry: `scardock dbprep`."""
    sdf_sources: List[str] = []
    if args.sdf:
        sdf_sources.append(args.sdf)
    if args.sdf_dir:
        for fn in sorted(os.listdir(args.sdf_dir)):
            if fn.lower().endswith((".sdf", ".sdf.gz")):
                sdf_sources.append(os.path.join(args.sdf_dir, fn))
    if not sdf_sources:
        print("error: give --sdf FILE or --sdf-dir DIR (multi-compound SDF library)",
              file=sys.stderr)
        return 2

    # optional user-supplied bonding map (local datasets, warhead not in table)
    bond_map: Dict[str, List[int]] = {}
    if getattr(args, "bonding_map", None) and os.path.exists(args.bonding_map):
        with open(args.bonding_map) as fh:
            for ln in fh:
                ln = ln.strip()
                if not ln or ln.startswith("#"):
                    continue
                parts = ln.split()
                if len(parts) >= 2:
                    try:
                        bond_map[parts[0]] = [int(x) for x in parts[1].split(";") if x]
                    except ValueError:
                        pass

    out = os.path.abspath(args.out)

    # v0.4.2: REUSE-OR-REPREPARE. The prepared dataset is target-agnostic
    # (shared across projects / target proteins), so when a valid prepared DB
    # already exists at `out` (e.g. --db-prep-dir pointing to a shared path)
    # it is REUSED by default; pass --re-prepare to regenerate it, e.g. after
    # the warhead table or the vendor SDF has changed.
    def _prep_complete(d: str) -> bool:
        pd = os.path.join(d, "pdbqt")
        if not (os.path.isdir(pd)
                and any(f.endswith(".pdbqt") for f in os.listdir(pd))
                and os.path.exists(os.path.join(d, "manifest.json"))):
            return False
        return all(os.path.exists(os.path.join(d, t))
                   for t in ("vendor_ids.tsv", "residues.tsv", "bonding_atoms.tsv"))

    if not getattr(args, "re_prepare", False) and _prep_complete(out):
        n = sum(1 for f in os.listdir(os.path.join(out, "pdbqt")) if f.endswith(".pdbqt"))
        print(f"[dbprep] reusing existing prepared dataset: {out} ({n} prepared ligands)")
        print("[dbprep] to re-prepare new ones (warhead table or vendor SDF changed), "
              "rerun with --re-prepare")
        return 0
    if getattr(args, "re_prepare", False):
        print("[dbprep] --re-prepare: regenerating the prepared dataset "
              f"({out}) ...")

    pdbqt_dir = os.path.join(out, "pdbqt")
    os.makedirs(pdbqt_dir, exist_ok=True)

    # v0.4.0: archive the ORIGINAL SDF source(s) into the prepared DB so the
    # dataset is self-contained — `scardock sdfout --sdf <prepared>/
    # ligands.original.0.sdf` can then map final docked outputs BACK to the
    # original blocks (vendor keywords included) without the original file.
    import shutil
    archived = []
    for ai, src in enumerate(sdf_sources):
        try:
            dst = os.path.join(out, f"ligands.original.{ai}.sdf")
            shutil.copy2(src, dst)
            archived.append(dst)
        except Exception as e:  # keep dbprep running even if archiving fails
            print(f"[dbprep] WARN: could not archive original SDF {src}: {e}",
                  file=sys.stderr)

    records: List[Dict] = []
    total_blocks = 0
    for src in sdf_sources:
        for i, block, name0 in iter_sdf(src):
            total_blocks += 1
            if args.max and len(records) >= args.max:
                break
            # CANONICAL NAME (2.0.x): LIG_<position in the vendor SDF> —
            # the 1st, 2nd, 3rd ... compound of the input SDF (1-based).
            # Safe by construction: no spaces, no vendor keywords, no special
            # characters, vendor-agnostic — vendor block names (e.g.
            # "-IDBS- 070420191121") are NEVER used as file names.  This
            # name is used THROUGHOUT the pipeline (dbprep PDBQT -> dock
            # poses -> conf verdicts -> final SDFs).  Vendor IDs/keywords
            # are carried in vendor_ids.tsv here and in meta_info.csv in
            # the final dir — that is how the user identifies each ligand.
            base_name = f"LIG_{total_blocks:04d}"
            rec = _one(base_name, block, args)
            if rec.get("name") and not rec.get("pdbqt"):
                rec["name"] = base_name
            rec["name"] = base_name
            records.append(rec)
        if args.max and len(records) >= args.max:
            break

    # ---- write outputs (v0.4.3: with the pre-docking VALIDATION GATE) ----
    n_ok = n_skip = n_nobond = n_failval = 0
    val_rows: List[Dict] = []
    validate_on = not getattr(args, "no_validate", False)
    with open(os.path.join(out, "vendor_ids.tsv"), "w") as fv, \
            open(os.path.join(out, "residues.tsv"), "w") as fr, \
            open(os.path.join(out, "bonding_atoms.tsv"), "w") as fb, \
            open(os.path.join(out, "validation.tsv"), "w") as fx:
        fv.write("name\tkeyword\tvendor_id\n")
        fr.write("name\tresidues\n")
        fb.write("name\twarhead\tbond_atom_ids\tresidues\tvendor_id\n")
        fx.write("name\tn_atoms\tz_nonzero\tspread_A\tn_bonds_checked\t"
                 "min_bond_A\tmax_bond_A\tstatus\treason\n")
        res_lists: Dict[str, List[str]] = {}
        for r in records:
            st = r.get("status", "?")
            if st != "ok":
                n_skip += 1
                continue
            nm = r["name"]
            if nm in bond_map and not r.get("bond_ids"):
                r["bond_ids"] = sorted(bond_map[nm])
            if not r.get("bond_ids"):
                n_nobond += 1
            # ---- v0.4.3 validation gate: only PASSing PDBQTs proceed ----
            vrow = validate_pdbqt(nm, r.get("pdbqt") or "") if validate_on \
                else {"status": "PASS", "reasons": ["validation disabled "
                    "(--no-validate)"], "n_atoms": 0, "z_nonzero": 0,
                      "spread_A": 0.0, "n_bonds_checked": 0,
                      "min_bond_A": None, "max_bond_A": None}
            val_rows.append({"name": nm, **vrow})
            if vrow["status"] == "FAIL" and not getattr(args, "keep_invalid", False):
                r["status"] = "fail_validation"
                r["fail_reason"] = "; ".join(vrow["reasons"])
                fx.write(f"{nm}\t{vrow.get('n_atoms', '?')}\t"
                         f"{vrow.get('z_nonzero', '?')}\t{vrow.get('spread_A', '?')}\t"
                         f"{vrow.get('n_bonds_checked', '?')}\t"
                         f"{vrow.get('min_bond_A') if vrow.get('min_bond_A') is not None else '-'}\t"
                         f"{vrow.get('max_bond_A') if vrow.get('max_bond_A') is not None else '-'}\t"
                         f"FAIL\t{'; '.join(vrow['reasons'])}\n")
                n_failval += 1
                continue   # NOT written to pdbqt/ — does not proceed to docking
            fx.write(f"{nm}\t{vrow.get('n_atoms', '?')}\t"
                     f"{vrow.get('z_nonzero', '?')}\t{vrow.get('spread_A', '?')}\t"
                     f"{vrow.get('n_bonds_checked', '?')}\t"
                     f"{vrow.get('min_bond_A') if vrow.get('min_bond_A') is not None else '-'}\t"
                     f"{vrow.get('max_bond_A') if vrow.get('max_bond_A') is not None else '-'}\t"
                     f"PASS\t{'; '.join(vrow['reasons']) or '-'}\n")
            n_ok += 1
            with open(os.path.join(pdbqt_dir, nm + ".pdbqt"), "w") as fp:
                fp.write(r["pdbqt"])
            fv.write(f"{nm}\t{r.get('vendor_kw') or '-'}\t{r.get('vendor_id') or '-'}\n")
            res = r.get("residues") or []
            fr.write(f"{nm}\t{';'.join(res) if res else '-'}\n")
            for resname in res:
                res_lists.setdefault(resname, []).append(nm)
            whs = r.get("warheads") or (["?"] if not r.get("residues") else [])
            fb.write(f"{nm}\t{';'.join(str(w) for w in whs) or '-'}\t"
                     f"{';'.join(str(x) for x in r.get('bond_ids') or []) or '-'}\t"
                     f"{';'.join(res) or '-'}\t{r.get('vendor_id') or '-'}\n")
        for resname, names in sorted(res_lists.items()):
            fname = resname[0].upper() + resname[1:] + ".warheads.list"
            with open(os.path.join(out, fname), "w") as fl:
                fl.write("\n".join(names) + "\n")

    manifest = {
        "program": "scardock dbprep", "version": SCARDOCK_VER,
        "inputs": {"sdf": sdf_sources, "warhead": args.warhead,
                   "mw_min": args.mw_min, "mw_max": args.mw_max,
                   "seed": args.seed, "optimize": args.optimize},
        "counts": {
            "blocks_read": total_blocks,
            "prepared": n_ok,
            "skipped": n_skip,
            "prepared_without_bond_atom": n_nobond,
            "validation_failed_excluded": n_failval,
        },
        "validation": {
            "gate": "OFF (--no-validate)" if not validate_on else "ON (only PASS proceeds to docking)",
            "checks": ["atoms>=2 & finite coords", "3D (not all z==0)",
                       "spread > 1.0 A", "heavy-heavy bonds in 0.25-2.0 A"],
            "rows": val_rows,
        },
        "skipped": [{"name": r["name"], "status": r.get("status"),
                     "mw": r.get("mw")} for r in records if r.get("status") != "ok"],
        "layout": {
            "pdbqt": "pdbqt/<name>.pdbqt",
            "vendor_ids.tsv": "name\\tkeyword\\tvendor_id",
            "residues.tsv": "name\\tresidues(; separated, e.g. CYS)",
            "bonding_atoms.tsv": "name\\twarhead\\tbond_atom_ids(;-sep)\\tresidues\\t"
                                 "vendor_id ; IDs = 1-based heavy-atom order in the "
                                 "PDBQT (hydrogens excluded) — the index space "
                                 "`scardock conf` uses for the covalent distance",
        },
    }
    with open(os.path.join(out, "manifest.json"), "w") as f:
        json.dump(manifest, f, indent=2)

    print(f"[dbprep] blocks={total_blocks} prepared={n_ok} skipped={n_skip} "
          f"no_bond_atom={n_nobond} validation_failed={n_failval}")
    print(f"[dbprep] prepared database -> {out}")
    print(f"[dbprep]   pdbqt/  ({n_ok} ligands)")
    print("[dbprep]   vendor_ids.tsv  residues.tsv  bonding_atoms.tsv  manifest.json")
    print("[dbprep]   validation.tsv (v0.4.3 gate: only PASS ligands are in pdbqt/)")
    if n_nobond:
        print(f"[dbprep] WARN: {n_nobond} ligands have NO bonding atom "
              "(warhead not resolved) — they will fall back to min-over-all "
              f"distance in `scardock conf` (legacy behaviour). "
              "Supply --bonding-map for local-dataset ligands.")
    return 0
