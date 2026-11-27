"""Ligand library preparation for GPU SCARdock.

PocketVina docks from SMILES (it prepares 3D, protonation and charges
itself), so this module converts the existing SCARdock libraries
(SDF files, or the pre-docking PDBQT files) into the
`molecule_name,smiles` CSV that PocketVina expects.

The molecule name is kept verbatim (e.g. `v5.warheads.10.sdf.1`) so
that warhead numbers and vendor IDs remain traceable through the
docking and the bonding-atom analysis.
"""
from __future__ import annotations

import csv
import glob
import os
import re
import tarfile

from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")


class LibraryError(RuntimeError):
    pass


def _largest_fragment_smiles(mol: Chem.Mol) -> str:
    """Canonical SMILES of the largest (heavy-atom) fragment (strips salts)."""
    try:
        from rdkit.Chem import rdMolStandardize
        frag = rdMolStandardize.FragmentPicker().PickLargestFragment(mol)
        if frag is not None:
            return Chem.MolToSmiles(frag)
    except Exception:
        pass
    return Chem.MolToSmiles(mol)


def heavy_atom_count(mol: Chem.Mol) -> int:
    return sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 1)


def _finalize(rows: list, out_csv: str):
    d = os.path.dirname(os.path.abspath(out_csv))
    os.makedirs(d, exist_ok=True)
    with open(out_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["molecule_name", "smiles", "heavy"])
        for r in rows:
            w.writerow([r["name"], r["smiles"], r["heavy"]])
    return rows


def _sdf_atoms_bonds(lines, start_idx, na, nb):
    """Parse classic V2000 atom/bond sections; return (mol, smiles) or (None, None)."""
    import re
    from rdkit import Chem as C
    atom_re = re.compile(
        r"\s*(-?\d*\.?\d+)\s+(-?\d*\.?\d+)\s+(-?\d*\.?\d+)\s+([A-Za-z][a-z]?)"
    )
    atoms = []
    ji = start_idx
    while ji < len(lines) and len(atoms) < na:
        m = atom_re.match(lines[ji])
        ji += 1
        if not m:
            continue
        tokens = lines[ji - 1].split()
        try:
            chg = int(tokens[4])
        except (IndexError, ValueError):
            chg = 0
        atoms.append((m.group(4), chg))
    bonds = []
    while ji < len(lines) and len(bonds) < nb:
        t = lines[ji].split()
        ji += 1
        if len(t) >= 3 and t[0].isdigit() and t[1].isdigit():
            bonds.append((int(t[0]) - 1, int(t[1]) - 1, int(t[2])))
    if not atoms:
        return None, None
    bt_map = {1: C.BondType.SINGLE, 2: C.BondType.DOUBLE, 3: C.BondType.TRIPLE, 4: C.BondType.AROMATIC}
    mw = C.RWMol()
    for el, chg in atoms:
        try:
            a = C.Atom(el)
        except Exception:
            a = C.Atom("C")
        a.SetFormalCharge(chg)
        mw.AddAtom(a)
    for a_i, b_i, ordv in bonds:
        if not (0 <= a_i < len(atoms) and 0 <= b_i < len(atoms) and a_i != b_i):
            continue
        try:
            mw.AddBond(a_i, b_i, bt_map.get(ordv, C.BondType.SINGLE))
        except Exception:
            try:
                mw.AddBond(a_i, b_i, C.BondType.SINGLE)
            except Exception:
                pass
    mol = mw.GetMol()
    try:
        C.SanitizeMol(mol)
    except Exception:
        pass
    try:
        C.Kekulize(mol, clearAromaticFlags=True)
    except Exception:
        pass
    try:
        smi = C.MolToSmiles(mol)
    except Exception:
        return mol, None
    return mol, smi


def _sdf_rows_manual(text, default_name_prefix="mol"):
    import re
    rows = []
    for idx, rec in enumerate(re.split(r"(?m)^\s*M\s{1,3}END\s*$", text)):
        try:
            lines = [ln for ln in rec.split("\n") if ln.strip()]
            if not lines:
                continue
            counts_idx = None
            for k, ln in enumerate(lines[:6]):
                t = ln.split()
                if len(t) >= 2 and t[0].isdigit() and t[1].isdigit():
                    counts_idx = k
                    break
            if counts_idx is None:
                continue
            t = lines[counts_idx].split()
            if not ("V2000" in " ".join(t) or "V3000" in " ".join(t)):
                continue
            na, nb = int(t[0]), int(t[1])
            if counts_idx > 0:
                title = lines[0].strip()
                if not title or title.split()[0].isdigit():
                    title = lines[counts_idx - 1].strip()
            else:
                title = ""
            if not title or title.split()[0].isdigit():
                title = f"{default_name_prefix}{idx:05d}"
            mol, smi = _sdf_atoms_bonds(lines, counts_idx + 1, na, nb)
            if mol is None or smi is None:
                continue
            rows.append({
                "name": title,
                "smiles": smi,
                "heavy": sum(1 for a in mol.GetAtoms() if a.GetSymbol() != "H"),
            })
        except Exception:
            continue
    return rows


def _sdf_rows(fh, default_name_prefix: str = "mol"):
    import io
    fh.seek(0)
    data = fh.read()
    if isinstance(data, bytes):
        text = data.decode("utf-8", "replace")
    else:
        text = data
    rows = _sdf_rows_manual(text, default_name_prefix)
    if rows:
        return rows
    fh2 = io.BytesIO(data) if isinstance(data, bytes) else io.StringIO(text)
    sup = Chem.ForwardSDMolSupplier(fh2, sanitize=False, removeHs=False)
    rows = []
    for i, mol in enumerate(sup):
        if mol is None:
            continue
        title = mol.GetProp("_Name") if mol.HasProp("_Name") else f"{default_name_prefix}{i:05d}"
        smi = _largest_fragment_smiles(mol)
        rows.append({"name": title, "smiles": smi, "heavy": heavy_atom_count(mol)})
    return rows
def from_sdf(path: str, out_csv: str) -> list:
    """SDF / .sdf.gz -> molecule_name,smiles CSV.

    A file holding a single molecule is named after the file (so per-file
    libraries keep their ligand IDs); multi-molecule files use the SDF titles.
    """
    if path.endswith(".gz") and tarfile.is_tarfile(path):
        with tarfile.open(path) as tf:
            names = [n for n in tf.getnames() if not n.endswith("/")]
            if not names:
                raise LibraryError(f"no files in {path}")
            with tf.extractfile(names[0]) as fh:
                rows = _sdf_rows(fh)
            if len(rows) == 1:
                rows[0]["name"] = os.path.splitext(os.path.basename(names[0]))[0]
            return _finalize(rows, out_csv)
    with open(path, "rb") as fh:
        rows = _sdf_rows(fh)
    if len(rows) == 1:
        rows[0]["name"] = os.path.splitext(os.path.basename(path))[0]
    return _finalize(rows, out_csv)


def from_sdf_dir(dir_path: str, out_csv: str, pattern: str = "*.sdf", skip=()) -> list:
    """Directory of per-ligand SDF files -> one row per file (name = file basename)."""
    files = sorted(glob.glob(os.path.join(dir_path, pattern)))
    files = [f for f in files if not any(s.lower() in os.path.basename(f).lower() for s in skip)]
    if not files:
        raise LibraryError(f"no matching SDF files in {dir_path} (pattern {pattern}, skip {list(skip)})")
    rows = []
    for fn in files:
        with open(fn, "rb") as fh:
            r = _sdf_rows(fh)
        if not r:
            continue
        base = os.path.splitext(os.path.basename(fn))[0]
        for j, x in enumerate(r):
            rows.append({"name": base if len(r) == 1 else f"{base}_{j + 1}",
                         "smiles": x["smiles"], "heavy": x["heavy"]})
    return _finalize(rows, out_csv)


_WARHEAD_RE = re.compile(r"warheads?\.(\d+)\.", re.IGNORECASE)


def _mol_from_pdbqt(path: str):
    """RDKit >= 2026 dropped MolFromPDBQTFile: strip the AD4 charge fields
    (columns 53+) and parse the resulting PDB block."""
    lines = []
    with open(path) as f:
        for ln in f:
            if ln.startswith(("ATOM", "HETATM")):
                lines.append(ln[:52].rstrip() + "\n")
            elif ln.startswith(("ENDMDL", "MODEL", "REMARK", "END")):
                lines.append(ln)
    return Chem.MolFromPDBBlock("".join(lines), removeHs=True, sanitize=False, proximityBonding=True)


def from_pdbqt_dir(pdbqt_dir: str, out_csv: str, skip=("protein",)) -> list:
    """Directory of PDBQT files (e.g. 003_predock_pdbqt) -> smiles CSV.

    One row per file; the file name (without .pdbqt) is the molecule name
    so warhead/vendor traceability is preserved.
    """
    files = sorted(f for f in os.listdir(pdbqt_dir) if f.endswith(".pdbqt"))
    files = [f for f in files if not any(k in f.lower() for k in skip)]
    if not files:
        raise LibraryError(f"no .pdbqt files in {pdbqt_dir} (skip={list(skip)})")
    rows = []
    for fn in files:
        try:
            mol = _mol_from_pdbqt(os.path.join(pdbqt_dir, fn))
        except Exception:
            continue
        if mol is None or mol.GetNumHeavyAtoms() < 3:
            continue
        name = fn[: -len(".pdbqt")]
        rows.append({"name": name, "smiles": _largest_fragment_smiles(mol),
                     "heavy": heavy_atom_count(mol)})
    return _finalize(rows, out_csv)


def warhead_id(name: str):
    m = _WARHEAD_RE.search(name)
    return int(m.group(1)) if m else None

def select_warheads(csv_path: str, residue: str) -> list:
    """OPTION 2 library: processed warhead library (columns Version,SMARTS,Number)
    classified by target residue. Selects warheads whose reactive center matches
    the element of the residue's default bonding atom (PYR C2 -> C; CYS SG -> S;
    SER OG / GLU OE1 / ASP OD1 -> O; HIS NE2 -> N). This is a text-element
    classification (approximate by design); use RDKit SMARTS matching against a
    concrete residue for rigorous per-compound verification."""
    import csv as _csv
    from .scar import resolve_bond_atom
    bond = resolve_bond_atom(residue, None)
    element = next(ch for ch in bond if ch.isalpha()).upper()
    rows = []
    with open(csv_path, newline="") as fh:
        for r in _csv.DictReader(fh):
            smart = (r.get("SMARTS") or "").strip()
            if not smart:
                continue
            if element in {ch for ch in smart if ch.isalpha()}:
                num = (r.get("Number") or "").strip()
                rows.append({"number": num, "smarts": smart,
                             "version": (r.get("Version") or "").strip(),
                             "residue": residue.upper(), "element": element})
    rows.sort(key=lambda x: int(x["number"]) if x["number"].isdigit() else 9999)
    return rows


# ---------------------------------------------------------------------------
# Prepared warhead library (published form): version-agnostic root with
#   000_sdf_by_warheads/  vN.warheads.NN.sdf
#   003_predock_pdbqt/    vN.warheads.NN.sdf.K.pdbqt  + <Res>.warheads.list
#   (Pyr/Cys/Glu/His/Lys/Met/Pro/Ser/Thr + sdf.list)
# Users pick ligands by residue list or warhead numbers from the warhead table.
# ---------------------------------------------------------------------------

def _discover_prepared_root(explicit=None):
    if explicit:
        if "003_predock_pdbqt" in explicit:          # user pointed inside the root
            return explicit.rsplit("/", 1)[0]
        base = explicit
        for cand in (base, base.rstrip("/")):
            if any(cand.endswith(d) or "/" + d in cand for d in ("003_predock_pdbqt",)):
                return cand
        return explicit
    import glob
    import os
    # User-provided roots win (colon- or path-separated), then common shared
    # locations under the user's home. No hard-coded cluster paths.
    hints = [h for h in os.environ.get("SCARDOCK_WARHEAD_ROOTS", "").split(os.pathsep) if h]
    hints += [os.path.expanduser("~/shared/programs"),
              os.path.expanduser("~/shared"),
              "/usr/local/shared"]
    for root in hints:
        for pat in (os.path.join(root, "Specs_SC_10mg_*warheads"),
                    os.path.join(root, "*warheads*")):
            hits = [h for h in sorted(glob.glob(pat))
                    if os.path.isdir(os.path.join(h, "003_predock_pdbqt"))]
            if hits:
                return hits[0]
    return None


def _rem_smiles(pdbqt_path: str) -> str:
    for line in open(pdbqt_path, errors="ignore"):
        if line.startswith("REMARK SMILES ") and "IDX" not in line:
            return line.split("REMARK SMILES ", 1)[1].strip()
        if line.startswith("ATOM "):
            break
    return ""


def _pdbqt_heavy(pdbqt_path: str) -> int:
    n = 0
    for line in open(pdbqt_path, errors="ignore"):
        if line.startswith(("ATOM", "HETATM")):
            toks = line.split()
            if toks and toks[-1].upper() != "H":
                n += 1
    return n



def _vendor_of(sdf_path: str, k: int) -> str:
    """Vendor ID of the k-th (1-based) compound in a warhead SDF.

    2.0.x GENERIC retrieval (vendor-agnostic, no keyword matching): the
    FIRST `>  <keyword>` data section of the k-th block, whatever keyword the
    vendor used (MCE <ID>, AdoMetDC_control_ID, IDNUMBER, Catalog_NO, ...).
    Header parse is a regex robust to any number of spaces between '>' and '<'.
    """
    import re
    hdr = re.compile(r"^>\s{1,2}<(.+?)>\s*$")
    blocks: list = []
    cur: list = []
    with open(sdf_path, errors="replace") as fh:
        for ln in fh:
            if ln.strip() == "$$$$":
                blocks.append(cur)
                cur = []
                if len(blocks) >= k:
                    break
            else:
                cur.append(ln)
    if len(blocks) < k:
        return ""
    blk = blocks[k - 1]
    for j, ln in enumerate(blk):
        m = hdr.match(ln.strip())
        if m:
            if j + 1 < len(blk) and blk[j + 1].strip():
                return blk[j + 1].strip()
            break
    return ""

def prepared_ligand_set(prepared_lib=None, warhead_list=None, warhead_nums=None,
                        max_n=0, out_csv=None):
    """Select ligands from the prepared warhead library.

    Returns (rows, lib_root) where rows = [(name, smiles, heavy)].
    Selection sources (any combination; union):
      warhead_list : residue name (Pyr, Cys, ...) or path to a *.warheads.list
      warhead_nums : "48,50,52" from the warhead table, or "all"
    If out_csv is given, the selected rows are written as name,smiles,heavy.
    """
    import os, glob
    lib_root = _discover_prepared_root(prepared_lib)
    if not lib_root:
        raise FileNotFoundError("prepared warhead library not found; pass --prepared-lib DIR")
    d3 = os.path.join(lib_root, "003_predock_pdbqt")
    if not os.path.isdir(d3):
        raise FileNotFoundError(f"003_predock_pdbqt not found under {lib_root}")
    names = set()

    if warhead_list:
        wl = warhead_list if os.path.isabs(warhead_list) or warhead_list.endswith(".list") \
            else os.path.join(d3, warhead_list.strip() + ".warheads.list"
                              if not warhead_list.strip().endswith(".warheads.list")
                              else warhead_list.strip())
        if not os.path.exists(wl):
            cand = os.path.join(d3, warhead_list.strip())
            if os.path.exists(cand):
                wl = cand
            else:
                raise FileNotFoundError(f"warhead list not found: {warhead_list} (looked in {d3})")
        for ln in open(wl):
            ln = ln.strip()
            if ln.endswith(".pdbqt"):
                names.add(ln[:-6])
    if warhead_nums:
        if warhead_nums.strip().lower() == "all":
            nums = sorted({int(re.search(r"warheads\.(\d+)\.", f).group(1))
                           for f in glob.glob(os.path.join(d3, "v*.pdbqt"))
                           if re.search(r"warheads\.(\d+)\.", f)})
        else:
            nums = [int(x) for x in re.split(r"[,\s]+", warhead_nums.strip()) if x]
        for n in nums:
            for f in glob.glob(os.path.join(d3, f"v*.warheads.{n}.sdf.*.pdbqt")):
                names.add(os.path.basename(f)[:-6])
    if not names:
        raise ValueError("no ligands selected: give --warhead-list <Res> and/or --warhead-nums")
    if max_n and max_n > 0:
        names = sorted(names)[:max_n]
    rows = []
    for n in sorted(names):
        f = os.path.join(d3, n + ".pdbqt")
        if not os.path.exists(f):
            continue
        vendor = ""
        parts = n.split(".")
        # n = v<prefix>.warheads.<NN>.sdf.<K>
        try:
            idx_nn = parts.index("warheads")
            nn, kk = parts[idx_nn + 1], parts[idx_nn + 3]
        except (ValueError, IndexError):
            nn, kk = None, None
        if nn and kk and kk.isdigit():
            sdfdir = os.path.join(lib_root, "000_sdf_by_warheads")
            cand = os.path.join(sdfdir, f"v{nn if False else ''}warheads.{nn}.sdf") if False else None
            hits = sorted(__import__("glob").glob(os.path.join(sdfdir, "*warheads." + nn + ".sdf")))
            if hits:
                vendor = _vendor_of(hits[0], int(kk))
        rows.append((n, _rem_smiles(f), _pdbqt_heavy(f), vendor))
    if out_csv:
        import csv
        with open(out_csv, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["name", "smiles", "heavy", "vendor"])
            for r in rows:
                w.writerow(r)
    return rows, lib_root
