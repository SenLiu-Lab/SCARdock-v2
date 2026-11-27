"""SCAR (steric-clashes alleviating receptor) construction.

Given a wild-type protein PDB and a reactive site specification
(chain, resseq, resname, bonding-atom name), produce:

* a SCAR structure where the reactive residue is either
  - mutated to GLY (standard internal residue): all side-chain atoms
    are removed, the residue id becomes GLY, a missing CA-H is added;
  - removed entirely (terminal residue, or a non-standard residue such
    as PYR — e.g. PYR68, the terminal pyruvoyl residue of AdoMetDC);
* a scar.json record holding the wild-type bonding-atom coordinates
  (needed later for the SCARdock distance evaluation) and the docking
  box (center + size) that defines the explicit pocket.

Only PDB text manipulation is used: no chemistry toolkit required, so
any protonated PDB that a Vina-family engine can parse is acceptable.
"""
from __future__ import annotations

import json
import math
import os
import re
from dataclasses import dataclass, asdict
from datetime import datetime, timezone

try:
    from . import __version__ as _PKG_VERSION
except ImportError:
    _PKG_VERSION = "2.0.1"

# backbone atoms kept when mutating a standard residue to GLY
BACKBONE = {"N", "CA", "C", "O"}
# H atoms that stay with the backbone (on N or on CA)
_H_BACKBONE = {"H", "HN", "H1N", "H2N", "HG", "HG1", "HG2"}

_STANDARDS = {
    "ALA", "ARG", "ASP", "ASN", "CYS", "GLN", "GLU", "HIS", "ILE", "LYS",
    "LEU", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}


class ScarError(RuntimeError):
    pass


@dataclass
class ResidueSpec:
    resname: str
    chain: str
    resseq: int
    insert: str = ""


@dataclass
class ScarSite:
    """Full specification of a SCAR target site."""
    wt_pdb: str
    residue: ResidueSpec
    bond_atom: str = ""             # PDB atom name in the WT residue (e.g. C2, SG, OH)
    action: str = "auto"            # auto | to_gly | delete
    ref_coords: tuple = ()          # explicit (x, y, z) when the atom cannot be located by name
    box_center: tuple = ()          # defaults to the ref-atom coords
    box_size: tuple = (20.0, 20.0, 20.0)
    out_dir: str = "scar"

    @classmethod
    def from_dict(cls, d: dict) -> "ScarSite":
        r = d.get("residue", d)
        spec = ResidueSpec(
            resname=str(r.get("resname", "CYS")).upper(),
            chain=str(r.get("chain", "A"))[:1].upper(),
            resseq=int(r.get("resseq", 0)),
            insert=str(r.get("insert", ""))[:1],
        )
        ref = tuple(float(v) for v in d.get("ref_coords", ()))
        bc = d.get("box_center") or ()
        bs = d.get("box_size") or (20.0, 20.0, 20.0)
        return cls(
            wt_pdb=d["wt_pdb"],
            residue=spec,
            bond_atom=str(d.get("bond_atom", "")).upper(),
            action=d.get("action", "auto"),
            ref_coords=ref,
            box_center=tuple(float(v) for v in bc),
            box_size=tuple(float(v) for v in bs),
            out_dir=d.get("out_dir", "scar"),
        )


def _parse_atom(ln: str) -> dict:
    """Parse a PDB ATOM/HETATM record (lenient with column shifts)."""
    if not ln.startswith(("ATOM", "HETATM")):
        raise ScarError(f"not an atom record: {ln!r}")
    name = ln[12:16].strip()
    if not name:
        raise ScarError(f"cannot locate atom name in: {ln!r}")
    resname = (ln[17:20].strip() or name)
    chain = (ln[21:22].strip() or " ")[:1]
    try:
        resseq = int(ln[22:26])
    except ValueError:
        raise ScarError(f"cannot parse resseq in: {ln!r}")
    coords = ln[30:54].split()
    if len(coords) < 3:
        raise ScarError(f"cannot parse coordinates in: {ln!r}")
    return {
        "record": ln[:6].strip(),
        "name": name,
        "resname": resname,
        "chain": chain,
        "resseq": resseq,
        "insert": (ln[26:27].strip() or "")[:1],
        "x": float(coords[0]),
        "y": float(coords[1]),
        "z": float(coords[2]),
    }


def _fmt_atom(serial: int, name: str, resname: str, chain: str, resseq: int,
              x: float, y: float, z: float) -> str:
    element = name[0] if name[0].isalpha() else " "
    if name[0] == " " and any(c.isalpha() for c in name):
        element = next(c for c in name if c.isalpha())
    return (
        f"ATOM  {serial:>5} {name[:4]:<4} {resname[:3]:<3} {chain:>1}{resseq:>4}"
        f"{'    ' if resseq < 1000 else '   '}"
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2}"
    )


def read_pdb_atoms(path: str):
    """Return (preamble_lines, [atom dicts], footer_lines). First model only."""
    with open(path) as f:
        lines = [ln.rstrip("\n") for ln in f]
    preamble, atoms, footer = [], [], []
    mode = 0  # 0=preamble, 1=atoms, 2=footer
    for ln in lines:
        if ln.startswith(("ATOM", "HETATM")):
            mode = 1
            atoms.append(_parse_atom(ln))
        elif mode == 1 and (ln.startswith(("MODEL", "END"))):
            mode = 2          # later models / END: keep as footer but we drop them
            footer.append(ln)
        elif mode == 1 and ln.strip():
            footer.append(ln)  # TER etc. between models
        else:
            preamble.append(ln)
    if not atoms:
        raise ScarError(f"no ATOM records found in {path}")
    return preamble, atoms, footer


def find_residue(atoms, spec: ResidueSpec) -> list:
    sel = [
        a for a in atoms
        if a["resseq"] == spec.resseq and a["chain"] == spec.chain
        and a["resname"].upper() == spec.resname.upper()
    ]
    if not sel:
        avail = sorted({f"{a['resname']} {a['chain']} {a['resseq']}" for a in atoms})
        raise ScarError(
            f"residue {spec.resname} {spec.chain} {spec.resseq} not found in structure "
            f"(examples: {', '.join(avail[:10])})"
        )
    return sel


def is_terminal(atoms, spec: ResidueSpec) -> bool:
    seqs = sorted({a["resseq"] for a in atoms if a["chain"] == spec.chain})
    return bool(seqs) and spec.resseq in (seqs[0], seqs[-1])


def _ref_atom(sel, name: str, explicit=()):
    if explicit:
        return {"name": name or "REF", "x": explicit[0], "y": explicit[1], "z": explicit[2]}
    # EXACT atom-name match first (the covalent atom must be unambiguous).
    for a in sel:
        if a["name"].upper() == name.upper():
            return {"name": a["name"], "x": a["x"], "y": a["y"], "z": a["z"]}
    # then the residue's numbered homologs of the base name (C -> C1..C9,
    # CA -> CA1..), leftmost-first — but NEVER a different single-character
    # atom (C2 must not silently resolve to C): that would move the whole
    # covalent-distance criterion to the wrong atom.
    if name and name[-1].isdigit():
        base = re.sub(r"[0-9]+.*$", "", name.upper())
        cands = [a for a in sel if re.match(r"^" + re.escape(base) + r"\d", a["name"].upper())]
        if len(cands) == 1:
            a = cands[0]
            return {"name": a["name"], "x": a["x"], "y": a["y"], "z": a["z"]}
    return None


def _gly_cah(n, ca, c):
    """A CA hydrogen pointing away from N and C (tetrahedral complement)."""
    if not (n and ca and c):
        return None
    vx = ca["x"] - (n["x"] + c["x"]) / 2.0
    vy = ca["y"] - (n["y"] + c["y"]) / 2.0
    vz = ca["z"] - (n["z"] + c["z"]) / 2.0
    norm = math.sqrt(vx * vx + vy * vy + vz * vz)
    if norm == 0:
        return None
    vx, vy, vz = vx / norm * 1.09, vy / norm * 1.09, vz / norm * 1.09
    return dict(name="HG", resname="GLY", chain=ca["chain"], resseq=ca["resseq"],
                insert=ca.get("insert", ""),
                x=ca["x"] + vx, y=ca["y"] + vy, z=ca["z"] + vz)


def build_scar(site: ScarSite) -> dict:
    """Create scar.pdb + scar.json under site.out_dir; return the scar.json dict."""
    if not os.path.exists(site.wt_pdb):
        raise ScarError(f"wild-type PDB not found: {site.wt_pdb}")
    preamble, atoms, footer = read_pdb_atoms(site.wt_pdb)
    try:
        sel = find_residue(atoms, site.residue)
    except ScarError:
        sel = []
    already_absent = not sel
    term = (not already_absent) and is_terminal(atoms, site.residue)

    # ---- v0.4.3 (item 6): GRACEFUL, IDEMPOTENT DELETE --------------------
    # The covalent residue is ALREADY ABSENT from the input PDB (already
    # SCAR-ed / processed by a previous run) and the effective action is
    # 'delete': there is nothing to delete -> pass the structure through
    # unchanged and log it.  The reference atom is kept from --bonding-atom-xyz
    # when provided, else recorded as null.  (A standard residue must still be
    # present to be mutated, so that case keeps the hard error below.)
    if already_absent and (
        site.action == "delete"
        or (site.action == "auto" and site.residue.resname not in _STANDARDS)
    ):
        _rc = [float(v) for v in site.ref_coords] if site.ref_coords else None
        _refn = (site.bond_atom or "REF").upper()
        print(
            f"[scar] {site.residue.resname} {site.residue.chain} {site.residue.resseq} "
            f"is ALREADY ABSENT in the input PDB (already SCAR-ed/processed); 'delete' "
            f"is IDEMPOTENT -> structure passed through unchanged"
            + (f"; bonding atom {_refn} @ {tuple(_rc)} kept from --bonding-atom-xyz"
               if _rc is not None
               else "; NO --bonding-atom-xyz reference -> ref_atom is null (a reference "
                    "is needed for the covalent distance rule when screening)"),
            flush=True)
        for i, a in enumerate(atoms, 1):
            a["serial"] = i
        os.makedirs(site.out_dir, exist_ok=True)
        scar_pdb = os.path.join(site.out_dir, "scar.pdb")
        with open(scar_pdb, "w") as f:
            for ln in preamble:
                if ln.startswith(("CONECT", "TER", "END", "MASTER")):
                    continue
                f.write(ln + "\n")
            for a in atoms:
                f.write(_fmt_atom(a["serial"], a["name"], a["resname"], a["chain"],
                                  a["resseq"], a["x"], a["y"], a["z"]) + "\n")
            f.write("TER\n")
        scar = {
            "program": "scardock_gpu",
            "version": _PKG_VERSION,
            "created": datetime.now(timezone.utc).isoformat(),
            "wt_pdb": os.path.abspath(site.wt_pdb),
            "scar_pdb": os.path.abspath(scar_pdb),
            "residue": asdict(site.residue),
            "action": "delete (idempotent — residue already absent)",
            "note": (f"{site.residue.resname} {site.residue.chain} {site.residue.resseq} "
                     f"ALREADY ABSENT in the input PDB; 'delete' is idempotent, structure "
                     f"passed through unchanged. ref_atom "
                     + ("kept from --bonding-atom-xyz" if _rc is not None
                        else "null (no --bonding-atom-xyz given)")),
            "ref_atom": {"name": _refn, "coords": _rc},
            "box": {"center": ([round(v, 4) for v in site.box_center] if site.box_center
                              else (_rc if _rc is not None else [None, None, None])),
                    "size": [float(v) for v in site.box_size]},
        }
        with open(os.path.join(site.out_dir, "scar.json"), "w") as f:
            json.dump(scar, f, indent=1)
        return scar

    ref = _ref_atom(sel, site.bond_atom, site.ref_coords)
    if ref is None:
        raise ScarError(
            f"bonding atom {site.bond_atom!r} not found in {site.residue.resname} "
            f"{site.residue.chain} {site.residue.resseq} (atoms present: "
            f"{', '.join(a['name'] for a in sel)}); pass --bond-atom NAME or --bonding-atom-xyz X Y Z"
        )
    ref_coords = (round(ref["x"], 4), round(ref["y"], 4), round(ref["z"], 4))

    action = site.action
    if action == "auto":
        if term:
            action = "delete"
        elif site.residue.resname in _STANDARDS:
            action = "to_gly"
        else:
            n, ca, c, o = ("N", "CA", "C", "O")
            action = "to_gly" if ca in {a["name"] for a in sel} else "delete"

    n = next((a for a in sel if a["name"] == "N"), None)
    ca = next((a for a in sel if a["name"] == "CA"), None)
    c = next((a for a in sel if a["name"] == "C"), None)
    o = next((a for a in sel if a["name"] == "O"), None)

    removed = [a["name"] for a in sel if a["name"] not in BACKBONE and a["name"] not in _H_BACKBONE]
    if action == "delete":
        sel_set = set(id(a) for a in sel)
        new_atoms = [a for a in atoms if id(a) not in sel_set]
        note = (f"{site.residue.resname} {site.residue.chain} {site.residue.resseq} removed "
                f"({'terminal' if term else 'non-standard'} residue); "
                f"bonding atom {ref['name']} @ {ref_coords} kept in scar.json")
    elif action == "to_gly":
        if ca is None:
            raise ScarError("residue has no CA atom; cannot mutate to GLY")
        kept = []
        for a in sel:
            nm = a["name"]
            if nm in BACKBONE or nm in _H_BACKBONE:
                kept.append({**a, "resname": "GLY"})
        if not any(k["name"] in ("HG", "HG1", "HG2") for k in kept):
            cah = _gly_cah(n, ca, c)
            if cah:
                cah = {**cah, "resname": "GLY"}
                kept.append(cah)
        new_atoms = []
        inserted = False
        for a in atoms:
            if id(a) in {id(x) for x in sel}:
                if not inserted:
                    new_atoms.extend(kept)
                    inserted = True
            else:
                new_atoms.append(a)
        kept_set = {k["name"] for k in kept}
        removed = [a["name"] for a in sel if a["name"] not in kept_set]
        note = (f"{site.residue.resname} {site.residue.chain} {site.residue.resseq} -> GLY "
                f"(removed: {', '.join(removed)}); "
                f"bonding atom {ref['name']} @ {ref_coords} kept in scar.json")
    else:
        raise ScarError(f"unknown action {action!r}")

    for i, a in enumerate(new_atoms, 1):
        a["serial"] = i
    os.makedirs(site.out_dir, exist_ok=True)
    scar_pdb = os.path.join(site.out_dir, "scar.pdb")
    with open(scar_pdb, "w") as f:
        for ln in preamble:
            if ln.startswith(("CONECT", "TER", "END", "MASTER")):
                continue
            f.write(ln + "\n")
        for a in new_atoms:
            f.write(_fmt_atom(a["serial"], a["name"], a["resname"], a["chain"],
                              a["resseq"], a["x"], a["y"], a["z"]) + "\n")
        f.write("TER\n")

    box_center = tuple(site.box_center) if site.box_center else ref_coords
    scar = {
        "program": "scardock_gpu",
        "version": _PKG_VERSION,
        "created": datetime.now(timezone.utc).isoformat(),
        "wt_pdb": os.path.abspath(site.wt_pdb),
        "scar_pdb": os.path.abspath(scar_pdb),
        "residue": asdict(site.residue),
        "action": action,
        "note": note,
        "ref_atom": {"name": ref["name"], "coords": list(ref_coords)},
        "box": {"center": [round(v, 4) for v in box_center],
                "size": [float(v) for v in site.box_size]},
    }
    with open(os.path.join(site.out_dir, "scar.json"), "w") as f:
        json.dump(scar, f, indent=1)
    return scar

# --- configurable inputs (user directive 2026-11-05) ---
# Default bonding atom per covalent residue. PYR (AdoMetDC): the O atom LEAVES
# on covalent bond formation; bonding atom is the carbon C2; the O position is
# replaced by the ligand N nucleophile. Regular residues: standard warhead atom,
# no non-H atom replaced.
DEFAULT_BOND_ATOM = {
    "PYR": "C2",
    "CYS": "SG", "CYX": "SG",
    "SER": "OG",
    "THR": "OG1",
    "HIS": "NE2",
    "GLU": "OE1",
    "ASP": "OD1",
}


def resolve_bond_atom(resname, explicit=None):
    """Explicit user value wins; else residue default; else loud error
    (never infer blindly for unknown residues)."""
    if explicit:
        return explicit.upper()
    rn = (resname or "").upper()
    if rn in DEFAULT_BOND_ATOM:
        return DEFAULT_BOND_ATOM[rn]
    raise ScarError(
        "cannot infer default bonding atom for residue %r (known defaults: %s); "
        "pass --bond-atom explicitly" % (resname,
        ", ".join("%s->%s" % kv for kv in sorted(DEFAULT_BOND_ATOM.items()))))


def _looks_cif(data) -> bool:
    """Heuristic: RCSB mmCIF entry files start with a `data_` line."""
    if isinstance(data, bytes):
        head = data[:2000].decode("utf-8", "replace")
    else:
        head = str(data)[:2000]
    first = next((ln.strip() for ln in head.splitlines() if ln.strip()), "")
    return first.startswith("data_")


def fetch_pdb(pdb_id, dest_dir="."):
    """Auto-download a RCSB PDB by id (user option: download or upload).
    Prefers curl (works without a python CA bundle); falls back to urllib.

    SCARdock takes PDB input. Some RCSB entries are now served as mmCIF
    (CIF is the canonical new format); if that happens we do NOT convert
    internally - we fail with an actionable message instead. Convert first
    with e.g. ``obabel 3DZ5.cif -O 3DZ5.pdb`` (Open Babel / conda) or
    https://github.com/JMB-Scripts/CIF-to-PDB, then pass the PDB with
    ``--wt-pdb``."""
    import re
    import shutil
    import subprocess
    pid = (pdb_id or "").strip().upper()
    if not re.fullmatch(r"[0-9][A-Z0-9]{3}", pid):
        raise ScarError("invalid PDB id %r (expect a 4-char RCSB id, e.g. 3DZ5)" % pdb_id)
    os.makedirs(dest_dir, exist_ok=True)
    dest = os.path.join(dest_dir, pid.lower() + "_rcsb.pdb")
    if os.path.exists(dest) and os.path.getsize(dest) > 10000 and not _looks_cif(open(dest, "rb").read(2000)):
        print("[scar] reusing cached PDB " + dest)
        return dest
    url = "https://files.rcsb.org/download/" + pid + ".pdb"
    part = dest + ".part"
    if shutil.which("curl"):
        r = subprocess.run(["curl", "-sSfL", "--max-time", "120",
                            "-o", part, url], capture_output=True, text=True)
        if r.returncode == 0 and os.path.exists(part) and os.path.getsize(part) > 10000:
            head = open(part, "rb").read(2000)
            if _looks_cif(head):
                os.remove(part)
                raise ScarError(
                    "RCSB served %s as mmCIF, not PDB (%s). SCARdock takes PDB "
                    "input: convert first (e.g. `obabel %s.cif -O %s.pdb` with "
                    "Open Babel, or https://github.com/JMB-Scripts/CIF-to-PDB) "
                    "and pass the PDB to scarify with --wt-pdb."
                    % (pid, url, pid.lower(), pid.lower()))
            os.replace(part, dest)
            print("[scar] downloaded %s -> %s" % (url, dest))
            return dest
        err = (r.stderr or "").strip()[:300]
        if os.path.exists(part):
            os.remove(part)
        raise ScarError(
            "PDB download failed (curl rc=%d: %s). If RCSB serves this entry as "
            "mmCIF, or this machine has no internet access, download/convert to "
            "PDB and pass it with --wt-pdb." % (r.returncode, err))
    import ssl
    import urllib.request
    ca = "/etc/ssl/certs/ca-certificates.crt"
    ctx = ssl.create_default_context(cafile=ca) if os.path.exists(ca) \
        else ssl.create_default_context()
    try:
        with urllib.request.urlopen(url, context=ctx, timeout=120) as resp:
            data = resp.read()
    except Exception as e:
        raise ScarError(
            "PDB download failed (%s): %s. If RCSB serves this entry as mmCIF, "
            "or this machine has no internet access, download/convert to PDB "
            "and pass it with --wt-pdb." % (url, e)) from e
    if len(data) < 10000:
        raise ScarError("PDB download too small (%d bytes) - refusing: %s" % (len(data), url))
    if _looks_cif(data):
        raise ScarError(
            "RCSB served %s as mmCIF, not PDB (%s). SCARdock takes PDB input: "
            "convert first (e.g. `obabel %s.cif -O %s.pdb`, or "
            "https://github.com/JMB-Scripts/CIF-to-PDB) and pass the PDB with "
            "--wt-pdb." % (pid, url, pid.lower(), pid.lower()))
    with open(part, "wb") as fh:
        fh.write(data)
    os.replace(part, dest)
    print("[scar] downloaded %s -> %s" % (url, dest))
    return dest


def clean_pdb(raw_path, chains, keep_resname=None, keep_resseq=0,
              keep_het=False, dest=None):
    """Keep selected chain(s); drop waters, hydrogens and HETATM ligands -
    EXCEPT the covalent residue (kept so SCAR can edit it); keep_het=True keeps
    all HETATM (metals/cofactors). Returns (path, stats)."""
    import re
    chains = [c.upper() for c in chains]
    keep = []
    stats = {"in": 0, "kept": 0, "water": 0, "het": 0, "h": 0, "otherchain": 0}
    for l in open(raw_path, errors="replace"):
        if not (l.startswith("ATOM") or l.startswith("HETATM")):
            continue
        stats["in"] += 1
        chain = (l[21:22].strip()[:1]) or " "
        resn = l[17:20].strip()
        name = l[12:16].strip()
        try:
            resseq = int(l[22:26])
        except ValueError:
            resseq = -1
        if chain not in chains:
            stats["otherchain"] += 1
            continue
        if resn in ("H2O", "WAT", "HOH"):
            stats["water"] += 1
            continue
        if name == "H" or re.match(r"^H\d", name):
            stats["h"] += 1
            continue
        if l.startswith("HETATM"):
            is_keep_res = (keep_resname and keep_resseq > 0
                           and resn.upper() == keep_resname.upper()
                           and resseq == int(keep_resseq))
            if not (keep_het or is_keep_res):
                stats["het"] += 1
                continue
        keep.append(l)
        stats["kept"] += 1
    if dest is None:
        base = os.path.basename(raw_path)
        dest = os.path.join(os.path.dirname(os.path.abspath(raw_path)),
                            base[: base.rfind(".")] + "_clean.pdb")
    with open(dest, "w") as fh:
        fh.writelines(keep)
    return dest, stats
