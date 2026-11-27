"""GPU docking via PocketVina with an explicit SCAR-docking box.

PocketVina normally places its box around P2Rank-predicted pockets; for
SCARdock we dock into ONE explicit pocket (center = site from scar.json),
so we skip P2Rank entirely by handing PocketVina a precomputed pockets
CSV (the same format P2RankProcessor produces: rank, center_x/y/z).
"""
from __future__ import annotations

import csv
import json
import os
import re


def _load_scar_dir(scar_dir: str) -> dict:
    with open(os.path.join(scar_dir, "scar.json")) as f:
        return json.load(f)


def prepare_run(scar_dir: str, smiles_csv: str, out_dir: str,
                box_center=None, box_size=None):
    """protein list + pockets CSV. Returns (plist, pockets_dir, scar)."""
    scar = _load_scar_dir(scar_dir)
    scar_pdb = os.path.abspath(scar["scar_pdb"])
    base = os.path.splitext(os.path.basename(scar_pdb))[0]
    center = list(box_center or scar["box"]["center"])
    size = [float(v) for v in (box_size or scar["box"]["size"])]

    plist = os.path.join(scar_dir, "proteins.txt")
    with open(os.path.join(os.path.dirname(plist), os.path.basename(plist)), "w") as f:
        pass
    os.makedirs(scar_dir, exist_ok=True)
    with open(plist, "w") as f:
        f.write(scar_pdb + "\n")

    pockets_dir = os.path.join(scar_dir, "pockets")
    os.makedirs(pockets_dir, exist_ok=True)
    pcap = os.path.join(pockets_dir, f"{base}.csv")
    with open(pcap, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["rank", "name", "score", "center_x", "center_y", "center_z"])
        w.writerow([1, "scardock-site", 0.0, center[0], center[1], center[2]])
    return plist, pockets_dir, dict(center=center, size=size)


def _load_smiles_names(csv_path: str):
    import csv as _csv
    names = []
    with open(csv_path) as f:
        for row in _csv.DictReader(f):
            n = (row.get("molecule_name") or row.get("name") or "").strip()
            if n:
                names.append(n)
    return names


def run_docking_cli(args) -> int:
    """Drive the PocketVina-GPU engine directly with receptor/ligand PDBQT
    (closest to the original 2023 Vina-CLI protocol; ligand PDBQT keeps its
    original protonation and name).

    Inputs: --receptor-pdbqt R.pdbqt (or R.pdb + ADFR available),
    --ligand-pdbqt-dir DIR (each name in the smiles CSV must exist as NAME.pdbqt).
    Engines are run as: PocketVina-GPU --receptor --ligand_directory --output_directory ...
    """
    import csv
    scar = _load_scar_dir(args.scar)
    box = ("center", scar["box"]["center"], "size", scar["box"]["size"])
    center = list(args.box_center_override or scar["box"]["center"])
    size = [float(v) for v in (args.box_size_override or scar["box"]["size"])]
    rec = args.receptor_pdbqt
    if not os.path.exists(rec):
        raise FileNotFoundError(rec)
    rec_dir = os.path.dirname(os.path.abspath(rec)) or "."
    names = _load_smiles_names(args.smiles)
    if not names:
        raise ValueError("smiles CSV has no ligand names")
    staged = os.path.join(args.out, "staged_ligands")
    os.makedirs(staged, exist_ok=True)
    missing = []
    for n in names:
        src_f = os.path.join(args.ligand_pdbqt_dir, n + ".pdbqt")
        if not os.path.exists(src_f):
            missing.append(n)
            continue
        dst = os.path.join(staged, n + ".pdbqt")
        if not os.path.exists(dst) or (os.path.islink(dst) and os.path.samefile(dst, src_f) is False):
            try:
                os.unlink(dst)
            except FileNotFoundError:
                pass
            os.symlink(os.path.abspath(src_f), dst)
    if missing:
        raise FileNotFoundError(f"ligand PDBQT(s) missing in {args.ligand_pdbqt_dir}: {missing[:5]}{'...' if len(missing) > 5 else ''}")
    outdir = os.path.join(args.out, "engine_out")
    os.makedirs(outdir, exist_ok=True)

    env = __import__("os").environ.copy()
    pk = _package_root()
    env.setdefault("POCKETVINA_KERNEL_SRC", pk)
    env.setdefault("LD_LIBRARY_PATH", "/usr/lib/x86_64-linux-gnu:" + env.get("LD_LIBRARY_PATH", ""))
    # OpenCL ICD pinning: the PocketVina-GPU binary links a libOpenCL loader;
    # on ROCm hosts (Vera/Titan-V era) and on NVIDIA GPU clusters (e.g. RTX 5090 D) a
    # concrete implementation must be preloaded (validated on both).
    if not env.get("LD_PRELOAD"):
        for _oc in (
            "/usr/lib64/libOpenCL.so.1.0.0", "/usr/lib64/libOpenCL.so.1",
            "/usr/lib/x86_64-linux-gnu/libOpenCL.so.1.0.0",
            "/opt/rocm/lib/libOpenCL.so.1",
        ):
            if os.path.exists(_oc):
                env["LD_PRELOAD"] = _oc
                break
    engine = os.path.join(pk, "PocketVina-GPU")
    ocl_dir = os.path.join(pk, "OpenCL")
    import subprocess
    cmd = [
        engine,
        "--receptor", rec,
        "--ligand_directory", staged,
        "--output_directory", outdir,
        "--center_x", str(center[0]), "--center_y", str(center[1]), "--center_z", str(center[2]),
        "--size_x", str(size[0]), "--size_y", str(size[1]), "--size_z", str(size[2]),
        "--num_modes", str(min(int(args.num_modes), 127)),
        "--energy_range", str(args.energy_range),
        "--seed", str(args.seed),
        "--search_depth", str(int(getattr(args, "search_depth", 32) or 32)),
        "--thread", str(max(1000, int(getattr(args, "thread", 8000) or 8000))),
        "--pocket_rank", "1",
    ]
    if os.path.isdir(ocl_dir):
        cmd += ["--opencl_binary_path", ocl_dir]
    print("running:", " ".join(f'"{c}"' if " " in c else c for c in cmd))
    r = subprocess.run(cmd, env=env)
    if r.returncode != 0:
        print(f"engine exited {r.returncode}; the log above is diagnostic. "
              "On 3-GPU boxes the common cause is the memlock cap (see README).", file=__import__("sys").stderr)
        return int(r.returncode)
    print("done.", outdir)
    return 0


def _package_root():
    """Dir containing the PocketVina-GPU engine binary.

    Prefers the installed `pocketvina` package (importable); falls back to
    well-known locations + $SCARDOCK_POCKETVINA_HOME when the python
    package has unresolved optional deps (the C++ cli engine only needs the
    binary dir, not the full python API).
    """
    import os as _os
    env = _os.environ.get("SCARDOCK_POCKETVINA_HOME")
    if env and _os.path.exists(_os.path.join(env, "PocketVina-GPU")):
        return env
    last_err = None
    try:
        import pocketvina
        return __import__("os").path.dirname(pocketvina.__file__)
    except ImportError as e:
        last_err = e
    home = _os.path.expanduser("~")
    cands = [
        _os.path.join(home, "py39site", "pocketvina"),
        _os.path.join(home, "pocketvina"),
        "/usr/local/lib/python3.9/site-packages/pocketvina",
        "/usr/lib/python3.9/site-packages/pocketvina",
        "/usr/lib/x86_64-linux-gnu/python3.9/site-packages/pocketvina",
    ]
    for c in cands:
        if _os.path.exists(_os.path.join(c, "PocketVina-GPU")):
            return c
    raise RuntimeError(
        "pocketvina package not found (needed for the bundled engine); "
        f"import failed: {last_err!r}. Install pocketvina, or point "
        "SCARDOCK_POCKETVINA_HOME at a dir containing PocketVina-GPU.")



def _vina_staged_ligands(args, outdir):
    """Stage each named ligand PDBQT (symlink) into <outdir>/staged_ligands."""
    names = _load_smiles_names(args.smiles)
    if not names:
        raise ValueError("smiles CSV has no ligand names")
    staged = os.path.join(outdir, "staged_ligands")
    os.makedirs(staged, exist_ok=True)
    have, missing = [], []
    for n in names:
        src_f = os.path.join(args.ligand_pdbqt_dir, n + ".pdbqt")
        if not os.path.exists(src_f):
            missing.append(n)
            continue
        dst = os.path.join(staged, n + ".pdbqt")
        if not os.path.exists(dst):
            os.symlink(os.path.abspath(src_f), dst)
        have.append((n, dst))
    if missing:
        raise FileNotFoundError(
            f"ligand PDBQT(s) missing in {args.ligand_pdbqt_dir}: "
            f"{missing[:5]}{'...' if len(missing) > 5 else ''}")
    return have


def _prep_env_list(env_name: str, binary_name: str):
    """Resolve an optional helper binary: env override, PATH, common dirs."""
    import shutil as _sh
    p = os.environ.get(env_name)
    if p:
        return [p]
    w = _sh.which(binary_name)
    if w:
        return [w]
    for base in ("/usr/local/bin", "/opt/bin"):
        cand = os.path.join(base, binary_name)
        if os.path.exists(cand) and os.access(cand, os.X_OK):
            return [cand]
    return []


_MK_PREPARE = _prep_env_list("SCARDOCK_MK_PREPARE", "mk_prepare_ligand.py")
_ADFR_PREPARE = _prep_env_list("SCARDOCK_ADFR_LIGAND_PREP", "prepare_ligand")


def _sdf_block_by_name(sdf_path: str, name: str):
    """Find one ligand's molblock inside a (possibly multi-compound) SDF.

    Matching order:
      1. block NAME (first non-empty line) == name, or contained in name;
      2. NAME pattern  <file.sdf>.<N>  (2023 003-predock naming: the Nth block
         of <file.sdf>);
      3. positional: name ending in a trailing integer == block index.
    Returns (molblock_text, block_name) or (None, None).
    """
    import re
    if sdf_path.endswith(".gz"):
        import gzip
        text = gzip.open(sdf_path, "rt", errors="replace").read()
    else:
        with open(sdf_path, errors="replace") as fh:
            text = fh.read()
    blocks = [b for b in text.split("$$$$") if b.strip()]
    # 1. by block name
    for b in blocks:
        first = next((ln.strip() for ln in b.splitlines() if ln.strip()), "")
        if first == name or (first and first in name):
            return b, first
        if name in first:
            return b, first
    # 2. <file.sdf>.<N>
    m = re.match(r"^(?P<f>.+\.sdf)\.(?P<i>\d+)$", name)
    if m and os.path.basename(sdf_path) == m.group("f"):
        i = int(m.group("i"))
        if 1 <= i <= len(blocks):
            b = blocks[i - 1]
            first = next((ln.strip() for ln in b.splitlines() if ln.strip()), name)
            return b, first
    # 3. trailing integer
    m2 = re.search(r"^(?P<base>.+?)[._](?P<i>\d+)$", name)
    if m2:
        i = int(m2.group("i"))
        if 1 <= i <= len(blocks):
            b = blocks[i - 1]
            first = next((ln.strip() for ln in b.splitlines() if ln.strip()), name)
            return b, first
    return None, None


# AutoDock4 special atom types that Vina 1.1.2's stricter parser rejects
# (it accepts element symbols + A/HD/OA/NA/SA).  Map each to its element.
_AD_TYPE_FIX = {
    "CG0": "C", "CG1": "C", "G0": "C", "G1": "C", "MG0": "C", "MG1": "C",
    "CN1": "N", "CN3": "N", "CN4": "N", "NH1": "N", "NH2": "N",
    "OD1": "O", "OD2": "O",
    "DD1": "O", "DD2": "O", "DD3": "O", "DD4": "O", "DD5": "O", "DD6": "O",
}


def fix_pdbqt_types(path: str) -> bool:
    """Rewrite rejected AutoDock atom types (CG0/G0/...) to their element.

    No-op (False) when the file is already clean.  Replaces path (symlink or
    regular file) with a fixed real file only when a change was needed.
    """
    try:
        with open(path, "r", errors="replace") as fh:
            lines = fh.readlines()
    except Exception:
        return False
    changed = False
    out = []
    for ln in lines:
        t = ln.split()
        if t and t[0] in ("ATOM", "HETATM") and len(t) >= 12 and t[-1] in _AD_TYPE_FIX:
            head, _, _ = ln.rstrip("\n").rpartition(" ")
            ln = head + " " + _AD_TYPE_FIX[t[-1]] + " \n"
            changed = True
        out.append(ln)
    if not changed:
        return False
    tmp = path + ".typefix"
    with open(tmp, "w") as fh:
        fh.writelines(out)
    if os.path.islink(path) or os.path.exists(path):
        os.remove(path)
    os.replace(tmp, path)
    return True


def _apply_exclude(names, args):
    """v0.4.3: drop ligands named in --exclude (comma/space separated;
    exact ligand name or trailing substring, case-sensitive). Lets a
    covalent test set exclude known non-covalent entries of the same site.
    """
    ex_raw = getattr(args, "exclude", None)
    if not ex_raw:
        return list(names)
    toks = [t.strip() for t in re.split(r"[,\s]+", ex_raw) if t.strip()]
    # 2.0.x: ligand names are now POSITION-BASED (LIG_NNNN) and carry no
    # vendor info, so also resolve --exclude tokens against the prepared DBs
    # vendor_ids.tsv (ligand name -> vendor keyword VALUE), case-insensitive
    # substring (e.g. token "nsc354961" -> the ligand whose vendor value is
    # "NSC354961_from_PubMed").  Exact ligand-name matching still works.
    vmap = []
    pdir = getattr(args, "prepared", None)
    if pdir:
        tv = os.path.join(pdir, "vendor_ids.tsv")
        if os.path.isfile(tv):
            with open(tv) as fh:
                rd = csv.reader(fh, delimiter="\t")
                next(rd, None)
                for row in rd:
                    if len(row) >= 3 and row[0] in names and row[2].strip():
                        vmap.append((row[2].strip(), row[0].strip()))
    drop = set()
    for t in toks:
        tl = t.lower()
        for n in names:
            if n == t or n.endswith("_" + t) or (len(t) >= 4 and tl in n.lower()):
                drop.add(n)
        for val, nm in vmap:
            if len(t) >= 4 and tl in val.lower():
                drop.add(nm)
    keep = [n for n in names if n not in drop]
    dropped = [n for n in names if n in drop]
    if dropped:
        print(f"[dock] --exclude: dropping {len(dropped)} ligand(s): {', '.join(dropped)} "
              f"({len(keep)} remain)", file=__import__("sys").stderr)
    return keep


def _stage_prepared(args, outdir: str):
    """2.0: stage a PREPARED DATABASE (`scardock dbprep` output) for docking.

    - ligands: <prepared>/pdbqt/*.pdbqt (optionally filtered by
      --target-residue via <prepared>/residues.tsv)
    - stages the TSVs (vendor_ids / residues / bonding_atoms) next to the
      staged PDBQTs so `scardock conf --prepared <prepared>` resolves the
      bonding-atom IDs, target residues and vendor IDs.
    Returns ([(name, pdbqt_path)], n_missing).
    """
    pdir = os.path.abspath(args.prepared)
    pdbqt_d = os.path.join(pdir, "pdbqt")
    if not os.path.isdir(pdbqt_d):
        raise FileNotFoundError(f"prepared DB {pdir} has no pdbqt/ subdirectory")
    names = sorted(f[:-6] for f in os.listdir(pdbqt_d)
                   if f.endswith(".pdbqt") and not f.startswith("_"))
    names = _apply_exclude(names, args)
    res_tok = getattr(args, "target_residue", None)
    if res_tok:
        resf = os.path.join(pdir, "residues.tsv")
        if os.path.exists(resf):
            keep = set()
            tok = res_tok.strip().upper()
            for ln in open(resf, errors="replace"):
                ln = ln.rstrip("\n")
                if not ln or ln.startswith("#") or ln.startswith("name\t"):
                    continue
                parts = ln.split("\t")
                if len(parts) >= 2 and parts[1] not in ("", "-"):
                    res = parts[1].upper()
                    if tok == res or res.startswith(tok) or tok.startswith(res[:3]):
                        keep.add(parts[0])
            n0 = len(names)
            names = [n for n in names if n in keep]
            print(f"[prepared] --target-residue {res_tok}: "
                  f"{len(names)}/{n0} ligand(s) docked")
        else:
            print(f"[prepared] WARN: --target-residue {res_tok} ignored "
                  f"(no residues.tsv in {pdir})")
    if not names:
        raise FileNotFoundError(f"no ligands matched in prepared DB {pdir}")
    staged = os.path.join(outdir, "staged_ligands")
    os.makedirs(staged, exist_ok=True)
    have, missing = [], []
    n_fixed = 0
    for n in names:
        dst = os.path.join(staged, n + ".pdbqt")
        src_f = os.path.join(pdbqt_d, n + ".pdbqt")
        if not os.path.exists(src_f):
            missing.append(n)
            continue
        if not os.path.exists(dst):
            os.symlink(os.path.abspath(src_f), dst)
        if fix_pdbqt_types(dst):       # Vina 1.1.2 type normalization (no-op if clean)
            n_fixed += 1
        have.append((n, dst))
    if n_fixed:
        print(f"[prepared] normalized AutoDock types in {n_fixed} ligand(s)",
              file=__import__("sys").stderr)
    # carry the prepared-DB metadata alongside the staged ligands
    staged_meta = os.path.join(staged, "prepared_db.txt")
    with open(staged_meta, "w") as fh:
        fh.write(pdir + "\n")
    for fn in ("vendor_ids.tsv", "residues.tsv", "bonding_atoms.tsv"):
        src = os.path.join(pdir, fn)
        dst = os.path.join(staged, fn)
        if os.path.exists(src) and not os.path.exists(dst):
            os.symlink(os.path.abspath(src), dst)
    # vendor_map.tsv-compatible alias (for `conf --vendor-file`)
    vm = os.path.join(staged, "vendor_map.tsv")
    vs = os.path.join(pdir, "vendor_ids.tsv")
    if os.path.exists(vs) and not os.path.exists(vm):
        os.symlink(os.path.abspath(vs), vm)
    return have, len(missing)


def stage_ligands(args, outdir: str):
    """Stage the ligand set for docking (names + PDBQT) and the vendor map.

    LIGAND INPUT: SMILES/CSV (--smiles, name column) and/or SDF (--sdf,
    single/multi-compound).  PDBQT source, per ligand name:
      1. --ligand-pdbqt-dir/NAME.pdbqt  (preferred; the 2023 prepared libs),
      2. converted from the SDF block (mk_prepare_ligand.py [2023 tool] with
         ADFR prepare_ligand as fallback) — requires a bond-carrying SDF.
    VENDOR: if --sdf is given, per-block vendor IDs are extracted (vendor
    keyword tables differ per supplier, e.g. <ID> for MCE, <IDNUMBER> for
    SPECS, <mcule ID> for Mcule, ...) and written to
    <outdir>/staged_ligands/vendor_map.tsv (name, keyword, vendor_id) for
    downstream `scardock conf --vendor-file`.
    Returns ([(name, pdbqt_path)], n_missing).
    """
    import re as _re
    import subprocess
    from . import vendor as _vendor

    names = []
    if getattr(args, "smiles", None) and os.path.exists(args.smiles):
        names = _load_smiles_names(args.smiles)
    sdf = getattr(args, "sdf", None)
    sdf_names: list = []
    if sdf and os.path.exists(sdf):
        if sdf.endswith(".gz"):
            import gzip
            stext = gzip.open(sdf, "rt", errors="replace").read()
        else:
            stext = open(sdf, errors="replace").read()
        for b in (x for x in stext.split("$$$$") if x.strip()):
            first = next((ln.strip() for ln in b.splitlines() if ln.strip()), "")
            if first:
                sdf_names.append(first)
    if not names:
        names = sdf_names
    if not names:
        raise ValueError("no ligand names (--smiles CSV or --sdf needed)")
    names = _apply_exclude(names, args)

    staged = os.path.join(outdir, "staged_ligands")
    os.makedirs(staged, exist_ok=True)
    have, missing = [], []
    for n in names:
        dst = os.path.join(staged, n + ".pdbqt")
        src_dir = getattr(args, "ligand_pdbqt_dir", None)
        src_f = os.path.join(src_dir, n + ".pdbqt") if src_dir else None
        if src_f and os.path.exists(src_f):
            if not os.path.exists(dst):
                os.symlink(os.path.abspath(src_f), dst)
            have.append((n, dst))
            continue
        if sdf and os.path.exists(sdf) and not os.path.exists(dst):
            block, bname = _sdf_block_by_name(sdf, n)
            if block is None:
                missing.append(n)
                continue
            work = os.path.join(staged, "_sdfconv_" + n)
            os.makedirs(work, exist_ok=True)
            blockf = os.path.join(work, (bname or n) + ".sdf")
            with open(blockf, "w") as fh:
                fh.write(block.strip() + "\n$$$$\n")
            ok = False
            candidates = []
            if os.path.exists(_MK_PREPARE[0]):
                candidates.append([os.path.join(os.path.dirname(_MK_PREPARE[0]), "python3"),
                                  _MK_PREPARE[0], "-i", blockf, "--multimol_outdir", work])
            if os.path.exists(_ADFR_PREPARE[0]):
                candidates.append([_ADFR_PREPARE[0], "-l", blockf,
                                   "-O", os.path.join(work, "conv.pdbqt"),
                                   "-A", "bonds_hydrogens"])
            for cmd in candidates:
                try:
                    r = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
                except (subprocess.TimeoutExpired, OSError):
                    continue
                if r.returncode == 0:
                    ok = True
                    break
            if not ok:
                missing.append(n)
                continue
            produced = [os.path.join(work, x) for x in os.listdir(work)
                        if x.endswith(".pdbqt")]
            if not produced:
                missing.append(n)
                continue
            prod = min(produced, key=os.path.getmtime)
            if os.path.abspath(prod) != os.path.abspath(dst):
                try:
                    import shutil
                    shutil.move(prod, dst)
                except OSError:
                    missing.append(n)
                    continue
            have.append((n, dst))
            continue
        if not os.path.exists(dst):
            missing.append(n)
            continue
        have.append((n, dst))

    if missing and not have:
        raise FileNotFoundError(
            "no ligands staged: provide --ligand-pdbqt-dir with matching NAME.pdbqt, "
            f"or a bond-carrying --sdf. Missing: {missing[:8]}{'...' if len(missing) > 8 else ''}")
    if missing:
        print(f"[stage] {len(missing)} ligand(s) unavailable (no PDBQT, SDF conversion "
              f"failed) -> skipped: {missing[:5]}{'...' if len(missing) > 5 else ''}",
              file=__import__("sys").stderr)

    # --- vendor IDs from the SDF (if any) ---
    if sdf and os.path.exists(sdf):
        vmap = _vendor.vendor_map_from_sdf(sdf, names=names)
        tsv = os.path.join(staged, "vendor_map.tsv")
        _vendor.write_vendor_tsv(vmap, tsv)
        if vmap:
            print(f"[stage] vendor IDs: {len(vmap)} ligand(s) -> {tsv}")
    return have, len(missing)


def run_docking_vina(args) -> int:
    """CPU AutoDock Vina 1.1.2 engine -- the original 2023 SCARdock protocol engine.

    Per-ligand runs (Vina 1.1.2 docks one ligand per call):
        vina --receptor R --ligand L --center_x..z --size_x..z
             --exhaustiveness E --num_modes N --energy_range R --seed S --out NAME_vina.pdbqt
    Defaults reproduce the SCARdock 2023 Vina screen
    (exhaustiveness=30, num_modes=20, energy_range=3, seed=42).
    """
    import subprocess
    import sys as _sys
    scar = _load_scar_dir(args.scar)
    center = list(args.box_center_override or scar["box"]["center"])
    size = [float(v) for v in (args.box_size_override or scar["box"]["size"])]
    rec = args.receptor_pdbqt
    if not rec:
        raise ValueError("--receptor-pdbqt is required for engine=vina")
    if not os.path.exists(rec):
        raise FileNotFoundError(rec)

    # --- sanitize receptor for Vina 1.1.2 ---
    # (a) drop non-ATOM headers ('@!VINA VERSION' / 'ROOT' written by the 1.2.0
    #     parser that 1.1.2 rejects); (b) normalize atom lines to standard PDB
    #     columns (some generators emit token layouts 1.1.2 cannot parse).
    def _atom_reformat(line):
        t = line.split()
        if t[0] not in ("ATOM", "HETATM") or len(t) < 13:
            return line
        (tag, serial, name, resn, chain, resseq,
         x, y, z, occ, bf, charge, typ) = t[:13]
        return (tag.ljust(6) + serial.rjust(5) + " " + name.rjust(4) + " "
                + resn[:3].rjust(3) + " " + (chain[:1] or " ") + " "
                + resseq.rjust(4) + " "
                + (" %8.3f %8.3f %8.3f" % (float(x), float(y), float(z)))
                + " " + occ.rjust(4) + " " + bf.rjust(4)
                + " " + ("%8.3f" % float(charge)) + " " + typ + "  \n")

    def _need_norm(l):
        toks = l.split()
        if len(toks) < 13:
            return False
        return len(l) > 16 and (l[11] != " " or l[16] != " ")

    rec_used = rec
    with open(rec, "r", errors="replace") as fh:
        rec_lines = fh.readlines()
    atom_ids = [i for i, l in enumerate(rec_lines)
                if l.lstrip().startswith(("ATOM", "HETATM"))]
    if atom_ids and (atom_ids[0] > 0 or
                     any(_need_norm(rec_lines[i]) for i in atom_ids[:5])):
        base = rec_lines[atom_ids[0] if atom_ids else 0:]
        keep = [l if not l.lstrip().startswith(("ATOM", "HETATM"))
                else _atom_reformat(l) for l in base]
        staged_dir = os.path.join(str(args.out), "staged_ligands")
        os.makedirs(staged_dir, exist_ok=True)
        rec_used = os.path.join(staged_dir, "receptor_sanitized.pdbqt")
        with open(rec_used, "w") as out:
            out.writelines(keep)
        print("[vina] receptor normalized: %d lines -> %s"
              % (len(keep), rec_used), file=_sys.stderr)
    vina = getattr(args, "vina_bin", None) or "vina"
    if getattr(args, "prepared", None):
        have, n_missing = _stage_prepared(args, args.out)
    else:
        have, n_missing = stage_ligands(args, args.out)
    outdir = os.path.join(args.out, "posix_out")
    os.makedirs(outdir, exist_ok=True)
    exhaust = int(getattr(args, "exhaustiveness", 30) or 30)
    th = int(getattr(args, "threads", 1) or 1)          # CPUs per ligand
    par = int(getattr(args, "ligand_parallel", 1) or 1)  # ligands in flight per job
    to_s = int(getattr(args, "ligand_timeout", 0) or 0)  # per-ligand timeout sec (0=off)

    def _dock_one(item):
        name, lpdbqt = item
        outp = os.path.join(outdir, name + "_out.pdbqt")  # 2023/Vina convention; analyze/compare expect *_out.pdbqt
        cmd = [vina,
               "--receptor", rec_used, "--ligand", lpdbqt,
               "--center_x", str(center[0]), "--center_y", str(center[1]),
               "--center_z", str(center[2]),
               "--size_x", str(size[0]), "--size_y", str(size[1]),
               "--size_z", str(size[2]),
               "--exhaustiveness", str(exhaust),
               "--num_modes", str(int(args.num_modes)),
               "--energy_range", str(args.energy_range),
               "--seed", str(args.seed),
               "--out", outp]
        if th > 1:
            cmd += [_vina_cpu_flag(vina), str(th)]
        try:
            r = subprocess.run(cmd, timeout=(to_s if to_s > 0 else None))
        except subprocess.TimeoutExpired:
            print(f"[vina] {name} TIMEOUT >{to_s}s -- skipped (pathologically slow ligand)",
                  file=_sys.stderr)
            return (name, "timeout")
        return (name, r.returncode)

    def _skip_done(item):
        name, lpdbqt = item
        if os.path.exists(os.path.join(outdir, name + "_out.pdbqt")):
            return True
        return False

    todo = [it for it in have if not _skip_done(it)]
    if have and not todo:
        print("[vina] all %d ligands already docked -> %s" % (len(have), outdir),
              file=_sys.stderr)
        return 0
    nfail = 0
    if par == 1:
        for name, lpdbqt in todo:
            print(f"[vina] {name} (box center {center}, size {size})", file=_sys.stderr)
            _, rc = _dock_one((name, lpdbqt))
            if rc != 0:
                print(f"[vina] {name} FAIL rc={rc}", file=_sys.stderr)
                nfail += 1
    else:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=par) as pool:
            for name, rc in pool.map(_dock_one, todo):
                if rc != 0:
                    print(f"[vina] {name} FAIL rc={rc}", file=_sys.stderr)
                    nfail += 1
    print(f"done. {len(have) - nfail}/{len(have)} ligands OK -> {outdir}")
    return 0 if nfail == 0 else 2



def _vina_cpu_flag(vina_bin):
    """Vina CLI flag for CPU count: 1.1.x = --cpu N; 1.2.x = --threads N (detected, cached)."""
    try:
        import subprocess, shutil
        exe = vina_bin if os.path.isabs(vina_bin) else (shutil.which(vina_bin) or vina_bin)
        out = subprocess.run([exe, "--help"], capture_output=True, text=True, timeout=15, check=False)
        blob = (out.stdout or "") + (out.stderr or "")
        if "--threads" in blob:
            return "--threads"
        return "--cpu"
    except Exception:
        return "--cpu"


def run_docking(args) -> int:
    eng = getattr(args, "engine", "api")
    if eng == "auto":
        from . import gpuengine
        eng = gpuengine.auto_engine(args)
        print(f"[engine] auto -> {eng}")
    if eng == "cli":
        return run_docking_cli(args)
    if eng == "gpu":
        from . import gpuengine
        return gpuengine.run_docking_gpu(args)
    if eng == "vina":
        if getattr(args, "run_mode", "local") == "slurm":
            return run_docking_vina_slurm(args)
        return run_docking_vina(args)
    from pocketvina import PocketConfig, PocketVinaConfig, PocketVinaGPU
    plist, pockets_dir, box = prepare_run(args.scar, args.smiles, args.out,
                                          args.box_center_override, args.box_size_override)
    config = PocketVinaConfig(
        protein_paths=plist,
        smiles_file=os.path.abspath(args.smiles),
        output_dir=os.path.abspath(args.out),
        output_format="atlas",
        pockets_dir=pockets_dir,
        pocket_config=PocketConfig(
            size_x=max(3, int(round(box["size"][0]))),
            size_y=max(3, int(round(box["size"][1]))),
            size_z=max(3, int(round(box["size"][2]))),
            thread=8000,
        ),
        num_modes=min(int(args.num_modes), 127),
        energy_range=float(args.energy_range),
        ligands_per_call=int(args.ligands_per_call),
        seed=int(args.seed) if args.seed not in (None, "random") else None,
        gpus=args.gpus,
        procs_per_gpu=str(args.procs_per_gpu),
        vram_per_proc_mib=6600,
    )
    pv = PocketVinaGPU(config)
    res = pv.execute_docking()
    if res:
        print(f"results: {res}")
    failures = getattr(pv, "failed_proteins", None)
    if failures:
        print("failed proteins:", failures)
    print("done.")
    return 0 if not failures else 2

def run_docking_vina_slurm(args) -> int:
    """Slurm variant (single-node cluster on biot, partition "work"): one
    sbatch script contains all per-ligand vina calls; submit, poll, report.
    NOTE: if nodes are DRAINED (see node state: sinfo / scontrol show node),
    the job stays PD - an admin must resume the node."""
    import glob
    import re as _re
    import subprocess
    import sys
    import time
    if not args.receptor_pdbqt:
        raise ValueError("--receptor-pdbqt is required for engine=vina")
    scars = _load_scar_dir(args.scar)
    center = list(args.box_center_override or scars["box"]["center"])
    size = [float(v) for v in (args.box_size_override or scars["box"]["size"])]
    vina = os.path.abspath(args.vina_bin or "vina")
    _out_root = os.path.abspath(args.out)
    have, n_missing = stage_ligands(args, args.out)
    outdir = os.path.join(_out_root, "posix_out")
    sdir = os.path.join(_out_root, "slurm")
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(sdir, exist_ok=True)
    exhaust = int(getattr(args, "exhaustiveness", 30) or 30)
    lines = [
        "#!/bin/bash",
        "#SBATCH --job-name=" + str(args.slurm_name),
        "#SBATCH --partition=" + str(args.slurm_partition),
        "#SBATCH --cpus-per-task=" + str(args.slurm_cpus),
        "#SBATCH --mem=" + str(args.slurm_memory),
        "#SBATCH --time=" + str(args.slurm_time),
        "#SBATCH --output=" + os.path.join(sdir, "dock_%j.out"),
        "set -u",
        "",
    ]
    for name, lpdbqt in have:
        outp = os.path.join(outdir, name + "_out.pdbqt")
        cmd = [vina,
               "--receptor", os.path.abspath(args.receptor_pdbqt),
               "--ligand", os.path.abspath(lpdbqt),
               "--center_x", str(center[0]), "--center_y", str(center[1]),
               "--center_z", str(center[2]),
               "--size_x", str(size[0]), "--size_y", str(size[1]),
               "--size_z", str(size[2]),
               "--exhaustiveness", str(exhaust),
               "--num_modes", str(int(args.num_modes)),
               "--energy_range", str(args.energy_range),
               "--seed", str(args.seed),
               "--out", outp]
        th = getattr(args, "threads", None)
        if th:
            cmd += [_vina_cpu_flag(vina), str(th)]
        lines.append(" ".join(cmd) + ' || echo "[vina] ' + name + ' FAIL rc=$?"')
    lines.append('echo "[slurm] vina calls issued: ' + str(len(have)) + '"')
    sscript = os.path.join(sdir, "dock.slurm")
    with open(sscript, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    os.chmod(sscript, 0o755)
    r = subprocess.run(["sbatch", sscript], capture_output=True, text=True)
    if r.returncode != 0 or not r.stdout.strip():
        sys.stderr.write((r.stdout or "") + (r.stderr or "") + "\n")
        raise RuntimeError("sbatch failed; is Slurm available for this user?")
    job = r.stdout.strip().split()[-1]
    print("[slurm] submitted job %s (script: %s); polling..." % (job, sscript),
          file=sys.stderr)
    finished = False
    t0 = time.time()
    while time.time() - t0 < max(1, args.slurm_wait):
        stq = subprocess.run(["squeue", "--job", job], capture_output=True,
                            text=True).stdout
        if job not in stq:          # left the queue -> completed/failed/cancelled
            finished = True
            break
        time.sleep(15)
    if not finished:
        q = subprocess.run(["squeue"], capture_output=True, text=True).stdout
        sys.stderr.write(q + "\n[slurm] TIMEOUT after %ss waiting for job %s"
                         % (args.slurm_wait, job) + "\n")
        if _re.search(r"DOWN|DRAIN|UnavailableNodes", q, _re.I):
            sys.stderr.write(
                "[slurm] node(s) appear DOWN/DRAINED/unavailable. Admin fix (needs root):\n"
                "  scontrol update nodename=<node> state=RESUME reason=\n"
                "Local run still works: re-run with --run-mode local.\n")
        return 3
    done = len([p for p in glob.glob(os.path.join(outdir, "*_out.pdbqt"))])
    print(f"done. {done}/{len(have)} ligands OK -> {outdir} (slurm job {job})")
    return 0 if done == len(have) else 2
