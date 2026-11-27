"""scar-dock command line interface."""
from __future__ import annotations

import argparse
import json
import os
import sys

try:
    from . import __version__ as _PKG_VERSION
except Exception:          # pragma: no cover - direct-script fallback
    _PKG_VERSION = "2.0.1"
__version__ = _PKG_VERSION


def _load_scar_dir(scar_dir: str) -> dict:
    p = os.path.join(scar_dir, "scar.json")
    with open(p) as f:
        return json.load(f)


def cmd_scarify(args):
    from .scar import ResidueSpec, ScarSite, build_scar, clean_pdb, fetch_pdb, resolve_bond_atom
    # flag aliases: --scar-site (new) / --resseq (legacy); --bonding-atom-xyz (new) / --ref-xyz (legacy)
    resseq = args.scar_site if args.scar_site is not None else (args.resseq_alias or 68)
    ref_xyz = args.bonding_atom_xyz if args.bonding_atom_xyz else args.ref_xyz_alias

    # --- source: auto-download, user file, or pre-prepared PDB ---
    if args.scar_pdb:
        if not ref_xyz:
            print("error: --scar-pdb needs --bonding-atom-xyz (bonding atom coords)", file=sys.stderr)
            return 2
        scar = {
            "program": "scar-dock-gpu", "version": _PKG_VERSION,
            "scar_pdb": os.path.abspath(args.scar_pdb),
            "action": "preexisting",
            "note": "SCAR structure taken as-is (e.g. prepared by PyMOL); "
                    "bonding-atom coords supplied with --bonding-atom-xyz",
            "ref_atom": {"name": args.bond_atom or "REF",
                          "coords": [ref_xyz[0], ref_xyz[1], ref_xyz[2]]},
            "box": {"center": list(args.center or ref_xyz),
                    "size": list(args.size or [20.0, 20.0, 20.0])},
        }
        os.makedirs(args.out_dir, exist_ok=True)
        with open(os.path.join(args.out_dir, "scar.json"), "w") as f:
            json.dump(scar, f, indent=1)
        print(json.dumps(scar, indent=1))
        return 0

    if args.pdb_id:
        raw = fetch_pdb(args.pdb_id, os.path.dirname(os.path.abspath(args.out_dir)))
    elif args.wt_pdb:
        raw = args.wt_pdb
        head = open(raw, "rb").read(2000).decode("utf-8", "replace")
        first = next((ln.strip() for ln in head.splitlines() if ln.strip()), "")
        if first.startswith("data_"):
            print("error: --wt-pdb %s is mmCIF, not PDB. SCARdock takes PDB "
                  "input: convert first (e.g. `obabel -i cif -o pdb %s`, or "
                  "https://github.com/JMB-Scripts/CIF-to-PDB) and pass the PDB."
                  % (raw, raw), file=sys.stderr)
            return 2
    else:
        print("error: choose --pdb-id (auto-download) or --wt-pdb (file)", file=sys.stderr)
        return 2
    if not os.path.exists(raw):
        print("error: PDB not found: %s" % raw, file=sys.stderr)
        return 2

    # --- chain ids: one or more, default A ---
    chains = []
    for c in (args.chain or ["A"]):
        chains.extend([x for x in str(c).split(",") if x.strip()])
    chains = [x.strip().upper() for x in chains] or ["A"]

    # --- residue identity: default = 3-letter name at the given residue ID ---
    if args.resname:
        resname = args.resname.upper()
    else:
        from .scar import read_pdb_atoms
        _pre, atoms, _foot = read_pdb_atoms(raw)
        cands = [a for a in atoms
                 if int(a.get("resseq", 0)) == int(resseq)
                 and (a.get("chain") or "").upper() in chains]
        if not cands:
            print("error: residue ID %s not found in chain(s) %s of %s "
                  "(pass --resname/--scar-site to override)" % (resseq, chains, raw),
                  file=sys.stderr)
            return 2
        resname = (cands[0].get("resname") or "UNK").upper()
        print("[scar] covalent residue (SCAR site): %s (%s%s)"
              % (resname, cands[0].get("chain"), resseq))

    # --- bonding atom: explicit > residue default (PYR->C2, CYS->SG, ...) ---
    bond_atom = resolve_bond_atom(resname, args.bond_atom)
    print("[scar] bonding atom: %s (residue %s)" % (bond_atom, resname))

    # --- clean raw PDB: keep chains; drop waters/H/other HETATM ---
    os.makedirs(args.out_dir, exist_ok=True)
    wt, stats = clean_pdb(raw, chains, keep_resname=resname,
                          keep_resseq=int(resseq), keep_het=args.keep_het,
                          dest=os.path.join(args.out_dir, "wt_clean.pdb"))
    print("[scar] cleaned PDB -> %s (kept=%d, water=-%d, H=-%d, HETATM(-covalent-res)=-%d, "
          "otherchain=-%d)" % (wt, stats["kept"], stats["water"], stats["h"],
                               stats["het"], stats["otherchain"]))
    if stats["kept"] == 0:
        print("error: cleaning kept 0 atoms - check --chain/--resseq", file=sys.stderr)
        return 2

    site = ScarSite(
        wt_pdb=wt,
        residue=ResidueSpec(resname, chains[0], int(resseq), args.insert or ""),
        bond_atom=bond_atom,
        action=args.action,
        ref_coords=tuple(ref_xyz) if ref_xyz else (),
        box_center=tuple(args.center) if args.center else (),
        box_size=tuple(args.size) if args.size else (20.0, 20.0, 20.0),
        out_dir=args.out_dir,
    )
    scar = build_scar(site)

    # --- defaults: box center = bonding atom (ref) coords; size 20x20x20 ---
    ref = (scar.get("ref_atom") or {}).get("coords")
    if not args.center and ref:
        scar["box"]["center"] = [float(v) for v in ref]
    scar["box"]["size"] = [float(v) for v in (args.size or [20.0, 20.0, 20.0])]
    scar["chains"] = chains
    scar["pdb_source"] = ("pdb_id:" + args.pdb_id) if args.pdb_id else ("file:" + os.path.abspath(raw))
    scar["residue_spec"] = {"resname": resname, "chain": chains[0],
                            "resseq": int(resseq), "bond_atom": bond_atom}
    os.makedirs(args.out_dir, exist_ok=True)
    with open(os.path.join(args.out_dir, "scar.json"), "w") as f:
        json.dump(scar, f, indent=1)
    print(json.dumps(scar, indent=1))
    return 0

def cmd_receptor(args):
    from .receptor import run_receptor
    try:
        out = run_receptor(args.scar, out=args.out, bin_path=args.bin,
                           extra=(args.extra or None), verbose=True)
    except (FileNotFoundError, RuntimeError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    print(f"[receptor] done: {out}")
    print("[receptor] next: scardock dock --scar %s --receptor-pdbqt %s --prepared <db> ..."
          % (args.scar, out))
    return 0


def cmd_library(args):
    from .library import from_pdbqt_dir, from_sdf
    from .library import from_sdf_dir
    # --- OPTION 2: processed warhead library classified by target residue ---
    if getattr(args, "warheads", None) is not None:
        import scardock_gpu.library as _lib
        from .library import select_warheads
        wcsv = args.warheads
        if wcsv == "package":
            wcsv = os.path.join(os.path.dirname(os.path.abspath(_lib.__file__)),
                                "data", "warheads_v5.csv")
            if not os.path.exists(wcsv):
                print("error: this build does not bundle the warhead table CSV (2.0.1+). "
                      "Automatic warhead matching in dbprep is unaffected; to export a "
                      "table, provide your own: --warheads <file.csv>", file=sys.stderr)
                return 2
        if not args.target_residue:
            print("error: --warheads needs --target-residue (e.g. PYR or CYS)", file=sys.stderr)
            return 2
        rows = select_warheads(wcsv, args.target_residue)
        with open(args.out, "w") as fh:
            fh.write("number,smarts,version,target_residue,target_element\n")
            for r in rows:
                fh.write("%s,%s,%s,%s,%s\n" % (r["number"], r["smarts"], r["version"],
                                                r["residue"], r["element"]))
        print("wrote %d warheads for residue %s (element %s) from %s to %s"
              % (len(rows), args.target_residue.upper(),
                 rows[0]["element"] if rows else "?", wcsv, args.out))
        return 0
    # --- OPTION 1: user's local combinatory SDF/SMILES library ---
    if args.sdf:
        rows = from_sdf(args.sdf, args.out)
    elif args.sdf_dir:
        rows = from_sdf_dir(args.sdf_dir, args.out, skip=sorted(set(args.skip)))
    elif args.pdbqt_dir:
        rows = from_pdbqt_dir(args.pdbqt_dir, args.out)
    elif args.prepared_lib or args.warhead_list or args.warhead_nums:
        from .library import prepared_ligand_set
        rows, libroot = prepared_ligand_set(
            prepared_lib=args.prepared_lib,
            warhead_list=args.warhead_list, warhead_nums=args.warhead_nums,
            max_n=getattr(args, "max_ligands", 0) or 0,
            out_csv=args.out)
        print(f"prepared library: {libroot}")
    else:
        print("error: need --sdf / --sdf-dir / --pdbqt-dir (option 1) "
              "or --warheads --target-residue (option 2)", file=sys.stderr)
        return 2
    print(f"wrote {len(rows)} ligands to {args.out}")
    return 0


def _default_out_dir(args, fallback_stem="run"):
    """v0.4.2: dock/conf results are TARGET-SPECIFIC (unlike the prepared
    dataset, which is target-agnostic).  When `--out` is not given, results
    go to  <PDB-ID>_<YYYYmmdd_HHMMSS>/  in the current directory.
    PDB-ID = the scar.json pdb_id (when run via scarify --pdb-id), else the
    scar dir name, else the receptor PDBQT file name."""
    from datetime import datetime
    token = None
    scar = getattr(args, "scar", None)
    if scar:
        try:
            src = json.loads(open(os.path.join(scar, "scar.json")).read()).get("pdb_source", "")
            if isinstance(src, str) and src.startswith("pdb_id:"):
                token = src.split(":", 1)[1].strip()
        except Exception:
            pass
        if not token:
            token = os.path.basename(os.path.normpath(scar))
    if not token:
        rec = getattr(args, "receptor_pdbqt", None)
        if rec:
            token = os.path.splitext(os.path.basename(rec))[0]
    bad = set('<>"|?*\\/: ')
    token = "".join("_" if c in bad else c for c in (token or fallback_stem))
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    d = os.path.join(os.getcwd(), f"{token}_{stamp}")
    print(f"[dock] --out not given: results will be saved to {d} "
          f"(PDB-ID + timestamp; override with --out)")
    return d


def cmd_dock(args):
    # v0.4.2: default results dir = <PDB-ID>_<timestamp>/ (target-specific)
    if not getattr(args, "out", None):
        args.out = _default_out_dir(args, "run")
    # ligand name source required
    if (not getattr(args, "smiles", None) and not getattr(args, "sdf", None)
            and not getattr(args, "prepared", None)):
        print("error: ligand input needed: --smiles (name CSV), --sdf (SDF file), "
              "--prepared (prepared DB dir), or --ligand-pdbqt-dir with --smiles",
              file=sys.stderr)
        return 2
    # If a P2Rank site record (--box-json) is given, lift its center/size into
    # the box overrides that dock.py already consumes (keeps dock.py clean).
    if getattr(args, "box_json", None):
        with open(os.path.abspath(args.box_json)) as f:
            site = json.load(f)
        args.box_center_override = [float(v) for v in site["center"]]
        args.box_size_override = [float(v) for v in site["size"]]
        print("[dock] box from %s (pocket=%s rank=%s): center=%s size=%s"
              % (args.box_json, site.get("pocket"), site.get("rank"),
                 args.box_center_override, args.box_size_override))
    # v0.4.3: Vina 30x30x30 guidance — as soon as the final box size is known,
    # warn (stdout+stderr) if ANY dimension > 30 A (== 30 A -> milder advisory).
    # Resolution order: --box-size-override / --box-json (folded into override
    # above) > scar.json box.
    try:
        _box = None
        if getattr(args, "box_size_override", None):
            _box = list(args.box_size_override)
        else:
            _sj = os.path.abspath(os.path.join(args.scar or "", "scar.json"))
            if _sj and os.path.isfile(_sj):
                _box = list(json.load(open(_sj)).get("box", {}).get("size") or [])
        if _box:
            from .sites030 import warn_box_size_30
            warn_box_size_30(_box, tag="dock")
    except Exception as _e:  # the box check must never break the dock itself
        print("[dock] WARN box-size check skipped: %s" % _e, file=sys.stderr)
    from .dock import run_docking
    return run_docking(args)


def cmd_sites(args):
    from .sites030 import run_sites
    # resolve flags: new names win, legacy aliases still work
    scar_site = args.scar_site or args.residue_alias
    residues = []
    for grp in (args.residues or []):
        residues.extend(x for x in str(grp).split(",") if x.strip())
    if args.residue_alias:
        residues = residues or []          # --residue == scar-site (legacy)
    # ref (covalent bonding atom) source: --bonding-atom-xyz/--ref-xyz > --scar scar.json > structure lookup
    ref = args.bonding_atom_xyz or args.ref_xyz_alias
    ref = tuple(float(v) for v in ref) if ref else None
    scar_ref = None
    if args.scar:
        try:
            with open(os.path.join(args.scar, "scar.json")) as f:
                rec = json.load(f)
                c = rec.get("ref_atom", {}).get("coords")
                if c and len(c) == 3:
                    scar_ref = tuple(float(v) for v in c)
                    if not ref:
                        ref = scar_ref
                        print(f"[sites] covalent bonding atom from {args.scar}/scar.json: {ref}")
                if not scar_site:
                    rs = rec.get("residue_spec") or rec.get("residue") or {}
                    if rs.get("chain") and rs.get("resseq"):
                        scar_site = f"{rs['chain'].upper()}_{rs['resseq']}"
                        print(f"[sites] --scar-site from scar.json: {scar_site}")
        except (OSError, json.JSONDecodeError) as e:
            print(f"[sites] WARN could not read {args.scar}/scar.json: {e}",
                  file=sys.stderr)
    res = run_sites(
        protein=args.protein,
        out_dir=args.out,
        p2rank_root=args.p2rank,
        java=args.java,
        top_n=args.top,
        probability=args.min_prob,
        pad=args.pad,
        max_radius=args.max_radius,
        ref_xyz=ref,
        scar_site=scar_site,
        residues=residues,
        bond_atom=getattr(args, "bond_atom", None),
    )
    print(json.dumps(res, indent=2))
    print("\nsite box (Ang): center=%s size=%s  pocket=%s (rank %d)"
          % (res["center"], res["size"], res["pocket"], res["rank"]))
    if scar_site:
        print("scar-site %s covered%s  (site dist %s A)"
              % (scar_site,
                 " [EXPANDED %s]" % res.get("expanded") if res.get("expanded") else "",
                 res.get("site_distance_A")))
    if ref:
        print("covalent bonding atom IN box at %s (distance drives the extent)" % (list(ref),))
    print("box record: %s  (all pockets: %s)" % (res["box_json"], res["sites_csv"]))
    return 0


def cmd_analyze(args):
    from .analyze import run_analysis
    return run_analysis(args)


def build_parser():
    p = argparse.ArgumentParser(prog="scardock",
                                description="SCARdock: SCAR covalent-target screening "
                                "(CPU Vina engine + SCARdock-gpu engine)")
    p.add_argument("--version", action="version", version=f"SCARdock {__version__}")
    sub = p.add_subparsers(dest="cmd")

    d = sub.add_parser("scarify", help="build the SCAR structure + site record")
    src = d.add_mutually_exclusive_group()
    src.add_argument("--pdb-id", default=None,
                     help="RCSB PDB id: auto-download (e.g. 3DZ5)")
    src.add_argument("--wt-pdb", default=None,
                     help="LOCAL wild-type / raw protein PDB file (user upload): "
                          "always read straight from this file, NEVER from RCSB "
                          "(no download) — use this when the PDB is already on "
                          "disk, e.g. the shipped examples/adometdc/3DZ5.pdb")
    d.add_argument("--scar-pdb", default=None,
                   help="pre-prepared SCAR PDB (mutated already); use with "
                        "--bonding-atom-xyz to record the covalent bonding atom")
    d.add_argument("--chain", action="append", default=None, metavar="ID",
                   help="ONE OR MORE chains kept in the receptor: repeat the flag or "
                        "comma-separate (e.g. '--chain A B' or '--chain A,B'; "
                        "default A). Multi-chain examples: AdoMetDC dimer A+B.")
    d.add_argument("--scar-site", type=int, default=None, metavar="SEQID",
                   help="covalent residue ID (the SCAR site), e.g. 68 for a Pyr-68 site; "
                        "default 68 = AdoMetDC PYR")
    d.add_argument("--resseq", type=int, default=None, dest="resseq_alias",
                   help=argparse.SUPPRESS)  # legacy alias of --scar-site
    d.add_argument("--resname", default=None,
                   help="residue identity; default: 3-letter name at --scar-site in "
                        "the PDB (e.g. PYR for AdoMetDC, CYS for regular targets)")
    d.add_argument("--insert", default="",
                   help="PDB insertion code if the site residue carries one "
                        "(e.g. residue '241A' in the PDB -> --scar-site 241 --insert A)")
    d.add_argument("--bond-atom", default=None,
                   help="bonding atom name; default by residue: PYR->C2 (carbon; O leaves "
                        "at bonding), CYS->SG, SER->OG, THR->OG1, HIS->NE2, GLU->OE1, ASP->OD1")
    d.add_argument("--bonding-atom-xyz", nargs=3, type=float, default=None,
                   help="OPTIONAL explicit bonding-atom coordinates; "
                        "default: look up the bonding atom in the PDB")
    d.add_argument("--ref-xyz", nargs=3, type=float, default=None, dest="ref_xyz_alias",
                   help=argparse.SUPPRESS)  # legacy alias of --bonding-atom-xyz
    d.add_argument("--action", choices=["auto", "to_gly", "delete"], default="auto",
                   help="SCAR edit at the covalent residue (default auto)")
    d.add_argument("--center", nargs=3, type=float, default=None,
                   help="docking box center (default: bonding atom coordinates)")
    d.add_argument("--size", nargs=3, type=float, default=None,
                   help="docking box size in A (default 20 20 20; Vina 1.1 grid 0.375 A; "
                        "Vina 1.2 grid 1.0 A)")
    d.add_argument("--keep-het", action="store_true",
                   help="keep ALL HETATM in selected chains (metals, cofactors); "
                        "default: drop HETATM except the covalent residue")
    d.add_argument("--out-dir", default="scar")
    d.set_defaults(func=cmd_scarify)

    r = sub.add_parser("receptor", help="prepare receptor.pdbqt from a scarify dir "
                                        "(ADFRsuite prepare_receptor or MGLTools fallback)")
    r.add_argument("--scar", required=True, metavar="DIR",
                   help="scarify output dir (contains wt_clean.pdb + scar.json)")
    r.add_argument("--out", default=None,
                   help="output PDBQT (default <scar-dir>/receptor.pdbqt)")
    r.add_argument("--bin", default=None, metavar="PATH",
                   help="force a backend binary: ADFR prepare_receptor, or a "
                        "MGLTools prepare_receptor4.py")
    r.add_argument("--extra", nargs="*", default=None,
                   help="extra backend flags appended to the standard recipe "
                        "(e.g. '--p Zn' to keep metal charges)")
    r.set_defaults(func=cmd_receptor)

    l = sub.add_parser("library", help="prepare ligand library: option 1 local SDF/SMILES, option 2 warhead library")
    l.add_argument("--warheads", nargs="?", const="package", default=None, metavar="CSV",
                   help="OPTION 2: processed warhead library CSV ('package' = bundled table, when shipped); "
                        "use with --target-residue")
    l.add_argument("--target-residue", default=None,
                   help="covalent residue for warhead selection (PYR, CYS, ...)")
    l.add_argument("--sdf", help="OPTION 1: library SDF / sdf.gz (user file)")
    l.add_argument("--sdf-dir", help="dir of per-ligand SDF files (one row per file)")
    l.add_argument("--skip", action="append", default=[],
                   help="skip files whose name contains this substring (repeatable)")
    l.add_argument("--pdbqt-dir", help="dir of PDBQT ligands (e.g. 003_predock_pdbqt)")
    l.add_argument("--out", default="ligands.csv")
    l.add_argument("--prepared-lib", default=None, metavar="DIR",
                   help="OPTION 3: prepared warhead library root containing "
                        "003_predock_pdbqt + <Res>.warheads.list "
                        "(e.g. .../Specs_SC_10mg_Mar2023.v5_warheads); "
                        "auto-discovered under 0_shared_resource when omitted")
    l.add_argument("--warhead-list", default=None, metavar="RES_OR_FILE",
                   help="residue name (Pyr/Cys/Glu/...) or path to a *.warheads.list; "
                        "selects ligands curated for that covalent residue")
    l.add_argument("--warhead-nums", default=None, metavar="N[,N...]",
                   help="warhead numbers to screen (from the warhead table), "
                        "e.g. 48,50,52; 'all' = every number present")
    l.add_argument("--max-ligands", type=int, default=0,
                   help="limit number of prepared ligands selected (0 = all)")
    l.set_defaults(func=cmd_library)

    s = sub.add_parser("sites",
                       help="define the docking box from P2Rank (PocketVina 0.3.0) "
                            "site predictions. COVALENT RULE: the pocket MUST cover "
                            "--scar-site (the covalent residue, e.g. A_241); if no "
                            "predicted pocket contains it, the CLOSEST pocket is "
                            "taken and EXPANDED to include it (warning + recorded); "
                            "pocket-to-site distance is checked (far = wrong pocket)")
    s.add_argument("--protein", required=True,
                   help="protein structure (PDB/PDBQT) — e.g. the SCAR PDB")
    s.add_argument("--p2rank", default=None,
                   help="P2Rank install root (dir with prank + bin/p2rank.jar); "
                        "default: ~/.cache/pocketvina/p2rank-* (install: pocketvina setup p2rank)")
    s.add_argument("--java", default=None, help="java binary (default: $PATH / /usr/bin/java)")
    s.add_argument("--top", type=int, default=5,
                   help="YES: consider the top N ranked pockets (default 5); the "
                        "chosen pocket is then the one covering the site/residues "
                        "(or nearest + expanded), NOT blindly rank 1")
    s.add_argument("--scar-site", default=None, metavar="CHAIN_SEQ",
                   help="the COVALENT residue, e.g. A_68 for a Pyr-68 site. "
                        "The selected pocket must include it (else nearest pocket "
                        "is expanded to include it, with a distance warning)")
    s.add_argument("--residues", action="append", default=None, metavar="CHAIN_SEQ",
                   help="OTHER residue(s) to force into the pocket definition "
                        "(repeatable or comma-separated; the pocket is expanded "
                        "to include any that are missing)")
    s.add_argument("--bond-atom", default=None, metavar="NAME",
                   help="bonding-atom name of the SCAR-site residue (default from "
                        "residue type: CYS->SG, PYR->C2, ...) when looking up its "
                        "coordinates in the structure")
    s.add_argument("--residue", default=None, dest="residue_alias", metavar="CHAIN_SEQ",
                   help=argparse.SUPPRESS)  # legacy alias of --scar-site
    s.add_argument("--min-prob", type=float, default=0.0,
                   help="minimum P2Rank probability for rank-based selection (default 0)")
    s.add_argument("--pad", type=float, default=2.0,
                   help="Ang padding around the pocket residue C-alpha cloud (default 2.0)")
    s.add_argument("--max-radius", type=float, default=8.0,
                   help="Ang; only pocket residues within this radius of the site "
                        "anchor count toward the box extent (default 8.0)")
    s.add_argument("--bonding-atom-xyz", nargs=3, type=float, default=None,
                   help="covalent residue BONDING atom coords (e.g. Cys SG / PYR C2); "
                        "ALWAYS included in the box and its distance to the site "
                        "center sets the per-axis extent (default: looked up at "
                        "--scar-site in the structure, or from --scar scar.json)")
    s.add_argument("--ref-xyz", nargs=3, type=float, default=None, dest="ref_xyz_alias",
                   help=argparse.SUPPRESS)  # legacy alias of --bonding-atom-xyz
    s.add_argument("--scar", default=None,
                   help="scar dir with scar.json (canonical source: ref_atom.coords "
                        "= the covalent bonding atom; and residue identity for --scar-site)")
    s.add_argument("--out", default="sites", help="output dir (default: sites/)")
    s.set_defaults(func=cmd_sites)

    k = sub.add_parser("dock", help="docking: CPU Vina (SCARdock) or SCARdock-gpu engine")
    k.add_argument("--scar", required=True, help="scar dir (scar.json + scar.pdb)")
    k.add_argument("--smiles", default=None, metavar="CSV",
                   help="ligand list CSV (name column required; SMILES optional when "
                        "PDBQT is available). LIGAND INPUT = SMILES/CSV, SDF, or a "
                        "PDBQT dir; at least one name source is needed")
    k.add_argument("--sdf", default=None, metavar="FILE",
                   help="SDF / sdf.gz ligand file (single OR multi-compound). "
                        "Each block = one ligand (name = block name). PDBQT is "
                        "used from --ligand-pdbqt-dir when a matching NAME.pdbqt "
                        "exists, otherwise the SDF is converted (bonds + H + "
                        "charges) automatically")
    k.add_argument("--out", default=None,
                   help="results dir (default when omitted: <PDB-ID>_<YYYYmmdd_HHMMSS>/ "
                        "in the current directory — dock/conf results are target-specific, "
                        "so each run gets its own PDB-ID + timestamp dir)")
    k.add_argument("--engine", choices=["auto", "vina", "gpu", "api", "cli"], default="auto",
                   help="auto (default) = SCARdock-gpu if its backend binary + grid maps are "
                        "available, else CPU Vina; vina = CPU AutoDock Vina (original 2023 "
                        "protocol); gpu = SCARdock-gpu (AutoDock-GPU v1.6 backend, needs "
                        "grid maps); api/cli = legacy PocketVina paths")
    k.add_argument("--gpu-bin", default=None,
                   help="[gpu] SCARdock-gpu backend binary (AutoDock-GPU v1.6 for YOUR GPU arch; "
                        "or env SCARDOCK_GPU_BIN)")
    k.add_argument("--gridfld", default=None,
                   help="[gpu] grid maps .fld (AutoDock-4 maps: affinity + electrostatics + "
                        "desolvation; or env SCARDOCK_GRIDFLD). Box = the box of the maps "
                        "(must match scar.json).")
    k.add_argument("--gpu-idx", type=int, default=1,
                   help="[gpu] GPU device number (1-based; default 1; if a GPU is "
                        "unavailable/broken, try another index)")
    k.add_argument("--runs", type=int, default=5,
                   help="[gpu] # independent LGA runs per ligand (default 5)")
    k.add_argument("--evs", type=int, default=300000,
                   help="[gpu] max score evaluations per run (default 300000)")
    k.add_argument("--seeds", default="42,25,46",
                   help="[gpu] up to three comma-separated random seeds (default '42,25,46')")
    k.add_argument("--gpus", default="all", help='"all", "0", "0,1,2" or a UUID')
    k.add_argument("--procs-per-gpu", default="auto")
    k.add_argument("--num-modes", type=int, default=20)
    k.add_argument("--energy-range", type=float, default=3.0,
                   help="kcal/mol above best pose (original protocol: 3)")
    k.add_argument("--ligands-per-call", type=int, default=100)
    k.add_argument("--seed", default=42)
    k.add_argument("--box-size-override", nargs=3, type=float, default=None)
    k.add_argument("--box-center-override", nargs=3, type=float, default=None)
    k.add_argument("--box-json", default=None,
                   help="site-record JSON (e.g. from `scardock sites`: sites/site_box.json "
                        "with center + size in Ang) — overrides scar.json's box; "
                        "the P2Rank-defined box")
    k.add_argument("--batch-size", type=int, default=None, help="files format only")
    k.add_argument("--engine-legacy", choices=["api", "cli", "vina"], default=None,
                   help="(removed) use --engine")
    k.add_argument("--receptor-pdbqt", default=None,
                   help="[vina|gpu] receptor PDBQT (e.g. ADFR-prepared; required for vina; "
                        "for gpu it must match the maps' #MACROMOLECULE name)")
    k.add_argument("--ligand-pdbqt-dir", default=None,
                   help="[vina|gpu] dir with NAME.pdbqt + NAME.pdbqt.conf for each ligand name "
                        "in the smiles CSV")
    k.add_argument("--prepared", default=None, metavar="DIR",
                   help="2.0: PREPARED DATABASE dir (output of `scardock dbprep`): "
                        "uses DIR/pdbqt/* as the ligand PDBQTs (NAME.pdbqt each) and stages "
                        "DIR/{vendor_ids,residues,bonding_atoms}.tsv for `scardock conf "
                        "--prepared DIR` (vendor-ID, target residue, bonding-atom IDs)")
    k.add_argument("--target-residue", default=None, metavar="RES",
                   help="2.0: dock ONLY the prepared ligands whose target-residue list "
                        "contains this residue (e.g. CYS / CYS241). No effect without "
                        "--prepared or a residues.tsv")
    k.add_argument("--thread", type=int, default=8000, help="[api/cli] GPU lanes (engine minimum 1000)")
    k.add_argument("--vina-bin", default=None,
                   help="[vina] path to AutoDock Vina 1.1.2 binary (default: 'vina' on PATH)")
    k.add_argument("--exhaustiveness", type=int, default=30,
                   help="[vina] Vina exhaustiveness (2023 protocol: 30)")
    k.add_argument("--exclude", default=None, metavar="NAMES",
                   help="v0.4.3: ligand names to EXCLUDE from the dock set "
                        "(comma or space separated). e.g. the AdoMetDC "
                        "covalent test excludes its non-covalent entries: "
                        "3H0V_M2T,3H0W_N8M,1I7C_MGBG,nsc354961")
    k.add_argument("--run-mode", choices=["local", "slurm"], default="local",
                   help="run on this machine (default) or submit a Slurm batch job")
    k.add_argument("--slurm-partition", default="work")
    k.add_argument("--slurm-cpus", type=int, default=16, help="Slurm --cpus-per-task")
    k.add_argument("--slurm-time", default="02:00:00", help="Slurm --time HH:MM:SS")
    k.add_argument("--slurm-memory", default="16G", help="Slurm --mem")
    k.add_argument("--slurm-name", default="scardock", help="Slurm --job-name")
    k.add_argument("--slurm-wait", type=int, default=7200,
                   help="max seconds to wait for the Slurm job (default 7200)")
    k.add_argument("--threads", type=int, default=None,
                   help="[vina] CPUs per ligand via vina --cpu N (1.1.2) / --threads N (1.2.x). "
                        "1 (default) = engine default: Vina 1.1.2 forks one worker process per "
                        "available core (this is the validated baseline behavior). "
                        ">1 = pass an explicit CPU cap to Vina.")
    k.add_argument("--ligand-parallel", type=int, default=1, dest="ligand_parallel",
                   help="[vina] dock N ligands concurrently within this job "
                        "(total parallel ligands = jobs x N x their CPU count should fit the node); "
                        "default 1 = sequential per job")
    k.add_argument("--ligand-timeout", type=int, default=0, dest="ligand_timeout",
                   help="per-ligand wall-clock timeout in seconds (all engines; "
                        "0 = unlimited, default). A timed-out ligand is recorded as a "
                        "failure and the run continues -- protects long runs from "
                        "pathologically slow ligands.")
    k.set_defaults(func=cmd_dock)

    a = sub.add_parser("analyze", help="bonding-atom distances + score/distance filters")
    a.add_argument("--results", default=None, help="PocketVina atlas results dir (api runs)")
    a.add_argument("--pose-dir", default=None, help="dir of multi-model PDBQT pose files (cli/2023 runs; NAME[...].pdbqt per ligand)")
    a.add_argument("--scar", required=True, help="scar dir (ref atom + protein id)")
    a.add_argument("--smiles", required=True, help="same smiles CSV used for docking")
    a.add_argument("--out", default="analysis")
    a.add_argument("--kd-limit", type=float, default=-8.0)
    a.add_argument("--ad-limit", type=float, default=-0.28)
    a.add_argument("--score-thr", type=float, default=-8.5)
    a.add_argument("--dist-thr", type=float, default=3.5,
                   help="max bonding-atom distance (A); default 3.5 in v0.4.3 (2023 was 3.0)")
    a.add_argument("--top-n", type=int, default=10,
                   help="top poses inspected per ligand in stage 2")
    a.add_argument("--ref", default=None, metavar="NAME_OR_FILE",
                   help="REFERENCE LIGAND (name in pose dir, or .pdb/.sdf/.pdbqt): its best "
                        "SCORE and its AFFINITY DENSITY (score/heavy atoms) become the "
                        "reference values for the filters - screen 'better than reference'. "
                        "Engine-independent: works with ANY scoring function (Vina or "
                        "SCARdock-gpu), because the reference was docked with the same "
                        "engine. The bonding-atom distance cutoff is unaffected (geometric).")
    a.add_argument("--ref-score-margin", type=float, default=0.0,
                   help="[ref] +kcal/mol relaxation on the score reference (0 = at-least-as-good "
                        "as the reference; e.g. 2.0 also accepts ~2 kcal/mol worse ligands)")
    a.add_argument("--ref-density-margin", type=float, default=0.0,
                   help="[ref] +relaxation on the density reference")
    a.add_argument("--score-ref", default=None, metavar="NAME_OR_FILE",
                   help="(legacy alias of --ref)")
    a.add_argument("--final-topn", type=int, default=20,
                   help="cap on the number of final outputs (ligands satisfying ALL "
                        "criteria), ranked by best passing score (default 20; 0 = unlimited)")
    a.add_argument("--vendor-file", default=None, help="name<TAB>vendor_ID list")
    a.set_defaults(func=cmd_analyze)

    def cmd_compare(args):
        from .compare import run_compare
        return run_compare(args)

    c = sub.add_parser("conf",
                       help="conformation-level filtering (new protocol): each "
                            "conformation evaluated by score + affinity density + "
                            "covalent-atom distance; ligand passes if any "
                            "top-N conformation fulfils all three; full "
                            "conformation table reported for manual checks")
    c.add_argument("--pose-dir", required=True,
                   help="dir of multi-model *_out.pdbqt pose files (or a single file)")
    c.add_argument("--score-thr", type=float, default=-7.3,
                   help="[Scenario 1] absolute docking-score gate in kcal/mol: a "
                        "conformation must score at least as negative as this to "
                        "count. AdoMetDC-derived default (PocketVina 0.3.0 / Vina "
                        "scale): -7.3 (recovery window -7.6..-7.1 keeps all 14 true "
                        "controls and drops the MGBG negative control). Ignored when "
                        "--ref is given (score gate becomes reference-anchored). "
                        "Override per-engine; the v1.6 GPU scale needs its own value.")
    c.add_argument("--ref", default=None, metavar="NAME",
                   help="[Scenario 2 / calibration] reference (known) ligand present in "
                        "the pose set. Acts as an INTERNAL CONTROL that re-calibrates the "
                        "score axis for this run — absorbs run-to-run, CPU-vs-GPU, and "
                        "version score drift. When given, the score gate becomes "
                        "q(candidate) <= q(ref) + --ref-margin, where q() is each "
                        "ligand's best qualifying conformation score (best top-10 conf "
                        "that also passes density + distance). Set to screen ligands "
                        "'higher affinity or different scaffold' than the reference.")
    c.add_argument("--ref-margin", type=float, default=0.0,
                   help="[Scenario 2] kcal/mol a candidate's best qualifying score may be "
                        "worse (less negative) than the reference's best qualifying "
                        "score and still be kept. DEFAULT 0 = the reference is the "
                        "internal control bar: candidates must bind at least as well "
                        "as the reference. Raise to also accept slightly-worse ligands "
                        "(e.g. 2.4 keeps all AdoMetDC true ligands, 0.7-2.1 kcal "
                        "worse than SAM486A). Only used when --ref is set.")
    c.add_argument("--ad-thr", type=float, default=0.28,
                   help="affinity density threshold kcal/mol/heavy-atom (2023 rule: "
                        "0.28). Secondary quality gate — penalises large, weak "
                        "binders. On the AdoMetDC control set it passes every "
                        "true ligand AND MGBG (MGBG is small + strong, the "
                        "-7.1/13HA=-0.55 is the best density in the set), so on "
                        "this set the affinity-score margin is what separates "
                        "MGBG from the true controls.")
    c.add_argument("--dist-thr", type=float, default=3.5,
                   help="max bonding-atom distance (A) for a conformation to count "
                        "(engine-independent geometry; default 3.5 in v0.4.3, raised "
                        "from the 2023 3.0 — the 3DZ7_O8M conformer 7 sits ~3.5 A "
                        "from the PYR-C bond atom and is a good binder)")
    c.add_argument("--top-window", type=int, default=10,
                   help="a ligand passes if ANY conformation in this by-score "
                        "window meets all criteria (protocol: 10)")
    c.add_argument("--report-topn", type=int, default=20,
                   help="conformations reported per ligand for manual inspection "
                        "(protocol: 20)")
    c.add_argument("--scar", default=None,
                   help="scar dir (scar.json ref_atom.coords = the covalent bonding atom)")
    c.add_argument("--ref-xyz", nargs=3, type=float, default=None,
                   help="explicit covalent bonding-atom coords (overrides --scar)")
    c.add_argument("--smiles", default=None,
                   help="optional name,smiles CSV (fallback for files without REMARK SMILES)")
    c.add_argument("--vendor-file", default=None, metavar="FILE",
                   help="optional name<TAB>[keyword<TAB>]vendor_ID list (e.g. from the "
                        "SDF's vendor data lines — different vendors different "
                        "keywords, see `scardock dock --sdf` staging) -> adds a vendor "
                        "column to the outputs; or path to a vendor_map.tsv written "
                        "by dock --sdf")
    c.add_argument("--max-out", type=int, default=50,
                   help="cap on the number of passing ligands output: keep the top this many "
                        "by best qualifying-conformation score (default 50; 0 = unlimited). "
                        "Applied whether or not a reference is given.")
    c.add_argument("--prepared", default=None, metavar="DIR",
                   help="PREPARED DATABASE dir (output of `scardock dbprep`): reads "
                        "bonding_atoms.tsv (per-ligand bonding-atom ID(s) -> the covalent "
                        "distance is to THAT atom, multi-ID for multi-warhead ligands) "
                        "+ vendor_ids.tsv (vendor-ID column) + residues (target_residue). "
                        "This is the 2.0 'use a shipped prepared dataset' path.")
    c.add_argument("--bonding", default=None, metavar="TSV",
                   help="explicit bonding_atoms.tsv (name\\twarhead\\tbond_atom_ids\\t"
                        "residues\\tvendor_id) — same format as `scardock dbprep` output; "
                        "overrides --prepared's map if both are given.")
    c.add_argument("--out", default=None,
                   help="output dir (default when omitted: <PDB-ID>_<YYYYmmdd_HHMMSS>/ "
                        "in the current directory — conf results are target-specific)")

    def cmd_conf(a):
        from .confcheck import run_confcheck
        if not getattr(a, "out", None):
            a.out = _default_out_dir(a, "conf")
        return run_confcheck(a)

    c.set_defaults(func=cmd_conf)

    dp = sub.add_parser("dbprep",
                        help="STANDALONE database preparation (2.0): multi-compound SDF "
                             "-> prepared PDBQT ligands + vendor-ID list + target-residue "
                             "list + combined bonding-atom ID list (per ligand, "
                             "multi-ID for multi-warhead ligands). Output dir is a "
                             "shippable 'prepared database' — docking then runs with "
                             "`scardock dock --prepared DIR` and filtering with "
                             "`scardock conf --prepared DIR`. Requires meeko "
                             "(pip install meeko scipy gemmi).")
    src = dp.add_mutually_exclusive_group(required=True)
    src.add_argument("--sdf", default=None, metavar="FILE",
                     help="multi-compound SDF / sdf.gz (2023 000_sdf_by_warheads style: "
                          "one block = one ligand, block NAME = ligand id, vendor id in "
                          "the SDF data section)")
    src.add_argument("--sdf-dir", default=None, metavar="DIR",
                     help="dir of per-ligand SDF files (each file = 1+ ligands)")
    dp.add_argument("--warhead", type=int, default=None,
                    help="warhead number (v5 table 1..52) for this whole library "
                         "(the bundled table's first warhead); default: auto-detect from each "
                         "ligand's SMILES (multi-warhead ligands keep all matches)")
    dp.add_argument("--id-keyword", default=None, metavar="KW",
                    help="SDF data-section keyword that holds the UNIQUE vendor ID "
                         "for this library (e.g. 'ID' for MCE, 'Catalog_NO' for MCE "
                         "alt files); the ligand/PDBQT/TSV names then derive from its "
                         "value. Default: auto-detect from the vendor priority list; "
                         "if no known vendor-ID keyword exists, the SDF block name is "
                         "used (deduplicated). Inspect available keywords first with "
                         "`scardock sdfmeta --sdf FILE --out kw.csv`.")
    dp.add_argument("--mw-min", type=float, default=150.0,
                    help="user-configurable MW filter, lower bound (Da; 2023 default 150)")
    dp.add_argument("--mw-max", type=float, default=800.0,
                    help="user-configurable MW filter, upper bound (Da; 2023 default 800)")
    dp.add_argument("--bonding-map", default=None, metavar="TSV",
                    help="LOCAL DATASETS: name<TAB>bond_atom_id(;-sep) TSV with the "
                         "bonding atom(s) as 1-based canonical-SMILES indices, for "
                         "warheads not in the v5 table (overrides detection)")
    dp.add_argument("--seed", type=int, default=42, help="3D-embedding random seed")
    dp.add_argument("--skip-3d-gen", action="store_true",
                    help="keep the caller-supplied 3D geometry (do NOT re-embed with "
                         "RDKit). Default: ALWAYS (re)generate the 3D conformation "
                         "with RDKit on the all-hydrogen molecule — the standard flow "
                         "for combined (typically 2D) SDF libraries.")
    dp.add_argument("--optimize", dest="optimize", action="store_true", default=True,
                    help="minimize each 3D structure after embedding (default ON)")
    dp.add_argument("--no-optimize", dest="optimize", action="store_false",
                    help="skip minimization after embedding")
    dp.add_argument("--force-field", dest="force_field",
                    choices=["default", "mmff", "uff", "none"], default="default",
                    help="minimizer after 3D embedding: default = RDKit's current "
                         "default force field (general use); mmff (verified better "
                         "on the AdoMetDC control set); uff; none = embed only")
    dp.add_argument("--no-validate", action="store_true",
                    help="SKIPS the v0.4.3 pre-docking validation gate (NOT "
                         "recommended): 2D-flat / collapsed / bad-bond PDBQTs "
                         "would then be written to the prepared DB")
    dp.add_argument("--keep-invalid", action="store_true",
                    help="validation gate ON, but FAILing ligands are still "
                         "written to pdbqt/ (diagnostics only — they will be "
                         "flagged FAIL in validation.tsv and the manifest)")
    dp.add_argument("--max", type=int, default=0, help="stop after N prepared ligands (0 = all)")
    dp.add_argument("--out", default="prepared_db",
                    help="prepared-database output dir (same as --db-prep-dir; "
                         "--db-prep-dir wins if both are given)")
    dp.add_argument("--db-prep-dir", default=None, metavar="DIR",
                    help="v0.4.2: configurable path for the prepared dataset. "
                         "Prepared datasets are target-agnostic — point this at a "
                         "shared dir (e.g. a library prep dir) and reuse it across "
                         "different projects/target proteins with `scardock dock "
                         "--prepared DIR` / `scardock conf --prepared DIR`. "
                         "Default: prepared_db/")
    dp.add_argument("--re-prepare", action="store_true",
                    help="v0.4.2: re-prepare the dataset even if a valid prepared "
                         "database already exists at the output dir. Use this when "
                         "the warhead table or the vendor SDF has changed. Without "
                         "it, an existing complete prepared dataset is REUSED "
                         "(first run to a fresh dir always prepares normally).")

    def cmd_dbprep(a):
        from .dbprep import run_dbprep
        if getattr(a, "db_prep_dir", None):
            a.out = a.db_prep_dir
        return run_dbprep(a)

    dp.set_defaults(func=cmd_dbprep)

    so = sub.add_parser("sdfout",
                        help="BACKWARD SDF EXTRACTION (v0.4.0): from the final docked "
                             "PDBQT outputs, locate each ligand in the ORIGINAL "
                             "multi-ligand SDF (structural, name-independent) and "
                             "re-emit that block VERBATIM — all original vendor "
                             "keywords included (ID/lot/name/MW/logP, whatever the "
                             "vendor used) — with the docked coordinates transplanted "
                             "onto its heavy atoms, all conformations in one "
                             "multi-conformer SDF block. `SCARdock output name` "
                             "keys the block to the PDBQT file. Modes: --sdf OR "
                             "--id-map/--id (SMILES/CSV libraries or pre-made PDBQT; "
                             "the ID is written as a keyword). v0.4.3: the FINAL DIR "
                             "holds ONLY the pass==1 ligands (from the conf verdicts, "
                             "--verdicts / auto-detected) plus the final reports "
                             "(ligand_verdicts.tsv -- FILTERED to the final/pass==1 "
                             "ligands --, identification.tsv, meta_info.csv; the full "
                             "conf ligand_verdicts.tsv and conformations.tsv.gz stay "
                             "in the 04_conf/ stage dir). meta_info.csv is "
                             "ONE ROW PER LIGAND that maps each output SDF back to "
                             "its vendor keyword(s) from the ORIGINAL input SDF.")
    src2 = so.add_mutually_exclusive_group()
    src2.add_argument("--sdf", default=None, metavar="FILE",
                      help="ORIGINAL multi-ligand SDF (mode 1: preserves ALL of its "
                           "keyword data; also archived in a prepared DB as "
                           "ligands.original.sdf by `scardock dbprep`)")
    src2.add_argument("--id-map", default=None, metavar="TSV",
                      help="mode 2: NAME<TAB>vendor_id list — for SMILES/CSV "
                           "libraries that had an ID column; the ID is written into "
                           "the exported SDF as keyword `vendor ID`")
    src2.add_argument("--id", default=None, metavar="VID",
                      help="mode 3: single ID value attached to the (one) pose file — "
                           "filename is the identity for pre-made PDBQT input")
    pose_src = so.add_mutually_exclusive_group(required=True)
    pose_src.add_argument("--pose-dir", default=None, metavar="DIR",
                          help="directory of the FINAL docked *_out.pdbqt pose files")
    pose_src.add_argument("--pose", default=None, metavar="FILE",
                          help="a single FINAL docked *_out.pdbqt pose file")
    so.add_argument("--out", default="sdf_out", metavar="DIR",
                    help="output dir (per-ligand SDFs + combined.sdf + identification.tsv)")
    so.add_argument("--max-confs", type=int, default=0,
                    help="write at most this many conformations per ligand "
                         "(pose-file order = score order; default 0 = all)")
    so.add_argument("--name-substr", default=None, metavar="S",
                    help="process only pose files whose name contains S "
                         "(e.g. export just the kept/passing ligands)")
    so.add_argument("--combined", action="store_true",
                    help="also write combined.sdf: all exported ligands in ONE file "
                         "(ready for vendor enquiry/purchasing)")
    so.add_argument("--verdicts", default=None, metavar="TSV",
                    help="v0.4.3 FINAL DIR = PASSING LIGANDS ONLY: path to the conf "
                         "ligand_verdicts.tsv (e.g. 04_conf/ligand_verdicts.tsv). When "
                         "given, ONLY ligands with pass==1 are exported, and a "
                         "FILTERED ligand_verdicts.tsv (final ligand rows only -- "
                         "the '#' rule comment + header + pass==1 rows, while the "
                         "FULL table stays in the conf dir) plus identification.tsv "
                         "and meta_info.csv are written to the out dir (the "
                         "per-conformer conformations.tsv.gz is NOT copied here). "
                         "Auto-detected as a sibling 04_conf/ligand_verdicts.tsv "
                         "when omitted and found; pass --no-verdicts to disable.")
    so.add_argument("--no-verdicts", action="store_true", default=False,
                    help="v0.4.3: do NOT filter by the conf verdicts — export every "
                         "pose (the pre-v0.4.3 behavior)")
    so.set_defaults(func=lambda a: __import__("scardock_gpu.sdfout", fromlist=["run_sdfout"]).run_sdfout(a))

    sv = sub.add_parser("sdfvalidate",
                        help="VALIDATE SDF FILES (v0.4.3 pdbqt->SDF gate): strict MDL "
                             "checks per block (counting line, atom/bond line counts, "
                             "bond indices/orders) + strict RDKit parse with ZERO "
                             "parser warnings (a warning = non-standard line that "
                             "PyMOL ReadMOLFile rejects, e.g. 'bad bond order'). "
                             "Accepts SDF files or directories. Exit 0 = all valid.")
    sv.add_argument("sdf", nargs="+", metavar="FILE_OR_DIR",
                    help="one or more .sdf files or directories to validate")
    sv.set_defaults(func=lambda a: __import__("scardock_gpu.sdfout", fromlist=["cmd_sdfvalidate"]).cmd_sdfvalidate(a))

    sm = sub.add_parser("sdfmeta",
                        help="META-INFO CSV: report ALL metadata of the final SDF "
                             "outputs — one row per SDF block, one column per "
                             "keyword seen anywhere (vendor-agnostic: whatever "
                             "keywords the vendor/protocol wrote are reported "
                             "as-is), so users retrieve IDs/names/lot/whatever "
                             "with a plain csv tool, no hard-coded keywords")
    sm.add_argument("--sdf", action="append", nargs="+", default=[], metavar="FILE",
                    help="final-output SDF file (repeatable or space-separated "
                         "list); typically every per-ligand .sdf + combined.sdf")
    sm.add_argument("--out", default=None, metavar="CSV",
                    help="output CSV path (default: <first input>_meta.csv next "
                         "to the first input)")
    sm.set_defaults(func=lambda a: __import__("scardock_gpu.sdfmeta", fromlist=["run_sdfmeta"]).run_sdfmeta(a))

    cp = sub.add_parser("compare", help="per-ligand best-score table: 2023 Vina-1.1.2 vs GPU run")
    cp.add_argument("--pose-dir-2023", required=True, help="dir with the 2023 *_out.pdbqt files")
    cp.add_argument("--pose-dir-new", default=None,
                    help="pose dir of the CURRENT run (dir of *_out.pdbqt per ligand, e.g. CPU-Vina) -> best_gpu_run column")
    cp.add_argument("--results", default=None, help="atlas results dir of the GPU run (optional)")
    cp.add_argument("--smiles", required=True, help="ligand name list CSV")
    cp.add_argument("--out", default="compare_out")
    cp.set_defaults(func=cmd_compare)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    if not getattr(args, "cmd", None):
        build_parser().print_help()
        return 1
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
