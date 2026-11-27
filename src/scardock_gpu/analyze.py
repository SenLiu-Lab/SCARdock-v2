"""SCARdock analysis: bonding-atom distances + two-stage filtering.

Reads the PocketVina atlas results (all modes of the best pocket per
ligand), locates warhead bonding atoms per pose (bonding.analyze),
measures distances to the stored wild-type ref atom and applies the
original two-stage rules (score + affinity density; per-pose score +
distance). Produces TSV reports and SDF files of the passed poses.
"""
from __future__ import annotations

import csv
import json
import os
import re


def _load_scar_dir(scar_dir: str) -> dict:
    with open(os.path.join(scar_dir, "scar.json")) as f:
        return json.load(f)


def _load_smiles(csv_path: str):
    """name -> (smiles, heavy, vendor)"""
    out = {}
    with open(csv_path) as f:
        for row in csv.DictReader(f):
            name = (row.get("molecule_name") or row.get("name") or "").strip()
            smi = (row.get("smiles") or "").strip()
            heavy = row.get("heavy")
            vendor = (row.get("vendor") or "").strip()
            if name and smi:
                out[name] = (smi, int(heavy) if str(heavy or "").isdigit() else None, vendor)
    return out


def _atom_lines(model_text: str):
    """(element, (x, y, z)) per ligand atom, in file order."""
    out = []
    for ln in model_text.splitlines():
        if not ln.startswith(("ATOM", "HETATM")):
            continue
        try:
            coords = ln[30:54].split()
            if len(coords) < 3:
                continue
            xyz = (float(coords[0]), float(coords[1]), float(coords[2]))
        except ValueError:
            continue
        block = ln[11:15].strip()
        if not block:
            block = ln[12:15].strip()
        element = next((c for c in block if c.isalpha()), "")
        out.append((element, xyz))
    return out


def _map_by_identity(mol, pose_atoms):
    """Map mol heavy-atom idx -> pose xyz, order-preserving per element."""
    from collections import defaultdict
    mol_heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    by_el_pose = defaultdict(list)
    for el, xyz in pose_atoms:
        if el != "H":
            by_el_pose[el].append(xyz)
    by_el_mol = defaultdict(list)
    for idx in mol_heavy:
        by_el_mol[mol.GetAtomWithIdx(idx).GetSymbol()].append(idx)
    mapping = {}
    for el, idxs in by_el_mol.items():
        pool = by_el_pose.get(el, [])
        for i, idx in enumerate(idxs):
            if i < len(pool):
                mapping[idx] = pool[i]
    return mol_heavy, mapping


def _find_pose_file(pose_dir: str, lid: str):
    """The DOKED pose file for a ligand name. Prefers *_out.pdbqt (docked)
    over plain NAME.pdbqt (input) to never analyze the undocked ligand."""
    import glob, os
    cands = sorted(glob.glob(os.path.join(pose_dir, "*.pdbqt")))
    # 1) docked outputs containing the name: NAME_out.pdbqt / ...-pocket1-NAME_out.pdbqt / NAME.sdf_out.pdbqt
    outs = [c for c in cands if lid in os.path.basename(c) and c.endswith("_out.pdbqt")]
    if outs:
        return outs[0]
    # 2) pose files saved as exactly NAME.pdbqt
    exact = [c for c in cands if os.path.basename(c) == lid + ".pdbqt"]
    if exact:
        return exact[0]
    return None


def _poses_from_pdbqt(pose_dir: str, lid: str, mol, top_n: int, sidecar_best=None):
    """(mode_no, affinity, conf) per pose; robust to Vina-header, multi-MODE
    and single-ROOT (SCARdock-gpu best-pose) files. Affinity fallback =
    sidecar (engine_scores.json) value."""
    path = _find_pose_file(pose_dir, lid)
    if not path:
        return []
    raw = open(path, "rb").read()
    infos = _pose_infos(path, sidecar_best)
    out = []
    used_pv = False
    try:
        from pocketvina import pdbqt as _pv_pdbqt
        by_mode = {}
        for rec in _pv_pdbqt.parse_modes(raw):
            by_mode[rec.mode] = rec
        used_pv = bool(by_mode)
    except Exception:
        by_mode = {}
    for mode_no, aff in infos[:top_n]:
        model_text = None
        rec = by_mode.get(mode_no)
        if used_pv and rec is not None:
            try:
                model_text = _pv_pdbqt.model(raw, rec.mode).decode(errors="replace")
            except Exception:
                model_text = None
        if not model_text:
            # single-ROOT / plain PDBQT: first coordinate block in the file
            text = raw.decode(errors="replace")
            m = re.search(r"^ROOT\b.*?^ENDROOT", text, re.M | re.S)
            model_text = m.group(0) if m else text
        pose_atoms = _atom_lines(model_text or "")
        mol_heavy, mapping = _map_by_identity(mol, pose_atoms)
        if not mapping:
            continue
        conf = [mapping[i] for i in range(len(mol.GetAtoms())) if i in mapping]
        if aff is None:
            aff = float(sidecar_best) if sidecar_best is not None else 0.0
        out.append((mode_no, float(aff), conf))
    return out


def _pose_infos(path, sidecar_best=None):
    """Robust mode list for a pose file: [(mode_no, affinity_or_None), ...]
    Handles Vina-style (# mode / REMARK VINA RESULT), meeko/multi-MODE and
    single-ROOT (SCARdock-gpu best-pose) files. affinity None when the file
    carries no per-mode score (use the engine sidecar)."""
    import re as _re
    raw = open(path, "rb").read()
    out = []
    try:
        from pocketvina import pdbqt as _pv
        modes = _pv.parse_modes(raw)
        for rec in modes:
            aff = getattr(rec, "affinity", None)
            if aff is not None and float(aff) != 0.0:
                out.append((rec.mode, float(aff)))
    except Exception:
        out = []
    if not out:
        text = raw.decode(errors="replace")
        for m in _re.finditer(r"REMARK VINA RESULT:\s*(-?\d+\.\d+)", text):
            aff = float(m.group(1))
            out.append((len(out) + 1, aff))
        if not out:
            # single-ROOT files (SCARdock-gpu best pose): one conformation,
            # score comes from engine_scores.json
            if _re.search(r"^ROOT\b", text, _re.M):
                out.append((1, None))
    if sidecar_best is not None:
        filled = []
        for m, aff in out:
            filled.append((m, aff if aff is not None else float(sidecar_best)))
        out = filled
    return out


def _sidecar_scores(pose_dir):
    import glob as _g
    for cand in (os.path.join(pose_dir, "engine_scores.json"),
                 os.path.join(os.path.dirname(os.path.abspath(pose_dir)),
                              "engine_scores.json")):
        if os.path.exists(cand):
            try:
                return json.load(open(cand))
            except Exception:
                return None
    return None


def _records_for_conf(conf, smiles, mol, ref, warhead, mode_no, aff):
    from . import bonding
    records = bonding.analyze_smiles(smiles, [conf], ref, warhead_num=warhead, top_N=1)
    entry = []
    for r in records:
        entry.append({"pose": mode_no, "pose_score": round(aff, 3),
                      "bond_atom_idx": r["bond_atom_idx"], "bond_atom_rank": r["bond_atom_rank"],
                      "symbol": r["symbol"], "distance": r["distance"], "warhead": r["warhead"]})
    return entry


def run_analysis(args) -> int:

    from pocketvina import Results
    from pocketvina import pdbqt as _pv_pdbqt
    from rdkit import Chem

    from . import bonding, library, filter as scf

    scar = _load_scar_dir(args.scar)
    ref = tuple(float(v) for v in scar["ref_atom"]["coords"])
    ligands = _load_smiles(args.smiles)
    rules = scf.FilterRules(
        kd_limit=args.kd_limit, ad_limit=args.ad_limit,
        conf_score_thr=args.score_thr, dist_thr=args.dist_thr, top_N=args.top_n,
        final_topn=getattr(args, "final_topn", 20),
        ref_score_margin=float(getattr(args, "ref_score_margin", 0.0) or 0.0),
        ref_density_margin=float(getattr(args, "ref_density_margin", 0.0) or 0.0))
    # --- reference ligand anchoring (engine-independent): the reference
    # ligand's BEST SCORE and its AFFINITY DENSITY (score / heavy atoms)
    # become the stage-1/2 score + density reference values. The bonding-atom
    # distance cutoff (dist_thr) is geometric and is NOT touched. ---
    ref_name = getattr(args, "ref", None) or getattr(args, "score_ref", None)
    sidecar = _sidecar_scores(args.pose_dir) if getattr(args, "pose_dir", None) else None
    if ref_name:
        import os as _os
        nm = _os.path.basename(ref_name)
        for ext in (".pdbqt", ".sdf.pdbqt", ".sdf", ".pdb"):
            if nm.endswith(ext):
                nm = nm[: -len(ext)]
                break
        p_ref = _find_pose_file(args.pose_dir, nm) if getattr(args, "pose_dir", None) else None
        if p_ref:
            infos = _pose_infos(p_ref, (sidecar or {}).get(nm, {}).get("best"))
            if infos:
                val = min(a for _, a in infos if a is not None) if any(
                    a is not None for _, a in infos) else None
                if val is not None:
                    rules.score_ref_name = nm
                    rules.score_ref_value = val
                    nhe = (ligands or {}).get(nm, (None, None))[1] if not sidecar else None
                    if nhe:
                        rules.ref_density_value = val / nhe
                    else:
                        # count heavy atoms from the pose file
                        heavy = [1 for (el, _xyz) in _atom_lines(
                            open(p_ref, "rb").read().decode(errors="replace"))
                            if el and el != "H"]
                        if heavy:
                            rules.ref_density_value = val / len(heavy)
                    args.score_thr = val  # keep legacy report fields consistent
                    print(f"[ref] {nm}: best score {val}, density {rules.ref_density_value}")
                    print(f"[ref] effective cutoffs: score<={rules.effective_kd():.3f}, "
                          f"density<={rules.effective_ad():.4f}, "
                          f"stage2 score<={rules.effective_conf():.3f}, "
                          f"dist<={rules.dist_thr} A (engine-independent)")
                else:
                    print(f"WARN: --ref {nm}: no scores found in {p_ref}; keeping defaults")
            else:
                print(f"WARN: --ref {nm}: no models in {p_ref}; keeping defaults")
        else:
            print(f"WARN: --ref {ref_name}: not found in pose dir; keeping defaults")

    vendor = {}
    if args.vendor_file and os.path.exists(args.vendor_file):
        with open(args.vendor_file) as f:
            for ln in f:
                parts = ln.split()
                if len(parts) >= 2:
                    vendor[parts[0].replace(".pdbqt", "")] = parts[1]

    out_dir = os.path.abspath(args.out)
    passed_dir = os.path.join(out_dir, "passed_2nd_filter")
    os.makedirs(passed_dir, exist_ok=True)

    use_atlas = not args.pose_dir
    res = Results(args.results) if use_atlas else None
    pid = res.proteins()[0] if use_atlas else None
    if use_atlas:
        pairs = res.pairs()
        pairs = pairs.sort_values("vina") if "vina" in pairs else pairs
    else:
        import pandas as _pd
        rows = [(lid, None, None, 0, 0) for (lid, s, h) in [(k, v[0], v[1]) for k, v in ligands.items()]]
        pairs = _pd.DataFrame(rows, columns=["ligand_id", "vina", "_", "best_pocket", "n_heavy"]).set_index("ligand_id").reset_index()
        pairs["vina"] = float("nan")

    results = {}
    for _, prow in pairs.iterrows():
        lid = str(prow["ligand_id"])
        if lid not in ligands:
            continue
        _t = ligands[lid]
        smiles, heavy_hint = _t[0], _t[1]
        if len(_t) > 2 and _t[2] and lid not in vendor:
            vendor[lid] = _t[2]
        n_heavy = heavy_hint or 0
        if n_heavy and not any(True for _ in ()):
            pass
        mchk = Chem.MolFromSmiles(smiles)
        if mchk is None:
            print(f"WARN: {lid}: no valid SMILES (dropped from analysis)")
            results[lid] = {"lid": lid, "best_score": float("nan"), "n_heavy": n_heavy,
                            "stage1": {}, "stage1_passed": False, "pose_records": [],
                            "final_passed": False, "passed_records": []}
            continue
        if not n_heavy:
            n_heavy = sum(1 for a in mchk.GetAtoms() if a.GetAtomicNum() > 1)
        if use_atlas:
            best = float(prow["vina"])
            best_pocket = int(prow["best_pocket"])
        else:
            path = _find_pose_file(args.pose_dir, lid)
            if not path:
                results[lid] = {"lid": lid, "best_score": float("nan"), "n_heavy": n_heavy,
                                "stage1": {}, "stage1_passed": False, "pose_records": [],
                                "final_passed": False, "passed_records": []}
                continue
            best = (sidecar or {}).get(lid, {}).get("best")
            if best is None:
                infos = _pose_infos(path)
                vals = [a for _, a in infos if a is not None]
                best = min(vals) if vals else float("nan")
            best_pocket = 1
        s1 = scf.first_stage(best, n_heavy, rules)
        entry = {"lid": lid, "best_score": best, "n_heavy": n_heavy,
                 "stage1": s1, "stage1_passed": s1["passed"],
                 "pose_records": [], "final_passed": False, "best_pocket": best_pocket}

        if s1["passed"]:
            mol = mchk
            warhead = library.warhead_id(lid)
            if use_atlas:
                raw = res.pose_block(pid, lid, best_pocket)
                modes = _pv_pdbqt.parse_modes(raw.encode())
                for rec in modes:
                    conf = _conf_of_mode(raw, rec.mode, mol)
                    if conf is None:
                        continue
                    entry["pose_records"].extend(
                        _records_for_conf(conf, smiles, mol, ref, warhead, rec.mode, rec.affinity))
            else:
                for mode_no, aff, conf in _poses_from_pdbqt(
                        args.pose_dir, lid, mol, args.top_n,
                        (sidecar or {}).get(lid, {}).get("best")):
                    entry["pose_records"].extend(
                        _records_for_conf(conf, smiles, mol, ref, warhead, mode_no, aff))
        passed_recs, any_passed = scf.second_stage(
            [dict(r, pose_score=r["pose_score"]) for r in entry["pose_records"]], rules,
            n_heavy=n_heavy)
        entry["final_passed"] = any_passed
        entry["passed_records"] = passed_recs
        results[lid] = entry
        if any_passed and use_atlas:
            raw = res.pose_block(pid, lid, best_pocket)
            modes = _pv_pdbqt.parse_modes(raw.encode())
            _export_passed_sdf(res, pid, lid, best_pocket, passed_recs,
                               os.path.join(passed_dir, lid + ".sdf"), modes, raw)
        elif any_passed:
            _export_passed_pdbqt(args.pose_dir, lid, passed_recs, os.path.join(passed_dir, lid + ".sdfraw"))

    kept, capped = scf.apply_final_topn(results, rules.final_topn)
    if capped:
        print(f"[final-topn] capped {len(capped)} ligand(s) beyond top {rules.final_topn}: "
              f"{capped[:5]}{'...' if len(capped) > 5 else ''}")
    finals = [lid for lid, e in results.items() if e["final_passed"]]
    if finals and getattr(args, "pose_dir", None):
        n_ok = export_final_outputs(args, results, passed_dir, finals)
        print(f"final outputs: {n_ok}/{len(finals)} ligand(s) (docked SDF + 2D SVG) -> {passed_dir}")
    _write_reports(out_dir, scar, ligands, results, vendor, args)
    print(scf.summarize(results, capped=capped, rules=rules))
    print(f"reports in {out_dir}")
    return 0


def export_final_outputs(args, results, outdir, finals):
    """2023 protocol final outputs (scripts 61/71) per final-passed ligand:
      <LID>_modeN.pdbqt  passing conformation
      <LID>_modeN.sdf    docked coordinates WITH BONDING INFO (mk_export/meeko)
      <LID>_modeN.2d.svg 2D structure for visual check (script 71 logic)
    """
    import subprocess, shutil
    from pocketvina import pdbqt as _pv
    from rdkit import Chem
    from rdkit.Chem import AllChem, Draw
    mk = shutil.which("mk_export.py")
    if not mk:
        cand = os.path.expanduser("~/envs/scardock/bin/mk_export.py")
        if os.path.exists(cand):
            mk = cand
    n_ok = 0
    for lid in finals:
        e = results[lid]
        best = min(e["passed_records"], key=lambda r: (r["pose_score"], r["distance"]))
        path = _find_pose_file(args.pose_dir, lid)
        if not path:
            continue
        raw = open(path, "rb").read()
        modes = _pv.parse_modes(raw)
        if not modes:
            continue
        sel = None
        for m in modes:
            if abs(round(m.affinity, 3) - best["pose_score"]) < 0.201:
                sel = m
                break
        if sel is None:
            sel = min(modes, key=lambda m: m.affinity)
        try:
            model_bytes = _pv.model(raw, sel.mode)
        except Exception:
            continue
        base = os.path.join(outdir, lid + f"_mode{sel.mode}")
        with open(base + ".pdbqt", "wb") as f:
            f.write(model_bytes)
        sdf_path = base + ".sdf"
        if mk:
            subprocess.run([mk, base + ".pdbqt"], check=False, cwd=outdir, capture_output=True)
            # mk_export writes <stem>_docked.sdf (or <stem>.sdf); normalize the name
            import glob as _g
            for cand in sorted(_g.glob(base + "*.sdf")):
                if os.path.abspath(cand) != os.path.abspath(sdf_path):
                    os.replace(cand, sdf_path)
                    break
        m2 = Chem.MolFromMolFile(sdf_path) if os.path.exists(sdf_path) else None
        if m2 is not None:
            try:
                if m2.GetNumBonds() == 0:
                    m2 = Chem.MolFromMolBlock(m2.ToStringProperty("_MolFileComment") and "" or Chem.MolToMolBlock(m2))
                AllChem.Compute2DCoords(m2)
                Draw.MolToFile(m2, base + ".2d.svg")
                n_svg += 1
            except Exception:
                pass
        else:
            n_fail += 1
        if m2 is not None and m2.GetNumBonds() > 0:
            n_ok += 1
        else:
            n_fail += 1
    return n_ok


def _conf_full(mapping, n_atoms):
    """full per-atom (xyz or None) list in mol atom order"""
    return [mapping.get(i) for i in range(n_atoms)]


def _export_passed_sdf(res, pid, lid, pocket, passed_recs, path, modes, raw):
    from pocketvina import pdbqt as _pv_pdbqt
    from pocketvina import convert as _pv_convert
    passed_modes = sorted({r["pose"] for r in passed_recs})
    blocks = []
    for i, mode in enumerate(passed_modes, 1):
        try:
            model_bytes = _pv_pdbqt.model(raw, mode)
        except Exception:
            continue
        try:
            sdf = _pv_convert.pose_to_sdf(model_bytes, "", {"_Name": f"{lid}_{mode}"})
            blocks.append(sdf)
        except Exception:
            continue
    if blocks:
        with open(path, "w") as f:
            for b in blocks:
                f.write(b if b.endswith("\n") else b + "\n")


def _conf_of_mode(raw, mode_no, mol):
    from pocketvina import pdbqt as _pv_pdbqt
    model_text = _pv_pdbqt.model(raw, mode_no).decode()
    pose_atoms = _atom_lines(model_text)
    mol_heavy, mapping = _map_by_identity(mol, pose_atoms)
    if not mapping:
        return None
    return [mapping[i] for i in range(len(mol.GetAtoms())) if i in mapping]


def _export_passed_pdbqt(pose_dir, lid, passed_recs, path):
    src_path = _find_pose_file(pose_dir, lid)
    if not src_path:
        return
    from pocketvina import pdbqt as _pv_pdbqt
    raw = open(src_path, "rb").read()
    keep = sorted({r["pose"] for r in passed_recs})
    blocks = []
    for i, m in enumerate(keep, 1):
        try:
            blocks.append(_pv_pdbqt.model(raw, m).decode())
        except Exception:
            continue
    with open(path, "w") as f:
        for b in blocks:
            f.write(b if b.endswith("\n") else b + "\n")


def _write_reports(out_dir, scar, ligands, results, vendor, args):
    from . import filter as scf
    ref_line = (f"# score-ref: {args.score_ref} -> stage-2 cutoff {args.score_thr}\n") \
        if getattr(args, "score_ref", None) else ""
    with open(os.path.join(out_dir, "stage1_score_density_report.tsv"), "w") as f:
        f.write("Mol_name\tbest_score\tn_heavy\taffinity_density\tpassed\n")
        for lid, e in sorted(results.items(), key=lambda kv: kv[1]["best_score"]):
            f.write(f"{lid}\t{e['best_score']}\t{e['n_heavy']}\t{e['stage1']['affinity_density']}\t{int(e['stage1_passed'])}\n")

    with open(os.path.join(out_dir, "2nd_filter_bonding_atom_distance_and_score.tsv"), "w") as f:
        f.write(f"# ref atom: {scar['ref_atom']['name']} @ {scar['ref_atom']['coords']}\n")
        f.write(f"{ref_line}# semantics: stage1 = best-score + density pre-requirement; "
                f"stage2 = per-conformation (score<={args.score_thr}, density<={args.ad_limit}, "
                f"dist<={args.dist_thr}); top_N={args.top_n}, "
                f"final_topn={getattr(args, 'final_topn', 100)}\n")
        f.write("Mol_name\tvendor_ID\tpose,bonding_atom_ID(0based),pose_score,bonding_atom_distance(A)\n")
        for lid, e in sorted(results.items(), key=lambda kv: kv[1]["best_score"]):
            vid = vendor.get(lid, "")
            for r in e.get("passed_records", []):
                f.write(f"{lid}\t{vid}\t{r['pose']},{r['bond_atom_idx']},{r['pose_score']},{r['distance']}\n")

    with open(os.path.join(out_dir, "all_bonding_atom_records.json"), "w") as f:
        json.dump(results, f, indent=1, default=str)

    with open(os.path.join(out_dir, "summary.txt"), "w") as f:
        f.write(scf.summarize(results) + "\n")
        finals = [lid for lid, e in results.items() if e["final_passed"]]
        for lid in sorted(finals):
            e = results[lid]
            best = min(e["passed_records"], key=lambda r: (r["distance"], r["pose_score"]))
            dens = best.get("density", "")
            f.write(f"PASS {lid}\tbest_pose {best['pose']}\tscore {best['pose_score']}\tdist {best['distance']} A\tdensity {dens}\n")
        capped = sorted(lid for lid, e in results.items() if e.get("capped_by_topn"))
        if capped:
            f.write(f"\nCAPPED by final_topn (met all criteria, {len(capped)}):\n")
            for lid in capped:
                e = results[lid]
                best = min(e["passed_records"], key=lambda r: (r["distance"], r["pose_score"]))
                f.write(f"  {lid}\tbest_pose {best['pose']}\tscore {best['pose_score']}\tdist {best['distance']} A\n")
