"""SCARdock — conformation-level screening (protocol 2026-11-09).

BASE MODE (no reference) — the 2023-style rule set, now per-CONFORMATION:
  Every output conformation is evaluated on three criteria:
      1. docking score          (kcal/mol, engine scale)  : score <= SCORE_THR
      2. affinity density       (score / heavy atoms)     : density <= -AD_THR
      3. covalent-atom distance (min heavy-atom -> bond
                              atom, engine-independent)   : dist   <= DIST_THR
  A LIGAND PASSES if at least one of its TOP-N (default 10) conformations by
  score fulfils ALL three.
  Output is capped to the TOP MAX_OUT (default 50) passing ligands by their
  best passing-conformation score.  Up to REPORT_TOPN (default 20) conformations
  per ligand are reported (score / density / distance) for manual inspection.

REFERENCE MODE (optional, future use) — `--ref NAME [--ref-margin M]`:
  A reference (known) ligand in the same pose set acts as an internal control.
  Only ligands that (a) pass the base rules AND (b) have a best
  passing-conformation score at least as good as the reference's best passing
  score + REF_MARGIN are output.  i.e. the reference sets the bar; REF_MARGIN
  (kcal/mol, default 0.0 = must be >= as good as the reference) relaxes it.
  The base score/density/distance gates still apply, and MAX_OUT still caps.

Works with any multi-model PDBQT carrying per-model "REMARK VINA RESULT: <score>"
(AutoDock Vina 1.1.2, QuickVina2, PocketVina-GPU 0.3.0, and other Vina-flavoured
outputs) and any reference-atom record (scar.json ref_atom or --ref-xyz).
"""
from __future__ import annotations

import gzip
import json
import math
import os
import re

__all__ = ["parse_pose_file", "heavy_atom_count", "evaluate_ligand", "run_confcheck"]

RE_REMARK = re.compile(r"REMARK VINA RESULT:\s*(-?\d+(?:\.\d+)?)")
RE_SMILES = re.compile(r"REMARK SMILES\s+(\S+)")


def parse_pose_file(path: str) -> dict:
    """Parse a multi-model PDBQT (REMARK VINA RESULT + ENDMDL per model).

    Returns {smiles, poses:[{score, atoms:[(x,y,z),...]}]} (heavy atoms only,
    single-letter 'H' names dropped). File order preserved.
    """
    poses, cur_atoms, cur_score = [], [], None
    smiles = None
    with open(path, errors="replace") as fh:
        for line in fh:
            m = RE_SMILES.search(line)
            if m and smiles is None:
                smiles = m.group(1)
            if line.startswith("REMARK VINA RESULT"):
                cur_score = float(RE_REMARK.match(line).group(1))
            elif line.startswith(("ATOM", "HETATM")):
                nm = line[12:16].strip()
                el = re.sub(r"[0-9]", "", nm)
                if el and el[0] == "H":      # hydrogen (H/H1/H2/HD/HG/...)
                    continue
                try:
                    x = float(line[30:38]); y = float(line[38:46])
                    z = float(line[46:54])
                except ValueError:
                    continue
                cur_atoms.append((x, y, z))
            elif line.startswith("ENDMDL"):
                if cur_atoms and cur_score is not None:
                    poses.append({"score": cur_score, "atoms": cur_atoms})
                cur_atoms, cur_score = [], None
    if cur_atoms and cur_score is not None:
        poses.append({"score": cur_score, "atoms": cur_atoms})
    return {"smiles": smiles, "poses": poses}


def heavy_atom_count(smiles: str) -> int:
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"invalid SMILES: {smiles}")
    return sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 1)


def _load_bonding_tsv(path: str) -> dict:
    """Load `scardock dbprep` bonding_atoms.tsv -> {name: {...}}."""
    out = {}
    with open(path, errors="replace") as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if not ln or ln.startswith("#") or ln.startswith("name\t"):
                continue
            p = ln.split("\t")
            if len(p) < 5:
                continue
            nm, wh, ids, res, vid = p[0], p[1], p[2], p[3], p[4]
            try:
                bid = [int(x) for x in ids.split(";") if x.strip() and x != "-"]
            except ValueError:
                bid = []
            out[nm] = {
                "bond_ids": bid,
                "residues": [r for r in res.split(";") if r and r != "-"],
                "vendor_id": vid if vid not in ("", "-") else "",
                "warheads": wh,
            }
    return out


def _load_vendor2(path: str) -> dict:
    """vendor_ids.tsv (name\\tkeyword\\tvendor_id) -> {name: (keyword, id)}."""
    out = {}
    with open(path, errors="replace") as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if not ln or ln.startswith("#") or ln.startswith("name\t"):
                continue
            p = ln.split("\t")
            if len(p) >= 3:
                out[p[0]] = (p[1], p[2] if p[2] != "-" else "")
    return out


def _lookup_smiles(path: str, in_file: str | None, smiles_csv: dict) -> str | None:
    if in_file:
        return in_file
    if not smiles_csv:
        return None
    base = os.path.basename(path).replace("_out.pdbqt", "").replace(".pdbqt", "")
    for k, v in smiles_csv.items():
        if k == base or k in base or base in k:
            return v if isinstance(v, str) else v[1]
    return None


def _pose_bond_distance(p: dict, ref, bond_ids):
    """Covalent-atom distance for one pose.

    If bonding atom ID(s) are known (2.0 prepared DB), distance is to
    THOSE heavy-atom position(s) (min over the list — a multi-warhead ligand
    is covalent when ANY of its bonding atoms is within range).  Otherwise
    falls back to the legacy min-over-all-heavy-atoms.
    Returns (distance, source) where source is "bond_atom" or "min_all".
    """
    atoms = p["atoms"]
    if bond_ids:
        cand = [atoms[i - 1] for i in bond_ids if 1 <= i <= len(atoms)]
        if cand:
            return min(math.dist(c, ref) for c in cand), "bond_atom"
    return min(math.dist(c, ref) for c in atoms), "min_all"


def evaluate_ligand(path: str, ref, smiles_csv,
                    score_thr: float, ad_thr: float, dist_thr: float,
                    top_window: int, report_topn: int,
                    bond_ids: list = None) -> dict:
    """Run the per-conformation rule set for one ligand (BASE MODE).

    A conformation (in the top-`top_window` by score) is QUALIFYING if:
        score <= score_thr  AND  score/HA <= -ad_thr  AND  dist <= dist_thr
    where `dist` is to the ligand's BONDING ATOM when its ID(s) are known
    (prepared database / --bonding), else legacy min over all heavy atoms.
    The ligand PASSES iff >=1 qualifying conformation exists in the window.
    """
    parsed = parse_pose_file(path)
    smiles = _lookup_smiles(path, parsed["smiles"], smiles_csv)
    if not smiles:
        raise ValueError(f"no SMILES for {path}")
    ha = heavy_atom_count(smiles)

    poses = sorted(parsed["poses"], key=lambda p: p["score"])  # best (most negative) first
    rows = []
    for i, p in enumerate(poses[:report_topn], 1):
        dmin, ds = _pose_bond_distance(p, ref, bond_ids)
        dens = p["score"] / ha
        meets = (p["score"] <= score_thr and dens <= -ad_thr and dmin <= dist_thr)
        rows.append({
            "pose": i, "score": round(p["score"], 3),
            "density": round(dens, 4), "dist_bond_A": round(dmin, 3),
            "meets_all": bool(meets),
        })

    window = poses[:top_window]
    qualifying = []   # conformations (by rank) that pass all three
    qualified_scores = []
    for i, p in enumerate(window, 1):
        dmin, _ds = _pose_bond_distance(p, ref, bond_ids)
        dens = p["score"] / ha
        if p["score"] <= score_thr and dens <= -ad_thr and dmin <= dist_thr:
            qualifying.append(i)
            qualified_scores.append(p["score"])

    return {
        "file": os.path.abspath(path),
        "smiles": smiles,
        "heavy_atoms": ha,
        "bond_atom_ids": bond_ids,
        "n_poses_parsed": len(poses),
        "top_window": top_window,
        "best_score": round(poses[0]["score"], 3) if poses else None,
        "pass": bool(qualifying),
        "qualifying_confs": qualifying,
        "best_qualifying_score": round(min(qualified_scores), 3) if qualified_scores else None,
        "criteria": {"score_thr": score_thr, "ad_thr": ad_thr, "dist_thr": dist_thr,
                     "ref_xyz": [round(v, 4) for v in ref]},
        "conformations": rows,
    }


def run_confcheck(args) -> int:
    """CLI entry: `scardock conf` (see cli.py)."""
    # --- reference-atom source (the covalent bonding atom) ---
    ref = None
    if getattr(args, "ref_xyz", None):
        ref = tuple(float(v) for v in args.ref_xyz)
    elif getattr(args, "scar", None):
        with open(os.path.join(args.scar, "scar.json")) as f:
            ref = json.load(f).get("ref_atom", {}).get("coords")
        ref = tuple(float(v) for v in ref) if ref else None
    if ref is None:
        print("error: need --ref-xyz or --scar (ref_atom.coords = covalent bonding atom)", flush=True)
        return 2

    score_thr = getattr(args, "score_thr", None)
    ref_name_early = getattr(args, "ref", None)
    if score_thr is None and not ref_name_early:
        print("error: --score-thr is required in base mode (no --ref): a conformation "
              "must score at least as negative as this to count (kcal/mol)", flush=True)
        return 2
    ad_thr = float(getattr(args, "ad_thr", 0.28))
    dist_thr = float(getattr(args, "dist_thr", 3.5))
    top_window = int(getattr(args, "top_window", 10))
    report_topn = int(getattr(args, "report_topn", 20))
    max_out = int(getattr(args, "max_out", 50))

    # --- smiles lookup (optional name,smiles CSV) ---
    smiles_csv = {}
    if getattr(args, "smiles", None) and os.path.exists(args.smiles):
        import csv as _csv
        with open(args.smiles, newline="") as f:
            for row in _csv.DictReader(f):
                nm = (row.get("molecule_name") or row.get("name") or "").strip()
                smi = (row.get("smiles") or "").strip()
                if nm and smi:
                    smiles_csv[nm] = smi

    # --- pose files ---
    # dock writes poses to <out>/posix_out/<name>_out.pdbqt (2023/Vina
    # convention) but callers may point --pose-dir at the dock root OR
    # straight at the pose dir; scan the dir and any immediate subdirs for
    # *_out.pdbqt (input ligands in staged_ligands have no _out suffix).
    pose_dir = os.path.abspath(args.pose_dir)
    if os.path.isfile(pose_dir):
        files = [pose_dir]
    else:
        files = []
        plain = []
        for root, _dirs, names in os.walk(pose_dir):
            depth = os.path.relpath(root, pose_dir).count(os.sep)
            root_is_top = (depth == 0)
            for f in names:
                if "receptor" in f.lower():
                    continue
                if f.endswith("_out.pdbqt"):
                    files.append(os.path.join(root, f))
                elif root_is_top and f.endswith(".pdbqt"):
                    plain.append(os.path.join(root, f))
        files = sorted(files) if files else sorted(plain)
    if not files:
        print(f"error: no *_out.pdbqt pose files in {pose_dir}", flush=True)
        return 2

    # --- reference ligand (optional internal control) ---
    ref_name = getattr(args, "ref", None)
    ref_margin = float(getattr(args, "ref_margin", 0.0))
    ref_bar = None
    if ref_name:
        hit = [f for f in files if ref_name in os.path.basename(f)]
        if hit:
            rr = evaluate_ligand(hit[0], ref, smiles_csv, score_thr, ad_thr,
                                 dist_thr, top_window, report_topn)
            if rr["pass"]:
                ref_bar = rr["best_qualifying_score"] + ref_margin
                print(f"[ref-control] {os.path.basename(hit[0])}: best passing conf "
                      f"{rr['best_qualifying_score']} -> output bar = "
                      f"<= {ref_bar:.3f} (margin {ref_margin} kcal/mol allowed worse)")
            else:
                print(f"WARN: reference {ref_name} does not pass the base rules "
                      f"at these thresholds; ignoring reference bar", flush=True)
        else:
            print(f"WARN: reference {ref_name} not found in the pose set; "
                  f"ignoring reference bar", flush=True)

    # --- optional vendor / database-ID map (supplier keyword table in vendor.py;
    #     normally staged by `scardock dock --sdf` into staged_ligands/vendor_map.tsv)
    vendor_map = {}
    vf = getattr(args, "vendor_file", None)
    if vf and os.path.exists(vf):
        from .vendor import load_vendor_tsv as _lvt
        vendor_map = _lvt(vf)
    else:
        cand = os.path.join(os.path.dirname(pose_dir), "staged_ligands", "vendor_map.tsv")
        if os.path.exists(cand):
            from .vendor import load_vendor_tsv as _lvt
            vendor_map = _lvt(cand)

    # --- 2.0: bonding-atom map (prepared database; `scardock dbprep` output) ---
    # name -> {"bond_ids":[..], "residues":[..], "vendor_id":..}
    bonding_map = {}
    prepared_dir = getattr(args, "prepared", None)
    bf = getattr(args, "bonding", None)
    if not bf and prepared_dir and os.path.isdir(prepared_dir):
        cand = os.path.join(prepared_dir, "bonding_atoms.tsv")
        if os.path.exists(cand):
            bf = cand
            if not (vf and os.path.exists(vf)):
                v2 = os.path.join(prepared_dir, "vendor_ids.tsv")
                if os.path.exists(v2):
                    vendor_map = _load_vendor2(v2)
    if bf:
        bonding_map = _load_bonding_tsv(bf)
        if prepared_dir:
            n_b = sum(1 for v in bonding_map.values() if v["bond_ids"])
            print(f"[prepared] {bf}: {len(bonding_map)} ligands mapped, "
                  f"{n_b} with bonding atom ID(s)")

    def _lgname(f):
        b = os.path.basename(f)
        return b.replace("_out.pdbqt", "").replace(".pdbqt", "")

    # --- evaluate all ---
    results = []
    for f in files:
        lg0 = _lgname(f)
        # bonding atom ID(s) from the prepared-DB map (2.0)
        brec = bonding_map.get(lg0)
        bond_ids = None
        if brec is not None:
            bond_ids = brec["bond_ids"] or None
        try:
            r = evaluate_ligand(f, ref, smiles_csv, score_thr, ad_thr, dist_thr,
                                top_window, report_topn, bond_ids=bond_ids)
        except Exception as e:  # keep the batch going
            r = {"file": os.path.abspath(f), "pass": False, "error": str(e),
                 "conformations": [], "qualifying_confs": [], "best_score": None,
                 "bond_atom_ids": bond_ids}
        # target residue (prepared DB)
        r["target_residue"] = ";".join(brec["residues"]) if brec and brec["residues"] else ""
        # vendor ID: prepared-DB vendor_id preferred, else vendor map (supplier kw)
        if brec and brec.get("vendor_id"):
            r["vendor"] = brec["vendor_id"]
        else:
            vhit = vendor_map.get(lg0)
            if not vhit:
                for k, v in vendor_map.items():
                    if k in lg0 or lg0 in k:
                        vhit = v
                        break
            r["vendor"] = (f"{vhit[1]} ({vhit[0]})" if vhit and vhit[1]
                           else (f"({vhit[0]}/no ID)" if vhit else ""))
        # reference-control gate
        if ref_bar is not None and r.get("pass"):
            if r["best_qualifying_score"] is None or r["best_qualifying_score"] > ref_bar:
                r["pass"] = False
                r["excluded_by_reference"] = True
        results.append(r)

    n_pass_total = sum(1 for r in results if r.get("pass"))
    # cap to top max_out by best passing-conformation score
    passed = [r for r in results if r.get("pass")]
    passed.sort(key=lambda r: r["best_qualifying_score"] if r["best_qualifying_score"]
                is not None else 0.0)  # most negative first
    kept = passed[:max_out]
    kept_ids = {id(r) for r in kept}
    for r in results:
        r["kept_in_output"] = r.get("pass", False) and id(r) in kept_ids

    out_dir = os.path.abspath(args.out)
    os.makedirs(out_dir, exist_ok=True)
    # full per-conformation table (all ligands, manual-check format)
    # v0.4.3: written GZIP-COMPRESSED as `conformations.tsv.gz` (no plain
    # `.tsv`) - the table can be huge for big-library screening. `gunzip -c
    # conformations.tsv.gz` yields the SAME 10-column TSV. A stale plain
    # `conformations.tsv` left in the out dir by a pre-gz run is removed so
    # only the `.gz` remains.
    _plain_legacy = os.path.join(out_dir, "conformations.tsv")
    if os.path.isfile(_plain_legacy):
        os.remove(_plain_legacy)
    with gzip.open(os.path.join(out_dir, "conformations.tsv.gz"), "wt") as fh:
        fh.write("ligand\tpass\tkept\tHA\tpose\tscore(kcal/mol)\t"
                 "affinity_density(kcal/mol/HA)\tdist_to_bond_atom(A)\twin\tmeets_all\n")
        for r in results:
            lg = os.path.basename(r["file"]).replace("_out.pdbqt", "").replace(".pdbqt", "")
            for row in r.get("conformations", []):
                p = row["pose"]
                fh.write(f"{lg}\t{int(r.get('pass', False))}\t{int(r.get('kept_in_output', False))}\t"
                         f"{r.get('heavy_atoms', '')}\t{p}\t{row['score']}\t{row['density']}\t"
                         f"{row['dist_bond_A']}\t{int(p <= top_window)}\t{int(row['meets_all'])}\n")
    # per-ligand verdict table
    with open(os.path.join(out_dir, "ligand_verdicts.tsv"), "w") as fh:
        fh.write(f"# rule: a ligand passes if ANY top-{top_window} conformation has "
                 f"score <= {score_thr} AND density <= -{ad_thr} AND dist_bond_atom <= {dist_thr} A "
                 f"(covalent atom {tuple(round(v,3) for v in ref)})\n")
        if ref_bar is not None:
            fh.write(f"# reference-control: output additionally requires best passing conf "
                     f"<= {ref_bar:.3f} (reference={ref_name}, margin={ref_margin})\n")
        if n_pass_total > len(kept):
            fh.write(f"# cap: keeping top {len(kept)} of {n_pass_total} passing by best "
                     f"passing-conformation score (max_out={max_out})\n")
        fh.write("ligand\tpass\tkept\tn_poses\tvendor\ttarget_residue\tbond_atom\tbest_score\tbest_qualifying_score\t"
                 "qualifying_confs\tn_confs_meeting_all\n")
        ordered = sorted(results, key=lambda r: r["best_qualifying_score"]
                         if r.get("best_qualifying_score") is not None else 999.0)
        for r in ordered:
            lg = os.path.basename(r["file"]).replace("_out.pdbqt", "").replace(".pdbqt", "")
            _bid = r.get("bond_atom_ids")
            _bid_s = ";".join(map(str, _bid)) if _bid else "-"
            _res = r.get("target_residue", "") or "-"
            fh.write(f"{lg}\t{int(r.get('pass', False))}\t{int(r.get('kept_in_output', False))}\t"
                     f"{r.get('n_poses_parsed', '')}\t{r.get('vendor', '') or '-'}\t"
                     f"{_res}\t{_bid_s}\t"
                     f"{r.get('best_score', '')}\t"
                     f"{r.get('best_qualifying_score', '')}\t"
                     f"{','.join(map(str, r.get('qualifying_confs', []))) or '-'}\t"
                     f"{len(r.get('qualifying_confs', []))}\n")
    with open(os.path.join(out_dir, "results.jsonl"), "w") as fh:
        for r in results:
            fh.write(json.dumps(r, default=str) + "\n")

    n_kept = sum(1 for r in results if r.get("kept_in_output"))
    print(f"\n=== {n_pass_total}/{len(results)} ligand(s) pass the rule set  "
          f"(score <= {score_thr}, density <= -{ad_thr}, dist_bond_atom <= {dist_thr} A, "
          f"any top-{top_window} conf) ===")
    if ref_name:
        bar_txt = ("%.3f" % ref_bar) if ref_bar is not None else "n/a (reference failed base rules)"
        print(f"    reference-control: {ref_name} -> output bar <= {bar_txt}")
    if n_pass_total > len(kept):
        print(f"    cap: reporting top {len(kept)} of {n_pass_total} passing "
              f"(max_out={max_out})")
    for r in sorted(results, key=lambda r: r["best_qualifying_score"]
                    if r.get("best_qualifying_score") is not None else 999.0):
        lg = os.path.basename(r["file"]).replace("_out.pdbqt", "").replace(".pdbqt", "")
        mark = "PASS" if r.get("pass") else "fail"
        exc = "  [excluded: reference-control]" if r.get("excluded_by_reference") else ""
        confs = ",".join(map(str, r.get("qualifying_confs", []))) or "-"
        bestq = r.get("best_qualifying_score")
        bestq = f"{bestq}" if bestq is not None else "-"
        print(f"  {mark:4s} {lg:30s} best {r.get('best_score')}  "
              f"best_passing {bestq}  qual_confs: {confs}{exc}")
    print(f"\nreports: {out_dir}/conformations.tsv.gz  {out_dir}/ligand_verdicts.tsv  "
          f"{out_dir}/results.jsonl")
    return 0
