"""Compare per-ligand best scores: 2023 Vina-1.1.2 outputs vs a GPU run."""
from __future__ import annotations
import csv, os


def best_2023(pose_dir: str, ligands: dict) -> dict:
    from pocketvina import pdbqt as _pv
    from .analyze import _find_pose_file
    out = {}
    for lid in ligands:
        p = _find_pose_file(pose_dir, lid)
        if not p:
            continue
        raw = open(p, "rb").read()
        ms = _pv.parse_modes(raw)
        out[lid] = min(m.affinity for m in ms) if ms else float("nan")
    return out


def best_from_atlas(results_dir: str, ligands: dict) -> dict:
    from pocketvina import Results
    res = Results(results_dir)
    pairs = res.pairs()
    out = {}
    for lid in ligands:
        row = pairs[pairs["ligand_id"] == lid]
        if row is not None and len(row):
            out[lid] = float(row.iloc[0]["vina"])
    return out


def run_compare(args) -> int:
    ligands = {}
    with open(args.smiles) as f:
        for row in csv.DictReader(f):
            n = (row.get("molecule_name") or "").strip()
            if n:
                ligands[n] = True
    b2023 = best_2023(args.pose_dir_2023, ligands)
    bnew = {}
    # Preferred: read the NEW run's PDBQT pose files (works for CPU-Vina & any *_out.pdbqt run).
    if getattr(args, "pose_dir_new", None) and os.path.isdir(args.pose_dir_new):
        bnew = best_2023(args.pose_dir_new, ligands)
    # Fallback: PocketVina atlas JSON
    if not bnew and args.results:
        try:
            bnew = best_from_atlas(args.results, ligands)
        except Exception as e:
            print("atlas read failed:", e)
    os.makedirs(args.out, exist_ok=True)
    path = os.path.join(args.out, "score_compare.tsv")
    with open(path, "w") as f:
        f.write("ligand\tbest_2023_vina1.1.2\tbest_gpu_run\tdelta\n")
        for lid in sorted(b2023):
            n = bnew.get(lid, float("nan"))
            d = (n - b2023[lid]) if n == n else float("nan")
            f.write(f"{lid}\t{b2023[lid]}\t{n}\t{d}\n")
    print(path)
    return 0
