"""SCARdock — PocketVina 0.3.0 binding-site module (P2Rank).

Defines the docking box from P2Rank (PocketVina 0.3.0's pocket-detection
engine, P2Rank 2.5.x) site predictions instead of a hand-picked box:

  pocket selection  -> by rank (top-N) or by required residue (e.g. the
                       Cys of a Cys->Gly covalent-warhead variant)
  box definition    -> residue C-alpha bounding box of the pocket's
                       residue_ids, padded by `pad` (Ang), clamped to
                       [min_size, max_size] (Vina hard max is 30 A)

Engine-independent: the resulting (center, size) pair feeds any SCARdock
engine (vinact, SCARdock-gpu (AutoDock-GPU v1.6), PocketVina-GPU).

P2Rank must be installed (e.g. `pocketvina setup p2rank` or a
p2rank-2.5.x directory) and Java >= 11 (tested with Java 17).
"""

from __future__ import annotations

import csv
import glob
import gzip
import io
import json
import math
import os
import re
import shutil
import subprocess
from dataclasses import dataclass, asdict
from typing import List, Optional, Tuple

__all__ = [
    "Pocket",
    "find_p2rank",
    "predict_pockets",
    "select_pocket",
    "residue_centers",
    "pocket_to_box",
    "warn_box_size_30",
    "run_sites",
]

MIN_SIZE = 10.0      # Ang, smallest box edge we emit (Vina works down to ~8)
MAX_SIZE = 30.0      # Ang, Vina hard maximum
DEFAULT_PAD = 2.0    # Ang padding around the residue C-alpha cloud


def warn_box_size_30(size, tag: str = "box") -> None:
    """v0.4.3 (Vina manual): loud 30x30x30 Angstrom guidance check.

    Per the Vina manual, search spaces BIGGER than 30x30x30 should be
    avoided UNLESS --exhaustiveness is increased.  Called in both `sites`
    and `dock` as soon as a box size is known:

      * ANY dimension > 30  -> a LOUD warning, printed to BOTH stdout and
        stderr (Vina still runs, the docking is just less reliable);
      * any dimension == 30 -> the same text, filed as a milder advisory.

    NOT a hard error: we recommend shrinking the box (tighter site /
    expansion) or raising --exhaustiveness, then continue.
    """
    import sys as _sys
    dims = [float(x) for x in list(size)]
    over = [d for d in dims if d > 30.0 + 1e-9]
    equal = [d for d in dims if abs(d - 30.0) <= 1e-9]
    if not (over or equal):
        return
    size_txt = "x".join(("%g" % d) if d == int(d) else ("%.3g" % d) for d in dims)
    verb = "exceeds" if over else "reaches"
    body = (
        "box size %s A %s the 30x30x30 Angstrom guidance: per the Vina manual, "
        "search spaces bigger than 30x30x30 should be AVOIDED UNLESS "
        "--exhaustiveness is increased. Vina will still run, but the docking is "
        "LESS RELIABLE over a box this large. RECOMMEND shrinking the box "
        "(tighter site/expansion) or raising --exhaustiveness."
        % (size_txt, verb)
    )
    header = "WARNING" if over else "ADVISORY"
    text = "[%s] %s: %s" % (tag, header, body)
    print(text, flush=True)
    print(text, file=_sys.stderr, flush=True)


@dataclass
class Pocket:
    name: str
    rank: int
    score: float
    probability: float
    sas_points: int
    surf_atoms: int
    center: Tuple[float, float, float]
    residues: Tuple[str, ...]  # e.g. ("A_241", "A_242", "B_17")

    @property
    def residue_ids(self) -> Tuple[str, ...]:
        return self.residues


def find_p2rank(explicit: Optional[str] = None,
                home: Optional[str] = None) -> str:
    """Locate a P2Rank 2.5.x install root (dir containing `prank`)."""
    cands = []
    if explicit:
        cands.append(explicit)
    home = home or os.path.expanduser("~")
    cands += [
        os.path.join(home, ".cache", "pocketvina", "p2rank-2.5.1"),
    ]
    for d in sorted(glob.glob(os.path.join(home, ".cache", "pocketvina", "p2rank-*"))):
        cands.append(d)
    for c in cands:
        if c and os.path.isfile(os.path.join(c, "prank")) \
                and os.path.isfile(os.path.join(c, "bin", "p2rank.jar")):
            return c
    raise FileNotFoundError(
        "P2Rank not found (looked for a dir containing prank + bin/p2rank.jar: "
        f"{cands}). Install with: pocketvina setup p2rank")


def _find_java(explicit: Optional[str] = None) -> str:
    if explicit:
        if not os.path.isfile(explicit):
            raise FileNotFoundError(f"java not found: {explicit}")
        return explicit
    for c in (shutil.which("java"),
              "/usr/lib/jvm/java-17/bin/java",
              "/usr/bin/java"):
        if c and os.path.isfile(c):
            return c
    raise FileNotFoundError("java not found (P2Rank needs Java >= 11)")


def predict_pockets(protein: str, p2rank_root: Optional[str] = None,
                    out_dir: Optional[str] = None,
                    java: Optional[str] = None,
                    timeout: int = 1800,
                    log: bool = True) -> List[Pocket]:
    """Run P2Rank `prank predict` on one protein; return ranked pockets."""
    protein = os.path.abspath(protein)
    if not os.path.isfile(protein):
        raise FileNotFoundError(protein)
    root = find_p2rank(p2rank_root)
    java_bin = _find_java(java)
    out_dir = out_dir or os.path.join(os.path.dirname(protein) or ".",
                                      "p2rank_sites")
    # P2Rank resolves the dataset path against ITS OWN cwd (which we set to
    # out_dir), so a relative --out becomes a doubled path (outdir/outdir/...).
    # Always work with an absolute path here.
    out_dir = os.path.abspath(out_dir)
    os.makedirs(out_dir, exist_ok=True)
    stem = os.path.splitext(os.path.basename(protein))[0]
    ds = os.path.join(out_dir, "dataset.ds")
    with open(ds, "w") as fh:
        fh.write(protein + "\n")
    cmd = [java_bin, "prank", "predict", ds, "-o", out_dir,
           "--p2rank", root, "--p2rank_home", root]
    # P2Rank 2.5.x launcher: `bash <root>/prank predict <ds> -o <dir>`
    prank = os.path.join(root, "prank")
    cmd = ["/bin/bash", prank, "predict", ds, "-o", out_dir]
    if log:
        print(f"[sites] P2Rank predict on {protein} (root={root})", flush=True)
    proc = subprocess.run(cmd, capture_output=True, text=True,
                          timeout=timeout, cwd=out_dir)
    tail = (proc.stdout or "") + (proc.stderr or "")
    if proc.returncode != 0:
        raise RuntimeError(f"P2Rank failed (rc={proc.returncode}): {tail[-1500:]}")
    csv_path = os.path.join(out_dir, f"{stem}_predictions.csv")
    if not os.path.isfile(csv_path):
        # fall back to any *_predictions.csv written this run
        hits = sorted(glob.glob(os.path.join(out_dir, "*_predictions.csv")),
                      key=os.path.getmtime)
        if not hits:
            raise RuntimeError(
                f"P2Rank finished but {csv_path} is missing.\nTail of log:\n{tail[-1500:]}")
        csv_path = hits[-1]
    return _parse_predictions(csv_path)


def _parse_predictions(path: str) -> List[Pocket]:
    rows: List[Pocket] = []
    with open(path, newline="") as fh:
        for rec in csv.reader(fh):
            if not rec or rec[0].strip().lower().startswith("name"):
                continue
            name = rec[0].strip()
            rank = int(float(rec[1]))
            score = float(rec[2])
            prob = float(rec[3])
            sas = int(float(rec[4]))
            surf = int(float(rec[5]))
            c = tuple(float(x) for x in rec[6:9])
            res = tuple(r.strip() for r in rec[9].split() if r.strip())
            rows.append(Pocket(name, rank, score, prob, sas, surf, c, res))
    rows.sort(key=lambda p: p.rank)
    return rows


def select_pocket(pockets: List[Pocket], top_n: int = 5,
                  residue: Optional[str] = None,
                  probability: float = 0.0,
                  required_residues: Optional[List[str]] = None,
                  scar_site: Optional[str] = None,
                  residues: Optional[List[str]] = None,
                  site_point: Optional[Tuple[float, float, float]] = None,
                  warn_gap: float = 8.0,
                  fail_gap: float = 16.0
                  ) -> Tuple[Pocket, List[str], float]:
    """Choose the docking pocket; may EXPAND it to include required residues.

    - `scar_site` (e.g. "A_241"): the COVALENT residue (Cys->Gly variant).
      The selected pocket MUST cover it: first we look for a predicted pocket
      that already contains it (best rank wins); if none does, we take the
      pocket whose center is CLOSEST to the site (its C-alpha/bonding atom,
      given as `site_point`) and EXPAND its residue set with the site residue
      plus any `residues`. The pocket-to-site distance is returned so the
      caller can warn ("might not be the correct pocket") and the expansion
      is recorded in the box record.
    - `residues`: additional residues to force into the pocket definition
      (same expansion rule).
    - `residue`/`required_residues`: legacy spellings (same behavior as the
      exact-membership branch).
    - else: rank order, filtered by `probability` minimum.

    Returns (pocket, added_residues, site_dist_A).
    """
    if not pockets:
        raise ValueError("no pockets predicted")

    def _key(r: str) -> str:
        return r.strip().upper()

    def _dist(p: Pocket, pt: Tuple[float, float, float]) -> float:
        return sum((p.center[i] - pt[i]) ** 2 for i in range(3)) ** 0.5

    # unified list of residues the pocket must cover
    cover: List[str] = []
    if scar_site:
        cover.append(_key(scar_site))
    if residues:
        cover += [_key(r) for r in residues]
    if residue:                       # legacy
        cover.append(_key(residue))
    if required_residues:             # legacy
        cover += [_key(r) for r in required_residues]

    def _has(p: Pocket, ids: List[str]) -> bool:
        have = {_key(r) for r in p.residues}
        return all(i in have for i in ids)

    if cover:
        hits = [p for p in pockets if _has(p, cover)]
        if hits:
            chosen = min(hits, key=lambda p: p.rank)
            d = _dist(chosen, site_point) if site_point else 0.0
            return chosen, [], d
        # no pocket contains the required residue(s): pick the CLOSEST pocket
        # (by center -> site point when available, else center -> pocket-center
        # of the highest-ranked pocket as a neutral fallback) and expand it.
        if site_point is not None:
            chosen = min(pockets, key=lambda p: _dist(p, site_point))
            d = _dist(chosen, site_point)
        else:  # no geometric reference: rank-1 pocket, expansion recorded
            chosen = min(pockets, key=lambda p: p.rank)
            d = -1.0
        if d >= 0 and d > fail_gap:
            raise LookupError(
                f"pocket {chosen.name} (rank {chosen.rank}) is {d:.1f} A from the "
                f"required site residue(s) {cover} - it is very likely the WRONG "
                f"pocket. Check the protein / SCAR structure, or pass the site "
                f"residue explicitly (e.g. --scar-site A_241).")
        added = [_key(r) for r in cover
                 if all(_key(r) != _key(x) for x in chosen.residues)]
        return chosen, added, d

    ok = [p for p in pockets if p.probability >= probability] or list(pockets)
    ok = ok[:top_n]
    chosen = min(ok, key=lambda p: p.rank)
    d = _dist(chosen, site_point) if site_point else 0.0
    return chosen, [], d


_RE_HET = re.compile(
    r"^(?:ATOM|HETATM)\s+\d+\s+(\S+)\s+(\S+)\s+(\S{1,2})\s+(\d+)\S?"
    r"\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)"
)
_RE_CA = re.compile(r"^(CA|CB|C)$")


def residue_centers(structure: str) -> dict:
    """Map 'CHAIN_SEQRES' -> C-alpha (or Cβ) coordinate per residue.

    Accepts fixed-column PDB and token-layout PDBQT (ADFR/Vina-prepared),
    since both put chain and resseq as independent tokens after resname.
    Insertion codes are ignored in keys.
    """
    out: dict[str, List[Tuple[float, float, float]]] = {}
    with open(structure, errors="replace") as fh:
        for line in fh:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            m = _RE_HET.match(line)
            if not m:
                continue
            name = m.group(1).rstrip(".").split(".")[0]
            if not _RE_CA.match(name):
                continue
            chain = (m.group(3) or "A").strip().upper()
            resseq = m.group(4)
            x, y, z = float(m.group(5)), float(m.group(6)), float(m.group(7))
            out.setdefault(f"{chain}_{resseq}", []).append((x, y, z))
    return out


def pocket_to_box(pocket: Pocket, structure: str,
                  pad: float = DEFAULT_PAD,
                  min_size: float = MIN_SIZE,
                  max_size: float = MAX_SIZE,
                  max_radius: float = 8.0,
                  ref_point: Optional[Tuple[float, float, float]] = None,
                  center_override: Optional[Tuple[float, float, float]] = None,
                  force_residues: Optional[List[str]] = None
                  ) -> Tuple[Tuple[float, float, float], Tuple[float, float, float]]:
    """Box anchored on the P2Rank pocket surface center.

    Take the pocket's residue C-alpha/beta coordinates within `max_radius`
    of that anchor (a residue list can span a whole loop — far residues are
    excluded), bounding box of the in-range cloud + `pad` on every side,
    clamped to [min_size, max_size].

    COVALENT-SITE RULE: if `ref_point` (the covalent residue's bonding atom,
    e.g. Cys SG or the PYR C2) is given, it is ALWAYS included in the point
    cloud — the distance from the covalent residue to the site center is a
    reference for the box extent per axis, so the warhead-approach region is
    never cut off.

    FORCE-INCLUSION: `force_residues` (the SCAR site residue and any
    user-forced residues added to the pocket definition) are ALWAYS part of
    the point cloud, regardless of `max_radius` — this is the "expand the
    pocket to include the residue" path (instead of simply stretching the
    box by coordinates, the residue itself defines the extent).
    Falls back to (anchor, min_size) when nothing is in range
    and no ref_point was given. Returns (center, size).
    """
    anchor = tuple(center_override or pocket.center)
    centers = residue_centers(structure)
    forced = {(r or "").strip().upper() for r in (force_residues or [])}
    pts: List[Tuple[float, float, float]] = []
    for r in pocket.residues:
        key = (r or "").strip().upper()
        for p in centers.get(key, []):
            if key in forced:        # site/residues in the pocket definition: always in
                pts.append(p)
                continue
            d2 = sum((p[i] - anchor[i]) ** 2 for i in range(3))
            if d2 <= max_radius * max_radius:
                pts.append(p)
    # site residues that were EXPANDED into the pocket (not in its residue list)
    for key in forced:
        for p in centers.get(key, []):
            if key not in {(r or "").strip().upper() for r in pocket.residues}:
                pts.append(p)
    # covalent bonding atom is always in scope
    if ref_point is not None:
        rp = tuple(float(v) for v in ref_point)
        pts.append(rp)
    if not pts:
        s = (min_size, min_size, min_size)
        return (round(anchor[0], 3), round(anchor[1], 3), round(anchor[2], 3)), s
    lo = [min(p[i] for p in pts) for i in range(3)]
    hi = [max(p[i] for p in pts) for i in range(3)]
    lo = [v - pad for v in lo]
    hi = [v + pad for v in hi]
    # clamp sizes; keep the center of the padded cloud
    # v0.4.3 (user item 2): CEILING-ROUND the box SIZES to integral Angstrom
    # (e.g. 18.408 A extent -> 19 A) so the Vina grid is a whole-number size;
    # the CENTER (mid) is left unrounded.  Applies to both the pocket-derived
    # extent and the scar-site expansion union (both flow through `hi/lo`).
    sizes = []
    ctr = []
    for i in range(3):
        span = hi[i] - lo[i]
        mid = 0.5 * (lo[i] + hi[i])
        span = max(min_size, min(max_size, span))
        sizes.append(int(math.ceil(round(span, 3))))
        ctr.append(round(mid, 3))
    return (ctr[0], ctr[1], ctr[2]), (sizes[0], sizes[1], sizes[2])


def _parse_site(s: str) -> Tuple[str, str]:
    """'A_241' -> ('A', '241'); 'A_241A' keeps the insert code."""
    chain, _, seq = s.strip().partition("_")
    if not chain or not seq:
        raise ValueError(f"site residue must be CHAIN_SEQ, e.g. A_241 (got {s!r})")
    return chain.upper(), seq


def lookup_bond_atom(structure: str, chain: str, resseq: str,
                     atom_name: Optional[str] = None) -> Optional[Tuple[str, Tuple[float, float, float]]]:
    """Find the bonding atom of residue CHAIN/RESEQ in a PDB/PDBQT.

    atom_name defaults per residue type (CYS->SG, SER->OG, ...); returns
    (atom_name, (x, y, z)) or None."""
    resname = None
    with open(structure, errors="replace") as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            t = line.split()
            if len(t) >= 9 and t[2] == chain and t[4] == str(resseq):
                resname = t[3]
                break
    if atom_name is None:
        if resname is None:
            return None
        from .scar import resolve_bond_atom
        atom_name = resolve_bond_atom(resname, None)
    with open(structure, errors="replace") as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            t = line.split()
            if len(t) >= 9 and t[2] == chain and t[4] == str(resseq) \
                    and t[3] == atom_name:
                return atom_name, (float(t[5]), float(t[6]), float(t[7]))
    return None


def run_sites(protein: str, out_dir: str,
              p2rank_root: Optional[str] = None,
              java: Optional[str] = None,
              top_n: int = 5,
              residue: Optional[str] = None,
              probability: float = 0.0,
              pad: float = DEFAULT_PAD,
              max_radius: float = 8.0,
              ref_xyz: Optional[Tuple[float, float, float]] = None,
              scar_site: Optional[str] = None,
              residues: Optional[List[str]] = None,
              bond_atom: Optional[str] = None,
              warnings: Optional[List[str]] = None) -> dict:
    """One-shot: predict pockets, select (must cover the SCAR site), build box.

    POCKET RULE (SCAR/covalent cases): the pocket MUST include the covalent
    residue (`scar_site`, e.g. A_241) plus any `residues`. If no predicted
    pocket already contains them, the CLOSEST pocket is taken and its residue
    set is EXPANDED to include the required ones (recorded as 'expanded' in
    the box JSON). The pocket-to-site distance is reported: if it is large
    (>{max_radius} A) we warn that it may be the wrong pocket; if it is very
    large (>{2*max_radius} A) we refuse.
    """
    import sys as _sys
    def _warn(msg: str) -> None:
        print(f"[sites] WARNING: {msg}", file=_sys.stderr)
        if warnings is not None:
            warnings.append(msg)

    os.makedirs(out_dir, exist_ok=True)
    pockets = predict_pockets(protein, p2rank_root=p2rank_root,
                              out_dir=out_dir, java=java)

    # --- bonding atom point: --ref-xyz/--bonding-atom-xyz > scar dir > lookup
    ref_point = tuple(float(v) for v in ref_xyz) if ref_xyz else None
    ref_source = "--bonding-atom-xyz" if ref_xyz else None
    if ref_point is None and scar_site:
        ch, seq = _parse_site(scar_site)
        hit = lookup_bond_atom(protein, ch, seq, bond_atom)
        if hit:
            ref_point, ref_source = hit[1], f"lookup:{protein} {ch}{seq} {hit[0]}"

    # --- pocket selection: must cover scar_site (+ residues); else closest+expand
    chosen, added, site_dist = select_pocket(
        pockets, top_n=top_n, residue=residue, probability=probability,
        scar_site=scar_site, residues=residues,
        site_point=(ref_point if ref_point is not None
                    else None),
        warn_gap=max_radius, fail_gap=2.0 * max_radius)
    cover = []
    if scar_site:
        cover.append(scar_site.strip().upper())
    cover += [(r or "").strip().upper() for r in (residues or [])]
    force = [r for r in cover if r]

    if site_dist >= 0:
        if site_dist > 2.0 * max_radius:
            pass  # select_pocket already raised
        elif site_dist > max_radius:
            _warn(f"pocket {chosen.name} center is {site_dist:.1f} A from the "
                  f"SCAR site ({scar_site or 'forced residues'}) — larger than "
                  f"max-radius {max_radius:.1f} A. It may be the wrong pocket; "
                  f"the box was EXPANDED to include the site. Verify visually.")
    if added:
        _warn(f"no predicted pocket contains {', '.join(added)}; pocket "
              f"{chosen.name} EXPANDED with {', '.join(added)} "
              f"(site distance {site_dist:.1f} A).")

    center, size = pocket_to_box(chosen, protein, pad=pad,
                                 max_radius=max_radius, ref_point=ref_point,
                                 force_residues=force)
    # v0.4.3: Vina 30x30x30 guidance (any dim > 30 -> loud warning; == 30 -> advisory)
    warn_box_size_30(size, tag="sites")
    records = [
        {
            "name": p.name, "rank": p.rank, "score": p.score,
            "probability": p.probability, "center": list(p.center),
            "residues": list(p.residues),
        } for p in pockets
    ]
    sites_csv = os.path.join(out_dir, "p2rank_sites.csv")
    with open(sites_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "rank", "score", "probability",
                    "center_x", "center_y", "center_z", "residues"])
        for r in records:
            w.writerow([r["name"], r["rank"], r["score"], r["probability"],
                        *r["center"], " ".join(r["residues"])])
    final_residues = [r for r in chosen.residues]
    for a in added:
        if a not in [x.strip().upper() for x in final_residues]:
            final_residues.append(a)
    sel = []
    if scar_site:
        sel.append(f"scar-site {scar_site}")
    if residues:
        sel.append("residues " + ",".join(residues))
    if residue:
        sel.append(residue)
    sel_text = "; ".join(sel) or f"top-{top_n} by rank"
    if added:
        sel_text += f"; pocket EXPANDED with {','.join(added)}"
    box = {
        "program": "SCARdock", "module": "sites (P2Rank, PocketVina 0.3.0)",
        "engine": "P2Rank 2.5.x (pocket detection)",
        "protein": os.path.abspath(protein),
        "pocket": chosen.name, "rank": chosen.rank,
        "score": chosen.score, "probability": chosen.probability,
        "selection": sel_text,
        "scar_site": scar_site,
        "forced_residues": force,
        "expanded": list(added),
        "residues": final_residues,
        "site_distance_A": (round(site_dist, 3) if site_dist >= 0 else None),
        "center": list(center), "size": list(size),
        "pad_ang": pad, "min_size": MIN_SIZE, "max_size": MAX_SIZE,
        "max_radius_ang": max_radius,
        "ref_bond_atom": (list(ref_point) if ref_point is not None else None),
        "ref_atom_source": ref_source,
        "ref_note": ("bonding atom included in the box; its distance to the "
                     "site center sets the per-axis extent"
                     if ref_point is not None else
                     "no covalent bonding atom given (non-covalent case, or "
                     "pass --scar / --bonding-atom-xyz)"),
        "all_pockets": records,
    }
    box_json = os.path.join(out_dir, "site_box.json")
    with open(box_json, "w") as fh:
        json.dump(box, fh, indent=2)
    return {
        "n_pockets": len(pockets),
        "pocket": chosen.name, "rank": chosen.rank,
        "center": list(center), "size": list(size),
        "scar_site": scar_site,
        "expanded": list(added),
        "site_distance_A": (round(site_dist, 3) if site_dist >= 0 else None),
        "sites_csv": sites_csv, "box_json": box_json,
    }
