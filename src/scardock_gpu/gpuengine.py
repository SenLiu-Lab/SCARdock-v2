"""SCARdock-gpu docking engine (wrapper for the AutoDock-GPU v1.6 backend).

Naming rule (user, 2026-11-07): the NEW GPU code is called **SCARdock-gpu**.
Never refer to it as "vina-gpu"/"AD4-gpu" in user-facing text.

SCARdock-gpu docks each ligand against a PRE-GENERATED set of grid maps
(AutoDock 4.2.6 force-field maps + electrostatics + desolvation), produced
separately (e.g. ADFRsuite autogrid). The box is defined at map-generation
time (scar.json box), not at docking time.

Outputs normalized to the SCARdock convention:
  <OUT>/<name>_out.pdbqt   best pose (single-mode file, Vina-style compatible)
  <OUT>/engine_scores.json {name: {engine, best, basis, runs, evals_per_run}}

Score basis for AutoDock-GPU v1.6 = inter + intra (includes internal strain);
it is NOT comparable in absolute value to Vina scores. Use the reference-
anchored filter (analyze --ref) or the SCARdock-gpu benchmark defaults.
"""
from __future__ import annotations

import glob
import json
import os
import re
import shutil
import subprocess
import sys


def find_gpu_bin(arg_bin=None) -> str:
    """Resolve the SCARdock-gpu backend binary (AutoDock-GPU v1.6)."""
    return _gpu_bin_cands(arg_bin)[0]


def _gpu_bin_cands(arg_bin=None) -> list:
    """All candidate v1.6 binaries in priority order (first = default)."""
    cands = []
    if arg_bin:
        cands.append(arg_bin)
    env = os.environ.get("SCARDOCK_GPU_BIN")
    if env:
        cands.append(env)
    home = os.path.expanduser("~")
    cands += [
        os.path.join(home, "AutoDockVina-GPU-v1.6_linux_x64_cuda12_128wi"),
        os.path.join(home, "AutoDock-GPU", "AutoDock-GPU-v1.6", "bin", "autodock_gpu_128wi"),
        os.path.join(home, "adg_build", "AutoDock-GPU-1.6", "bin", "autodock_gpu_128wi"),
    ]
    seen = set()
    cands = [c for c in cands if c and not (c in seen or seen.add(c))]
    avail = [c for c in cands if os.path.exists(c) and os.access(c, os.X_OK)]
    if avail:
        return avail
    found = shutil.which("autodock_gpu") or shutil.which("AutoDockVina-GPU")
    if found:
        return [found]
    raise FileNotFoundError(
        "SCARdock-gpu backend binary not found. Set --gpu-bin or SCARDOCK_GPU_BIN "
        "(an AutoDock-GPU v1.6 executable for YOUR GPU architecture).")


def find_gridfld(arg_fld=None) -> str:
    cands = [arg_fld, os.environ.get("SCARDOCK_GRIDFLD")]
    for c in cands:
        if c and os.path.exists(c):
            return c
    raise FileNotFoundError(
        "SCARdock-gpu needs grid maps (--gridfld or SCARDOCK_GRIDFLD): a .fld file "
        "plus affinity/electrostatics/desolvation maps (generated outside SCARdock, "
        "e.g. with ADFRsuite autogrid; box must match scar.json center/size).")


def _stage_ligands(args, outdir) -> list:
    from .dock import _vina_staged_ligands
    return _vina_staged_ligands(args, outdir)


def _parse_gpu_best(xml_path: str) -> float | None:
    """Best free_NRG_binding (v1.6 binding-energy estimate) over runs."""
    import xml.etree.ElementTree as ET
    try:
        root = ET.parse(xml_path).getroot()
    except Exception:
        return None
    best = None
    for run in root.iter("run"):
        f = run.find("free_NRG_binding")
        if f is not None and f.text:
            try:
                v = float(f.text)
            except ValueError:
                continue
            best = v if best is None else min(best, v)
    return best


def _parse_dlg_best(dlg_path: str) -> float | None:
    try:
        txt = open(dlg_path, errors="replace").read()
    except Exception:
        return None
    vals = [float(x) for x in re.findall(
        r"Estimated Free Energy of Binding\s*=\s*\+?(-?\d+\.\d+)", txt)]
    if not vals:
        vals = [float(x) for x in re.findall(r"Best inter \+ intra\s+(-?\d+\.\d+)", txt)]
    return min(vals) if vals else None


def run_docking_gpu(args) -> int:
    """SCARdock-gpu engine (engine='gpu'): one docking call per ligand."""
    import sys as _sys
    cands = _gpu_bin_cands(getattr(args, "gpu_bin", None))
    binf = cands[0]
    fld = os.path.abspath(find_gridfld(getattr(args, "gridfld", None)))
    outdir = os.path.join(args.out, "posix_out")
    runs_root = os.path.join(args.out, "engine_runs")
    os.makedirs(outdir, exist_ok=True)
    have = _stage_ligands(args, args.out)
    n_runs = int(getattr(args, "runs", 5) or 5)
    n_evs = int(getattr(args, "evs", 300000) or 300000)
    seeds = getattr(args, "seeds", "42,25,46") or "42,25,46"
    gpu_idx = int(getattr(args, "gpu_idx", 1) or 1)
    env = os.environ.copy()
    for extra in ("/usr/local/cuda-12.4/lib64", "/usr/local/cuda/lib64"):
        if os.path.isdir(extra):
            env.setdefault("LD_LIBRARY_PATH", "")
            env["LD_LIBRARY_PATH"] = extra + ":" + env.get("LD_LIBRARY_PATH", "")
    engine_label = "AutoDock-GPU v1.6 (SCARdock-gpu)"
    timeout_s = int(getattr(args, "ligand_timeout", 0) or 0)
    import time as _t
    scores = {}
    nfail = 0

    def _try_ligand(name, lpdbqt, wdir):
        """Dock one ligand, trying candidate binaries in order (per-ligand
        fallback: one v1.6 build can crash on a ligand another handles -- or
        "succeed" with rc=0 while producing no pose; that counts as a failure
        for fallback purposes too).
        Returns (bin_used, t_sec, ok, note)."""
        base = ["-L", os.path.abspath(lpdbqt), "-M", fld, "-N", name,
                "-n", str(n_runs), "-e", str(n_evs), "-s", seeds,
                "-D", str(gpu_idx), "--gbest", "1"]
        last = None
        for c in cands:
            t0 = _t.time()
            try:
                r = subprocess.run([c] + base, cwd=wdir, env=env,
                                   timeout=(timeout_s if timeout_s > 0 else None))
            except subprocess.TimeoutExpired:
                return c, round(_t.time() - t0, 2), False, f"timeout>{timeout_s}s"
            dt = round(_t.time() - t0, 2)
            if r.returncode == 0:
                poses = glob.glob(os.path.join(wdir, name + "*best*.pdbqt"))
                if poses:
                    return c, dt, True, ""
                last = "empty-result"
            else:
                last = f"rc={r.returncode}"
            tail = "retrying next binary" if c != cands[-1] else "no more binaries"
            print(f"[gpu] {name} FAIL {last} (bin {os.path.basename(c)}); {tail}",
                  file=_sys.stderr)
        return cands[0], 0.0, False, f"last={last}"

    for name, lpdbqt in have:
        wdir = os.path.join(runs_root, name)
        os.makedirs(wdir, exist_ok=True)
        print(f"[gpu] {name} (box from maps: {fld})", file=_sys.stderr)
        bin_used, t_sec, ok, note = _try_ligand(name, lpdbqt, wdir)
        if not ok:
            print(f"[gpu] {name} FAIL ({note})", file=_sys.stderr)
            nfail += 1
            continue
        import shutil as _sh
        best_f = os.path.join(wdir, name + "-best.pdbqt")
        if not os.path.exists(best_f):
            g = sorted(glob.glob(os.path.join(wdir, name + "*best*.pdbqt")))
            best_f = g[0] if g else None
        outp = os.path.join(outdir, name + "_out.pdbqt")
        if best_f:
            _sh.copyfile(best_f, outp)
        best_score = None
        xml_c = os.path.join(wdir, name + ".xml")
        if os.path.exists(xml_c):
            best_score = _parse_gpu_best(xml_c)
        dlg_c = os.path.join(wdir, name + ".dlg")
        if best_score is None and os.path.exists(dlg_c):
            best_score = _parse_dlg_best(dlg_c)
        label = engine_label if bin_used == cands[0] else \
            f"{engine_label} [via {os.path.basename(bin_used)}]"
        scores[name] = {
            "engine": label,
            "best": best_score,
            "basis": "free_NRG_binding (AutoDock-4.2.6 FF binding-energy estimate; "
                     "NOT Vina-scale)",
            "runs": n_runs, "evals_per_run": n_evs, "seeds": seeds,
            "t_sec": t_sec,
        }
    with open(os.path.join(outdir, "engine_scores.json"), "w") as f:
        json.dump(scores, f, indent=1)
    print(f"done. {len(have) - nfail}/{len(have)} ligands OK (SCARdock-gpu) -> {outdir}")
    return 0 if nfail == 0 else 2


def auto_engine(args) -> str:
    """engine='auto': SCARdock-gpu when binary+maps(+GPU) resolve, else CPU Vina."""
    try:
        find_gpu_bin(getattr(args, "gpu_bin", None))
        find_gridfld(getattr(args, "gridfld", None))
        if shutil.which("nvidia-smi") is not None:
            return "gpu"
    except FileNotFoundError:
        pass
    return "vina"
