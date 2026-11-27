"""Receptor PDBQT preparation for the SCARdock protocol.

Wraps the protein-side preparation step (add hydrogens, assign charges,
cleanup) so the protocol is self-contained:

    scardock scarify --pdb-id 3DZ5 --scar-site 68 ... --out-dir scar
    scardock receptor --scar scar            # -> scar/receptor.pdbqt
    scardock dock     --scar scar --receptor-pdbqt scar/receptor.pdbqt ...

Backends (first found wins, or --bin / --receptor-bin to force one):

  1. ADFRsuite 1.0  ``prepare_receptor``  (recommended; the 2023 protocol
     used ``-U nphs_lps_waters_nonstdres_deleteAltB`` with polar-H handling)
  2. MGLTools       ``prepare_receptor4.py`` (via the MGLTools ``pythonsh``)

If neither is installed, a clear error explains how to point SCARdock at it
(env SCARDOCK_ADFR_BIN / SCARDOCK_MGLTOOLS), keeping the package
installable on machines that prepare receptors out-of-band.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import sys


# The SCARdock receptor recipe (ADFRsuite prepare_receptor).
#
# Polar-H handling is ALWAYS ON for consistency with the ligand side
# (dbprep: AddHs -> meeko keeps polar H, drops non-polar H):
#   -A hydrogens
#       ADD hydrogens — always (ADFR: repair type "add hydrogens").
#       Unlike "checkhydrogens" (only-if-absent) this makes the result
#       deterministic for ANY input state; unlike "bonds_hydrogens" (which
#       also rebuilds bonds) it does not trip ADFR's same-coordinate guard
#       on heavy-atom-only inputs. Verified: works on both H-free (scar.pdb)
#       and H-carrying (pymolH) inputs, output polar-H-only in both cases.
#   -U nphs_lps_waters_nonstdres_deleteAltB
#       REMOVE non-polar hydrogens (keep polar H) + merge charges,
#       remove lone pairs, waters, non-standard-residue chains, alt-B atoms
# Net effect, always: the PDBQT carries polar H only — the same convention
# meeko uses for ligands, so ligand-receptor scoring and the N->C distance
# bar see a consistent hydrogenation on both sides.
RECIPES = {
    "adfr": ["-U", "nphs_lps_waters_nonstdres_deleteAltB", "-A", "hydrogens"],
    "mgl":  ["-U", "nphs_lps_waters_nonstdres_deleteAltB", "-A", "hydrogens"],
}

_ADFR_SEARCH = [
    os.environ.get("SCARDOCK_ADFR_BIN"),
    "/usr/local/bin/prepare_receptor",
    "/opt/bin/prepare_receptor",
    shutil.which("prepare_receptor"),
]

_MGL_SEARCH = [
    os.environ.get("SCARDOCK_MGLTOOLS"),
    "/usr/local/mgltools_x86_64Linux2_1.5.6",
    "/opt/mgltools_x86_64Linux2_1.5.6",
]


def find_backend(explicit=None):
    """Return (kind, cmd_prefix) for the first usable backend.

    kind is 'adfr' (argv: prepare_receptor -r IN -o OUT ...) or
    'mgl' (argv: pythonsh prepare_receptor4.py -r IN -o OUT ...).
    """
    if explicit:
        if os.path.basename(explicit).endswith(".py"):
            base = os.path.dirname(os.path.dirname(os.path.abspath(explicit)))
            pysh = os.path.join(base, "pythonsh")
            if os.path.exists(pysh):
                return "mgl", [pysh, os.path.abspath(explicit)]
            return "mgl", [sys.executable, os.path.abspath(explicit)]
        if os.path.exists(explicit):
            return "adfr", [explicit]
        raise FileNotFoundError(f"--bin backend not found: {explicit}")

    for p in _ADFR_SEARCH:
        if p and os.path.exists(p) and os.access(p, os.X_OK):
            return "adfr", [p]
    for base in _MGL_SEARCH:
        if not base:
            continue
        p4 = os.path.join(base, "MGLToolsPckgs", "AutoDockTools",
                         "Utilities24", "prepare_receptor4.py")
        pysh = os.path.join(base, "pythonsh")
        if os.path.exists(p4) and os.path.exists(pysh):
            return "mgl", [pysh, p4]
        if os.path.exists(p4):
            return "mgl", [sys.executable, p4]
    return None, None


def run_receptor(scar_dir: str, out: str = None, bin_path: str = None,
                 extra=None, verbose=True) -> str:
    """Prepare receptor.pdbqt from a scarify dir. Returns the PDBQT path."""
    scar_dir = os.path.abspath(scar_dir)
    scar_json = os.path.join(scar_dir, "scar.json")
    if not (os.path.isdir(scar_dir) and os.path.exists(scar_json)):
        raise FileNotFoundError(
            f"{scar_dir} is not a scarify output (missing scar.json). "
            "Run `scardock scarify` first.")
    # SCARdock docks against the SCAR structure: the covalent residue edited
    # (e.g. CYS->GLY), with the bonding-atom coordinate kept in scar.json as
    # the covalent reference. `wt_clean.pdb` is the pre-edit chain and is
    # NOT the docking receptor.
    wt = os.path.join(scar_dir, "scar.pdb")
    if not os.path.exists(wt):
        wt = os.path.join(scar_dir, "wt_clean.pdb")
        if not os.path.exists(wt):
            raise FileNotFoundError(
                f"{scar_dir} has neither scar.pdb nor wt_clean.pdb (run scarify)")
    if out is None:
        out = os.path.join(scar_dir, "receptor.pdbqt")
    out = os.path.abspath(out)

    kind, prefix = find_backend(bin_path)
    if kind is None:
        raise FileNotFoundError(
            "no receptor-preparation backend found. Install ADFRsuite-1.0 "
            "(prepare_receptor) or MGLTools (prepare_receptor4.py), or point "
            "SCARDOCK_ADFR_BIN / SCARDOCK_MGLTOOLS at one, or pass --bin. "
            "You can also prepare the receptor out-of-band and pass its "
            "PDBQT to `scardock dock --receptor-pdbqt`.")

    cmd = list(prefix) + ["-r", wt, "-o", out] + (extra or []) + RECIPES[kind]
    if verbose:
        print(f"[receptor] backend={kind}")
        print(f"[receptor] input = {wt}")
        print(f"[receptor] command: {' '.join(cmd)}")
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.stdout:
        sys.stdout.write(proc.stdout[-2000:])
    if proc.returncode != 0 or not os.path.exists(out):
        sys.stderr.write((proc.stderr or "")[-2000:])
        raise RuntimeError(
            f"receptor preparation failed (backend={kind}, rc={proc.returncode}). "
            "If the ADFR backend fails, try the MGLTools backend: "
            "`scardock receptor --bin /path/to/prepare_receptor4.py`")

    atoms = 0
    with open(out) as fh:
        for ln in fh:
            if ln.startswith(("ATOM", "HETATM")):
                atoms += 1
    print(f"[receptor] OK: {out} ({atoms} receptor atoms)")
    return out
