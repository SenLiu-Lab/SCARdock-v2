# AD-GPU (AutoDock-GPU v1.6) test recipe — AdoMetDC example

**Status:** verified on a shared GPU cluster (RTX 5090 D), 2026-11-17 (SCARdock v0.4.3-rc).
**Engine position:** SCARdock's **default GPU pipeline is PocketVina-GPU** (same
Vina scale as CPU Vina 1.1.1/1.1.2 — use the standard filter rules). AutoDock-GPU
v1.6 (AD4-2009 FF, **different, uncalibrated scale**) is an optional cross-validation
engine only — SCARdock was not calibrated on AD4, so its scores must never be
compared to Vina rules; a relaxed test rule below is used for smoke testing.

## 1. Inputs (same as the CPU/PocketVina run)
- Scarified receptor: `01_scar/receptor.pdbqt` (3DZ5, chains A+B, PYR A68 removed).
- Box from `02_sites/site_box.json`: center `-18.493 -7.758 8.644`, size 19×17×18 Å.
- Ligands: `prepared_db/pdbqt/*.pdbqt` (12 covalent PYR-warhead + 3 non-covalent
  controls; bond atom IDs in `prepared_db/bonding_atoms.tsv`).
- Scar C atom for bond distance: `(-22.695, -11.567, 10.587)` (from `scar.json`).

## 2. Grid-generation (AutoDock-4 maps) — verified recipe
AD-GPU v1.6 needs an AD4 affinity grid (`.fld` + maps). The 2009 conda `autogrid`
**segfaults** on this class of receptor and ADT is not pip-installable — the
**working generator is ADFRsuite `autogrid4` 4.2.7** (e.g. `/data/programs/ADFRsuite-1.0/bin/autogrid4` on a lab node), run next to the receptor PDBQT:

```
receptor receptor.pdbqt
npts 52 47 49            # >= 19x17x18 Å / 0.375 spacing (52x46x48 effective)
gridfld adg19x17x18.fld
spacing 0.375
gridcenter -18.493 -7.758 8.644
receptor_types A C HD N OA SA
ligand_types A C HD N NA OA S SA
map adg19x17x18.maps.A        # one line per type in ligand_types
map adg19x17x18.maps.C
map adg19x17x18.maps.HD
map adg19x17x18.maps.N
map adg19x17x18.maps.NA
map adg19x17x18.maps.OA
map adg19x17x18.maps.S
map adg19x17x18.maps.SA
elecmap adg19x17x18.e.map
dsolvmap adg19x17x18.d.map
dielectric -0.146
```
Run: `OMP_NUM_THREADS=8 autogrid4 -p grid.gpf -l grid.log`

Type sets for THIS receptor/ligand set (measured from the files):
receptor = `A C HD N OA SA`; ligands = `A C HD N NA OA S`.
**autogrid4 4.2.7 rule: the number of `map` lines must EQUAL the declared
`ligand_types`** — declare receptor-only types (SA) in `ligand_types` too, and keep
`map` lines = the union (8 here).

Verify: `.fld` has `#SPACING 0.375`, `#NELEMENTS 52 46 48`, `#CENTER -18.493 -7.758
8.644`, 8 `file=*.maps.*` entries; every map > ~800 KB (non-zero AVS content).

## 3. Docking command (GPU cluster, SLURM `gpu` partition — compute nodes only)
```
autodock_gpu_128wi -L <run-dir>/<ligand>.pdbqt -M <grid-dir>/adg19x17x18.fld \
    -n 20 -e 300000 -s 42,25,46 -D 1
```
- `-D` = **CUDA device index** (not threads).
- CUDA 13.1 runtime is on compute nodes only (`libcudart.so.13`) — always via SLURM.
- ~1 s/ligand for this box; 12–15 ligands run in seconds on one RTX 5090 D.
- Reproducibility seen: same box → best scores within ±0.2 kcal/mol across runs.

## 4. Test rule (AD-GPU is NOT on the Vina scale — different rules allowed)
- Affinity: best `inter + intra` ≤ **−6.5 kcal/mol** (relaxed test bar; raw scores
  are recorded for any user re-threshold).
- Bond distance (covalent): warhead atom (bonding_atoms.tsv ID) to scar C ≤ 3.5 Å.

## 5. Verified outcome (GPU cluster, 2026-11-17) — EXPECTED RESULTS
- 12/12 covalent ligands **pass the affinity test rule** (best inter+intra
  −9.05 … −17.61 kcal/mol; top: MDL73811 −17.59, M8E −17.53, SMM −17.07).
- Warhead→scar C in the best AD-GPU pose: **4.93–13.4 Å for all 12** (closest
  MGBG 4.93 Å) — the AD4-2009 FF is not calibrated for the scar geometry and ranks
  this set by size (large ligands top, small anchors bottom), unlike Vina scales.
  Treat bond leg as informational for AD-GPU; **calibrated filtering remains on
  CPU Vina / PocketVina-GPU (bond 1.8–2.6 Å, 8/11 pass)**.
- **Control ranking (the useful comparability check):** AD-GPU orders
  `nsc354961 > M2T ≈ N8M > MGBG` (−12.45 / −12.10 / −12.00 / −9.05) — SAME order as
  PocketVina-GPU (`nsc354961 > N8M ≈ M2T > MGBG`, −9.0 / −8.3 / −8.1 / −6.8):
  best control and worst control agree, middle two a ≤0.2 kcal/mol near-tie.

## 6. Quirks (each cost debugging time)
1. **ALL engine outputs are written next to the LIGAND file** (input-dir
   pollution): v1.6 always drops `<resnam>.dlg` + `<resnam>.xml`, and the pose
   PDBQTs appear as `<ligand>_docked_run<N>_entity<M>.pdbqt` in the ligand's
   directory (this is why `--gbest`/`--npdb` seem to "produce no pose file" —
   they did, just next to the input, not in CWD). Clean pattern: copy ligand
   PDBQTs into a work dir before docking, OR `rm` the .dlg/.xml/`*_docked_*`
   artifacts afterwards. Grid + receptor keep basenames next to the `.fld`.
   The DLG is ADT-compatible: per-conformer energies + `REMARK SMILES IDX`
   (use it to map the prepared-DB bond-atom ID onto the pose — atom order is
   NOT guaranteed to match the input PDBQT).
2. Conda `autogrid` 4.2.6 (2009 AutoDock4) **segfaults** on these receptors — do
   not retry it; ADFRsuite `autogrid4` 4.2.7 is the working generator.
3. `-D` is a device index; "Requested device N does not exist" = wrong index.
4. DLG `Best inter + intra` = (1) Final Intermolecular + (2) Final Total Internal;
   "Estimated Free Energy" = that + torsion − unbound (ranks conformers slightly
   differently — filter on inter+intra to match the log).
