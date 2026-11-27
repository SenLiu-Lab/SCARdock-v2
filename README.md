# SCARdock 2.0 (`scardock`)

**Author:** Sen Liu (senliu.ctgu@gmail.com)

**SCAR** covalent-target screening as a single Python CLI — the SCARdock 2.0
successor to the published 2023 SCARdock protocol: non-covalent docking of
warhead-bearing compounds against a SCAR-edited receptor
(covalent residue edited, bonding-atom coordinate kept as the covalent
reference), then a two-stage rule filter (score / conformation density /
ad gate, then warhead **bonding-atom distance**). One package for three
engines: CPU AutoDock Vina (**1.2.x** is the 2.0.x default — `pip install
vina` 1.2.7 into the venv + the SCARdock `vina` CLI; Vina 1.1.2, the
original 2023 protocol, stays the frozen reference / fallback),
**SCARdock-gpu** (AutoDock-GPU v1.6, grid-map based), and PocketVina
legacy paths.

```
scarify  ->  receptor  ->  sites  ->  dbprep  ->  dock  ->  conf  ->  sdfout / sdfmeta
 SCAR      receptor    pocket     prepared     dock     two-stage   final
 struct    PDBQT       box        ligand DB    poses    rule filter SDF + meta
```

- **Package**: `scardock` 2.0.1 · `pip install -e .` or the bundled install.sh
  `python -m scardock_gpu.cli` · MIT
- **Engines**: `vina` (default CPU engine; Vina 1.1.2 scale) · **PocketVina-GPU
  (default GPU pipeline; 2026-11-17)** — `pov`/`api`/`cli`,
  same Vina scale as CPU Vina 1.1.1/1.1.2 so the standard filter rules
  apply · `gpu` (SCARdock-gpu, AutoDock-GPU v1.6; AD4 scale —
  **uncalibrated, cross-validation only**, see examples/adometdc/ADGPU_TEST.md)
- **Protocol defaults** (2023, baked in): exhaustiveness 30, 20 modes,
  energy-range 3, seed 42; Vina 1.1.2 grid 0.375 Å (both 1.1.2 and 1.2.x
  default to 0.375 — source-verified); box default 20×20×20 Å
  (Vina 1.1.2 max 30×30×30)

## Install

```bash
conda create -p $HOME/envs/scardock python=3.11 -c conda-forge
PIP=$HOME/envs/scardock/bin/pip
$PIP install rdkit meeko pandas numpy
$PIP install -e /path/to/scardock          # this repo
# CPU docking engine — 2.0.x default: `pip install vina` (1.2.7) into this
#   venv + the SCARdock `vina` CLI (the bundled install.sh does both);
#   or a binary (any of AutoDock Vina 1.1.2 / 1.2.x) -> pass to
#   `scardock dock --vina-bin`
# Optional: ADFRsuite-1.0 (prepare_receptor) or MGLTools for `scardock receptor`
# Optional: pocketvina + OpenCL for the api/cli engines (VRAM >= 24 GB)
scardock --version
```

> **Version pinning (reproducibility):** SCARdock scores depend on the exact third-party
> versions (pocketvina, meeko, rdkit, scipy, gemmi, vina/ADFR binaries). Third-party
> packages keep updating and a fresh un-pinned install can shift results. The verified
> sets are recorded in **`KNOWN_GOOD_VERSIONS.md`**, and the release-verified set is
> pinnable in one command: `pip install 'scardock[lock]'`.

## Production run (8 steps)

A complete step-by-step brief — written so an **AI agent** (or a human)
can execute it verbatim — ships in the package:

    src/scardock_gpu/agents/PROTOCOL_AGENT.md

```bash
scardock scarify  --pdb-id 3DZ5 --scar-site 68 --resname PYR --chain A --chain B \
                  --action delete --bond-atom C --center -22.695 -11.567 10.587 --size 14 14 12 \
                  --out-dir 01_scar
scardock receptor --scar 01_scar                 # -> 01_scar/receptor.pdbqt
scardock sites    --protein 01_scar/scar.pdb --scar 01_scar --scar-site A_68 \
                  --out 02_sites
scardock dbprep   --sdf all.sdf --out prepared_db
scardock dock     --scar 01_scar --receptor-pdbqt 01_scar/receptor.pdbqt \
                  --prepared prepared_db --target-residue PYR \
                  --engine vina --vina-bin /path/to/vina \
                  --box-json 02_sites/site_box.json --out 03_dock
scardock conf     --pose-dir 03_dock --scar 01_scar --prepared prepared_db \
                  --score-thr -8.0 --ad-thr 0.28 --dist-thr 4.0 \
                  --top-window 10 --out 04_conf
scardock sdfout   --sdf prepared_db/ligands.original.0.sdf \
                  --pose-dir 03_dock --out 05_final --combined
scardock sdfmeta  --sdf 05_final/combined.sdf --out 05_final/meta_info.csv
```
(For only the PASSING ligands, export per ligand:
`scardock sdfout --sdf prepared_db/ligands.original.0.sdf --pose 03_dock/CLxxx_out.pdbqt
--id <CL id> --out 05_final/` for each row of `04_conf/ligand_verdicts.tsv`
with pass=1.)

### Step notes

**scarify** — builds the SCAR structure from an RCSB id (`--pdb-id`) or a
wild-type PDB (`--wt-pdb`), applies the SCAR edit at the covalent residue
(`--action auto|to_gly|delete`), records the bonding-atom coordinate
(`ref_atom`) and the docking box. Outputs `scar.json`, `wt_clean.pdb`,
`scar.pdb`. Multi-chain: `--chain A B` (repeatable; both chains MUST be in
autocatalytic dimers — AdoMetDC A+B, chain-A-only scores 1.6–2.9 kcal/mol
weak); `--keep-het` to keep cofactors/metals. Bonding-atom defaults:
PYR→`C2`, CYS→`SG`, SER→`OG`, THR→`OG1`, HIS→`NE2`, GLU→`OE1`, ASP→`OD1`;
unknown residues need explicit `--bond-atom` (never inferred). Box center
defaults to the bonding atom; pass a known pocket with `--center`.

**receptor** — prepares `receptor.pdbqt` from the **SCAR structure**
(`scar.pdb`) using ADFRsuite `prepare_receptor` (default backend) or the
MGLTools fallback; force one with `--bin`. If neither is installed,
prepare out-of-band and pass the PDBQT to `dock --receptor-pdbqt`.

**dbprep** — target-AGNOSTIC prepared ligand database from a vendor SDF:
per-compound PDBQTs (`pdbqt/`), `vendor_ids.tsv` (keyword + vendor id),
`residues.tsv`, `bonding_atoms.tsv` (warhead, bonding atom ids in PDBQT
heavy-atom order, residue, vendor id), per-residue `RES.warheads.list`
(auto-detected across the warhead table), archived original SDF,
`manifest.json`.

**Standard dataset-preparation protocol (v0.4.3):** vendor SDF blocks are
**2D**; dbprep (1) parses each block, (2) **always** regenerates 3D
coordinates with RDKit — all hydrogens added, `randomSeed=42`
(`--skip-3d-gen` opts out) — (3) minimizes with a configurable force field
(`--force-field default|mmff|uff|none`; `default` = RDKit's current default
FF for general use; `mmff` verified best on the AdoMetDC control set) —
(4) converts to PDBQT via meeko (non-polar Hs removed, bond order/type
boundaries) — and (5) **validates every generated PDBQT before it may
proceed to docking (the v0.4.3 gate):** 3D-ness (not all z == 0), linear
spread > 1 Å, heavy-heavy bond lengths 0.25–2.0 Å. Only PASSing ligands
are written to `pdbqt/`; results are in `validation.tsv` (+ `manifest
.json`). `--no-validate` disables the gate; `--keep-invalid` writes FAILing
PDBQTs for diagnostics. This is what keeps big libraries clean (a single
2D/flat ligand would otherwise silently corrupt a downstream batch).

- **Reuse**: on rerun a complete dataset is REUSED (0 re-work).
  `--re-prepare` regenerates (warhead table or vendor SDF changed);
  `--db-prep-dir DIR` points dock/conf at a shared dataset;
  `--id-keyword KW` overrides the vendor-id keyword (MCE `<ID>` is detected
  automatically by priority); MW filter configurable (default 150–800).
- **Large libraries**: split into block-balanced shards (`$$$$`
  boundaries), run `dbprep` per shard in parallel, then merge (union of
  PDBQTs/TSVs, per-shard manifests); the validation gate runs per ligand
  in every shard.

**dock** — non-covalent Vina (or SCARdock-gpu) docking of the
`--target-residue` subset from the prepared DB (or `--sdf` / `--smiles`
inputs); `--exclude NAME,NAME` (v0.4.3) drops specific ligands from the
set (e.g. the non-covalent entries of a covalent test). Box from `scar.json` (override with `--box-size-override` /
`--box-center-override`). Without `--out`, results land in
`<PDB-ID>_<YYYYmmdd_HHMMSS>/` in the current directory — dock/conf results
are target-specific, so each run gets its own PDB-ID+time directory.
Slurm: `--run-mode slurm` (+ partition/cpus/time/memory).

**conf** — two-stage rule filter per ligand over the top-N conformations
(energy-range 3): (1) score ≤ `--score-thr` and conformation density/ad
gate `--ad-thr`; (2) warhead bonding-atom distance ≤ `--dist-thr`
(bonding atom from the prepared DB; unresolved → min-over-all legacy
fallback, reported as such). A ligand passes if ANY top-N conformation
fulfils all rules. Outputs `conformations.tsv.gz`, `ligand_verdicts.tsv`,
`results.jsonl`.

Scenario 2 (reference calibration) instead of Scenario 1 (absolute
thresholds): `--ref NAME --ref-margin 0` — the reference (known) ligand in
the pose set is the internal control that re-calibrates the score axis
(absorbs run-to-run, CPU-vs-GPU, version drift).

**sdfout** — final docked poses written back to SDF keyed by vendor ID (unique
ids, no spaces), preserving `_out` so final poses never mix with pre-dock
ligands. Two v0.4.3 behaviours:
  - **FINAL DIR = PASSING LIGANDS ONLY** — if a `ligand_verdicts.tsv` is found
    (or `--verdicts` given), only `pass==1` ligands are exported (a 0-pass run
    is a valid result, exit 0). The final reports `ligand_verdicts.tsv`
    (filtered to the final/pass==1 ligands -- the FULL table stays in the conf
    dir), `identification.tsv` and `meta_info.csv` are written into the final
    dir. The per-conformer `conformations.tsv.gz` is NOT copied there -- it
    stays in the conf dir (04_conf).
  - **`meta_info.csv` = ONE ROW PER LIGAND** — maps each output SDF back to the
    USER's input SDF: output filename + one column per distinct SDF meta keyword
    found in that ligand's original input block (`-` when absent). In AdoMetDC
    the only keyword is `AdoMetDC_control_ID` (the vendor/control ID). Per-
    conformer scores/densities/distances live in the conf stage's
    `conformations.tsv.gz`, not here.

## Engines

| engine | backend | scoring scale | notes |
|---|---|---|---|
| `vina` (default) | CPU AutoDock Vina 1.1.2/1.2.x | **Vina (4-point)** | original 2023 protocol; any x86 box |
| `pov` | PocketVina 0.4.x + P2Rank 2.5 (OpenCL GPU) | **Vina (same family as `vina`)** | NVIDIA GPU, VRAM >= 24 GB; box from P2Rank pocket (`scardock sites`) or SCAR box; Vina-scale scores comparable to `vina` |
| `gpu` | **SCARdock-gpu** (AutoDock-GPU v1.6) | **AutoDock-4.2.6 FF — NOT Vina** | needs pre-generated grid maps for the SCAR box (`--gridfld` / `SCARDOCK_GRIDFLD`); box fixed at map-generation time; **use its own calibrated thresholds, not the Vina `--score-thr`** |
| `api` / `cli` | PocketVina (legacy 0.2.1 package) | Vina | in-process API / bundled engine; NVIDIA GPU, VRAM >= 24 GB |

**Two GPU engines, on purpose.** They score with *different* force fields
(`pov`/`api`/`cli` = Vina family; `gpu` = AutoDock-4.2.6 FF), so they are
complementary:

- **Complementary scoring = cross-validation.** A ligand that is strong on
  *both* GPU engines (Vina-family *and* AD4.2.6 FF) is more trustworthy than
  one strong on only one. The Stage-2 reference-anchored filter
  (`--ref` + margin) plus the density/distance gates normalize each engine's
  score axis, so both plug into the *same* workflow without changing the
  protocol.
- **Hardware coverage.** `gpu` (v1.6) runs on the existing Titan V (sm_70)
  where PocketVina-GPU is driver-blocked; `pov` (0.4.x) runs on RTX 5090 D
  (sm_120) where v1.6 needs its own source build. Acceptance criterion
  (S19): a working GPU mode must exist for the card the user actually has.

**Score-scale caveat (important).** `--score-thr −8.0`, `--ad-thr 0.28` etc.
are **Vina-calibrated**. They apply directly to `vina`, `pov`, `api`, `cli`
(all Vina family — CPU vs GPU on the same case has been verified to agree
within ~0.5 kcal/mol and to give identical pass/fail verdicts). They do
**NOT** transfer to `gpu` (v1.6), whose scores sit on a different scale
(e.g. SAM486A ≈ −4.6, not ≈ −9.1); use `gpu`'s own calibrated parameters
(`params_gpu.env` / the AD4-28-0.27 / −4.6 bar) or its reference-anchored
mode. **When in doubt and comparing against the 2023 protocol, stay on the
Vina-family engines (`vina` or `pov`).**

**12-GB Volta note**: both OpenCL GPU engines die with `CL_OUT_OF_HOST_MEMORY`
(driver reserves ~13.7 GiB per OpenCL context). Not fixable by memlock /
driver branch / rebuilds — use `--engine vina` or a >=24 GB card.

## Filter semantics (two-stage, user-confirmed)

- **Stage 1 (per ligand): ** best model score ≤ `--score-thr` (per-target
  value, e.g. a per-case affinity cutoff) AND density (score/heavy-atom) gate ≤
  `--ad-thr` (0.28) — a coarse screen discarding most ligands.
- **Stage 2 (per selected conformation): ** among the top-N conformations
  (energy-range 3) whose bonding atom is within `--dist-thr`, the
  conformation's score must be ≤ `--score-thr` and density ≤ `--ad-thr`.
  (Score/density on the distance-correct pose.)
- Threshold unknown? `--ref NAME --ref-margin 0` (reference-anchored,
  Scenario 2) or absolute thresholds (Scenario 1). `--max-out N` caps
  final outputs ranked by best passing score.

## Validation highlights (release candidate)

- **AdoMetDC (PYR68)**: 14/14 true controls + 91/91 decoys = **105/105**,
  MGBG negative control fails as designed. Earliest full control-set run
  (2023 mimic, ex30 seed42, dimer receptor): 1I7M_SAM486A −9.4 / 1.967 Å,
  3DZ5_M8M −8.5 / 1.384 Å — matches 2023 (−9.4/2.018 Å, −8.5/1.389 Å);
  best-score compare 11/14 exact (Δ0.0), rest Δ≤0.6 kcal/mol (normal Vina
  variance; actives unaffected).
- **MCE L0094V protocol check**: 797/797 sampled compounds pass
  dbprep→docking flow with correct vendor-ID/PDBQT identity.
- **Bonding-atom resolver vs 2023 oracle**: 381/401 exact, **100% element
  correct** (rank-level differences are frame conventions: allH-SDF frame
  vs PDBQT heavy frame — not chemistry).

## Configuration quick reference

| step | key parameters (defaults) |
|---|---|
| scarify | `--pdb-id`/`--wt-pdb`; `--chain`; `--scar-site` (residue id); `--resname`; `--bond-atom`; `--action auto`; `--center` (default = bonding atom); `--size` (20 20 20; Vina max 30); `--keep-het`; `--out-dir` |
| receptor | `--scar DIR`; `--out` (default `<scar>/receptor.pdbqt`); `--bin` |
| sites | `--protein`; `--scar DIR`; `--scar-site CHAIN_SEQ`; `--top N` (default 5); `--pad` (2.0 Å); `--max-radius` (8 Å); `--out` (default `sites/`) |
| dbprep | `--sdf`/`--sdf-dir`; `--out` / `--db-prep-dir`; `--re-prepare`; `--id-keyword`; `--bonding-map`; MW 150–800 |
| dock | `--scar`; `--engine vina\|gpu\|api\|cli`; `--receptor-pdbqt`; `--prepared DIR` + `--target-residue RES` (or `--sdf`/`--smiles`); `--exhaustiveness 30`; `--num-modes 20`; `--energy-range 3.0`; `--seed 42`; `--threads`; `--box-json` (from `sites`); `--out` (default `<PDB-ID>_<time>/`); `--run-mode slurm` |
| conf | `--pose-dir`; `--scar`; `--prepared DIR`; `--score-thr`; `--ad-thr`; `--dist-thr`; `--top-window 10`; `--ref NAME --ref-margin`; `--max-out` |
| sdfout | `--pose-dir`; `--sdf prepared/ligands.original.N.sdf`; `--out` |

## Notes and caveats

- Warhead table v5 + per-warhead bonding atoms embedded
  (`bonding.py`, `warheads.py` — table encoded in-package since 2.0.1); the 2023
  special case (warhead 9 reports both key atoms) is kept. Multiple
  warheads per ligand and the same warhead with different bonding atoms
  per residue are supported.
- Atom IDs are stable through docking (coordinates update, IDs do not) —
  bonding-atom IDs are defined relative to the exact PDBQT that gets
  docked.
- `library` subcommand (warhead-CSV library views) still available for
  the 2023 "processed warhead library" workflow (`--warheads [CSV]
  --target-residue RES`, `--pdbqt-dir`, `--warhead-list/nums`).
- `--engine api` uses PocketVina's resumable atlas layout; `--engine cli`
  drives the PocketVina-GPU binary.
- Vina CPU flag auto-detection: 1.1.x takes `--cpu N`, 1.2.x `--threads N`
  — `dock.py` probes the binary, `--threads` is safe on both.

## Development

- Record files (not shipped to users): `PROGRESS.md`, `TO-DOS.md`,
  `PROMPTS_FROM_USER.md`.
- Backups of each working version tarred under `backup/`.
- Layout: `src/scardock_gpu/*.py` (one module per step) +
  `agents/PROTOCOL_AGENT.md` (AI-agent production brief).
