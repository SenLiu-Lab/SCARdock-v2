# SCARdock production run — AI-agent protocol module

> **Purpose**: a self-contained brief a user can hand to any AI agent
> (Claude, GPT, Codex, Hermes, …) to execute a **production SCARdock run**.
> The agent should execute steps 1–8 exactly, verifying each step's output
> before continuing. Step 9 (result comparison against historical data) is
> excluded by design — it is project-specific and not a production step.
>
> **Ground rules for the agent**
> 1. Run each step, then CHECK its stated output. Fix or continue — never
>    assume success, and never invent output.
> 2. Do not modify the SCARdock package unless a step verifiably fails; any
>    fix must be re-tested on the same step before continuing.
> 3. Keep ALL files under the project directory (given by the user). Do not
>    write outside it.
> 4. On a shared machine: parallel jobs are OK; respect the CPU budget the
>    user states (default: use at most the cores the user authorizes).
> 5. If a step fails twice with the same error, STOP and report the error
>    verbatim — do not retry indefinitely.

## Inputs the user provides

| # | Input | Example |
|---|-------|---------|
| 1 | PDB id (RCSB) or wild-type PDB file | `3DZ5` or `protein.pdb` |
| 2 | Covalent residue (resname + chain + seqid) | `PYR A 68` |
| 3 | Ligand library: vendor SDF (multi-compound, may be >1 GB) | `all.sdf` |
| 4 | Score threshold (kcal/mol, ≤) and optional ad threshold | `-7.3`, `0.28` |
| 5 | Bonding-atom distance threshold (Å) | `4.0` |
| 6 | Conformation window (old protocol: 10, energy-range 3) | `10` |
| 7 | CPU budget / engine preference (vina, or SCARdock-gpu with grid maps) | `vina, 64 cores` |

Optional: explicit docking box (`--center x y z --size sx sy sz`). Without
it, the box is derived from the bonding atom (default 20×20×20 Å).

## Step 1 — SCAR structure (scarify)

```bash
scardock scarify \
  --pdb-id 3DZ5 \
  --scar-site 68 --resname PYR --chain A --chain B \
  --action delete --bond-atom C \
  --center -22.695 -11.567 10.587 --size 14 14 12 \
  --out-dir <PROJ>/01_scar
```

Use `--wt-pdb FILE` instead of `--pdb-id` if the user supplied a PDB file.
If the residue sequence is at the PDB terminus, add `--keep-het` only if
cofactors/must-be-present are required.

**CHECK**: `01_scar/` exists with `scar.json`, `wt_clean.pdb`, `scar.pdb`.
`scar.json` must contain: `ref_atom` (name + coords), `box` (center/size
matching the user's), `residue_spec` matching the user's residue. The
covalent residue must be edited in `scar.pdb` (e.g. CYS→GLY: no SG in that
residue) while `wt_clean.pdb` still has it.

## Step 2 — Receptor PDBQT (receptor)

```bash
scardock receptor --scar <PROJ>/01_scar
```

Backend order: ADFRsuite `prepare_receptor` → MGLTools
`prepare_receptor4.py`. Force one with `--bin PATH` or env
`SCARDOCK_ADFR_BIN` / `SCARDOCK_MGLTOOLS`.

**CHECK**: `<PROJ>/01_scar/receptor.pdbqt` exists; the covalent residue
appears in its edited (GLY) form; atom count is sane for the chain(s).

## Step 3 — Pocket definition (sites)

```bash
scardock sites --protein <PROJ>/01_scar/scar.pdb \
  --scar <PROJ>/01_scar --scar-site <CHAIN_SEQ> \
  --out <PROJ>/02_sites
```

Defines the docking box from the P2Rank pocket around the covalent residue
→ `02_sites/site_box.json` (center + size; the chosen pocket must cover the
site — otherwise the nearest pocket is expanded to include it, with a
warning). Needs Java 17–21 (the installer provisions a managed JRE). The dock
step then uses `--box-json <PROJ>/02_sites/site_box.json` instead of the
default 20×20×20 box from `scar.json`.

**CHECK**: `02_sites/site_box.json` exists with `center` + `size`; the box
contains the `ref_atom` from `scar.json`.

## Step 4 — Prepared ligand database (dbprep)

Target-agnostic: prepare once, reuse for any target protein.

```bash
scardock dbprep --sdf <LIB>/all.sdf --out <SHARED>/prepared_db
```

- No `--target-residue`: warheads are auto-detected across ALL residues in
  the package warhead table; per-residue `RES.warheads.list` files are
  written.
- Vendor ID extraction is automatic from the SDF data section (`<ID>`-style
  keywords by priority; override with `--id-keyword`).
- **Reuse**: on rerun with the same `--out`, a complete dataset is reused
  (fast, 0 re-work). Pass `--re-prepare` to regenerate after the warhead
  table or the vendor SDF changed. `--db-prep-dir DIR` points dock/conf at a
  shared dataset.
- MW filter defaults: 150–800 Da.

**LARGE LIBRARIES (millions of blocks)**: single-process dbprep is slow.
Split the SDF into N block-balanced shards (terminator `$$$$` boundaries),
run `dbprep --sdf shard_i.sdf --out parts/part_i` in parallel, then merge
(partition dirs → one DB: union of `pdbqt/`, TSVs, per-shard manifests).
Document the shard scheme in the project log.

**CHECK**: `pdbqt/` non-empty; `manifest.json`, `vendor_ids.tsv`,
`residues.tsv`, `bonding_atoms.tsv` present; each `RES.warheads.list` has
the expected order of magnitude; the no-bonding-atom warning count is
plausible (ligands whose warhead was not resolved).

## Step 5 — Docking (dock)

```bash
scardock dock \
  --scar <PROJ>/01_scar \
  --receptor-pdbqt <PROJ>/01_scar/receptor.pdbqt \
  --prepared <SHARED>/prepared_db \
  --target-residue PYR \
  --engine vina \
  --vina-bin /path/to/vina \
  --threads 1 --ligand-parallel 2 \
  --out <PROJ>/03_dock
```

- Only the `PYR.warheads.list` subset (for this target) is docked.
- Box: `--box-json <PROJ>/02_sites/site_box.json` (step 3) or the `scar.json` default (20×20×20 around the bonding atom).
- Defaults (2023 protocol): exhaustiveness 30, 20 modes, energy-range 3,
  seed 42.
- Omit `--out` to get the auto `<PDB-ID>_<YYYYmmdd_HHMMSS>/` directory in
  the current directory (dock/conf results are target-specific — one dir
  per run).
- Parallelize by splitting the prepared DB (shards) and launching one dock
  per shard, each with its own `--out`.
- CPU sizing (vina engine): `--threads N` = CPUs per ligand;
  `--ligand-parallel M` = ligands docked concurrently within the job.
  Keep `jobs × M × N <= node cores` (shared nodes: use ~70% of cores, be
  fair to tenants). On an 88-core node, `32 jobs × 2 × 1` is a good
  production setting. Throughput ceiling ≈ cores / (CPU·s per ligand).
- Resume-safe: re-running the same command skips ligands that already have
  a `*_out.pdbqt` in that `--out` dir.
- `fix_pdbqt_types` auto-normalizes AutoDock4 special atom types
  (CG0/G0/OD1/...) that Vina 1.1.2's stricter parser rejects — no manual
  ligand editing needed.

**CHECK**: `*_out.pdbqt` pose files exist for (a
sample of) the expected ligand count; dock logs show no systemic failures
(`FAIL` count ~0; scan logs for "Parse error" — a few isolated type or
valence failures are acceptable); spot-check one pose file: multiple
`MODEL n` blocks + `REMARK VINA RESULT` scores.

## Step 6 — Conformation / rule filter (conf)

```bash
scardock conf \
  --pose-dir <PROJ>/03_dock \
  --scar <PROJ>/01_scar \
  --prepared <SHARED>/prepared_db \
  --score-thr -7.3 \
  --ad-thr 0.28 \
  --dist-thr 4.0 \
  --top-window 10 \
  --out <PROJ>/04_conf
```

Semantics: a ligand passes if **any** top-10 conformation (energy-range 3)
satisfies: score ≤ `--score-thr`, density/ad gate `--ad-thr`, and
warhead bonding-atom distance ≤ `--dist-thr` (bonding atom from the
prepared DB; ligands without a resolved bonding atom fall back to
min-over-all distance — legacy behaviour, reported as such).

Scenario 2 (reference calibration) instead of Scenario 1 (absolute):
`--ref <known ligand> --ref-margin 0`.

**CHECK**: `ligand_verdicts.tsv` written; pass count reported; sample
passed ligand's best pose + bonding atom + distance is physically sane
(distance ≤ threshold; pose inside the box).

## Step 7 — Final SDF/meta deliverables (sdfout + sdfmeta)

Write the final docked poses back to SDF keyed by vendor ID, with full
metadata (formula, stereo/E-Z, vendor keyword) so the user needs no
keywords to interpret results:

```bash
scardock sdfout --sdf <SHARED>/prepared_db/ligands.original.0.sdf \
  --pose-dir <PROJ>/03_dock --out <PROJ>/05_final --combined
scardock sdfmeta --sdf <PROJ>/05_final/combined.sdf \
  --out <PROJ>/05_final/meta_info.csv
```

For ONLY the passing ligands: loop over `04_conf/ligand_verdicts.tsv`
rows with pass=1 and run, per ligand,
`scardock sdfout --sdf <prepared>/ligands.original.N.sdf --pose
<PROJ>/03_dock/<ID>_out.pdbqt --id <ID> --out <PROJ>/05_final/`.

**CHECK**: one SDF per exported ligand; vendor ID in filename/keyword;
`meta_info.csv` present with all metadata columns.

## Step 8 — Handoff summary

Report: prepared-DB size, docked count, pass counts (1st rule set, final),
file locations, warnings (no-bonding-atom ligands, conversion failures),
and the exact commands used (for reproducibility).

## Excluded (by design)

- Comparison against a historical/external result set (step 9) —
  project-specific validation, not a production step.
- GPU engine (SCARdock-gpu): requires pre-generated grid maps
  (AutoDock 4.2.6) from the SCAR box; use `--engine gpu --gpu-bin ...
  --gridfld ...` only if the user provides them.

## Failure handling table (agent)

| Symptom | Likely cause | Action |
|---------|-------------|--------|
| scarify: residue not found | wrong chain/seqid/insert | check PDB atoms at that sequence; fix `--chain/--scar-site/--insert` |
| receptor: no backend | ADFR/MGL missing | `--bin` path or env var; else prepare out-of-band + `dock --receptor-pdbqt` |
| dbprep: 0 warhead matches | SDF format not parsed / wrong library | inspect 1 block manually; verify `--sdf` file & keyword via `--id-keyword` |
| dock: Vina exits non-zero | receptor PDBQT malformed | re-run `scardock receptor`; test one ligand manually |
| conf: 0 passes | thresholds too strict / wrong ref atom | verify `scar.json` ref_atom + distance sample; relax/confirm thresholds with user |
| any step | code bug | reproduce on 2–3 compounds, inspect source, fix, RE-RUN that step on the same inputs before continuing |
