# AdoMetDC positive-control example (15 ligands, ~15 min)

The release ships **one** worked example — the AdoMetDC Pyr-68 site
(PDB **3DZ5**) with its original 2023 control set: **15 ligands =
11 true covalent inhibitors + 4 non-covalent entries** (M2T, N8M, MGBG,
nsc354961 — they do not form the C2-adduct and are therefore **excluded
from the covalent test** via `dock --exclude`; MGBG also has two symmetric
−NH₂ groups but binds reversibly). This directory contains exactly two
things a fresh user needs:

| File | What it is |
|---|---|
| `adometdc_control_ligands.sdf` | the 15 ligands as one combined, multi-compound 2D SDF (block name = control ID, e.g. `1I7M_SAM486A`) — the complete input dataset |
| `README.md` / `run_example.sh` | the full run + evaluation instructions (or one shot to execute it) |

**Nothing else is required**: no pre-made receptor, no prepared DB, no
old result files. The protein is downloaded from RCSB and *everything else
is produced by SCARdock itself* — that is the point of the example.

## Expected result (the acceptance bar)

- The **11 covalent ligands** are docked and judged with the strict
  3-criterion rule; the 2023 reference bar is **the 11 covalents PASS, the
  4 non-covalents are not part of the covalent test** (MGBG is the classic
  negative control: if ever docked, it FAILS).
- Reference ligand `1I7M_SAM486A` best rule-passing score ≈ **−9 kcal/mol**
  (Vina scale; CPU −9.1 in the 2023 env, −9.7 on the GPU run (RTX 5090 D)).
- Covalent site: the Pyr-68 adduct, docking box **14 × 14 × 12 Å** around
  the covalent bonding atom.
- AdoMetDC is an autocatalytic monomer crystallized as a **dimer: keep BOTH
  chains in the receptor** (only the Pyr-68 residue of the edited chain is
  removed).

> **PDB version note (checked 2026-11).** The *current* RCSB 3DZ5 models the
> Pyr-68 adduct as a 4-atom residue with atoms **C, O, CA, CB**, and the
> covalent bonding atom is **C at (−22.695, −11.567, 10.587)**. Older 2023
> re-preparations of the same structure named the ring carbon **C2** and use
> different coordinates (bonding atom (8.269, −5.696, 46.870), box
> center (12.92, −2.288, 42.503)). The commands below use the *current* RCSB
> file — the package refuses to guess the wrong atom if the two disagree.

> **PDB vs CIF.** SCARdock takes a **PDB** file as input. For some RCSB
> entries the canonical file is now **mmCIF**; the `3DZ5.pdb` URL still works
> for this example. If an entry only serves CIF, convert once with
> Open Babel — `obabel 3DZ5.cif -O 3DZ5.pdb` (`conda install openbabel`) or
> the batch script <https://github.com/JMB-Scripts/CIF-to-PDB> — and pass the
> PDB with `scardock scarify --wt-pdb 3DZ5.pdb …` instead of `--pdb-id`.

## Steps (run in any order you like; a scratch dir keeps everything)

```bash
mkdir -p ado_example && cd ado_example
```

### 1 — Download the wild-type protein (RCSB PDB 3DZ5) and build the SCAR record

```bash
scardock scarify --pdb-id 3DZ5 \
   --scar-site 68 --resname PYR --chain A --chain B \
   --action delete \
   --bond-atom C \
   --center -22.695 -11.567 10.587 --size 14 14 12 \
   --out-dir 01_scar
```
`check`: `01_scar/` contains `scar.json` (ref_atom = **C** at
(−22.695, −11.567, 10.587); box as given; **chains A and B both recorded**),
`scar.pdb` (Pyr-68 gone from chain A; the rest of the dimer intact) and
`wt_clean.pdb` (the adduct still present). If your local 3DZ5 copy is a
2023-style re-preparation (ring atom named `C2`, different coordinates),
use `--bond-atom C2 --center 12.92 -2.288 42.503` with the same box size.

### 2 — Prepare the docking receptor (PDBQT)

```bash
scardock receptor --scar 01_scar          # -> 01_scar/receptor.pdbqt
```
`check`: `receptor.pdbqt` exists; `grep -c "PYR" 01_scar/receptor.pdbqt`
is 0 (cofactor removed from the edited chain), atom count ~2.9 k
(both chains). Backend: ADFRsuite `prepare_receptor` (2023 recipe) with
MGLTools as the automatic fallback — pin one with `--bin` or
`SCARDOCK_ADFR_BIN` / `SCARDOCK_MGLTOOLS`.

### 3 — Prepare the ligand dataset (dbprep) — the standard protocol (v0.4.3)

```bash
scardock dbprep --sdf examples/adometdc/adometdc_control_ligands.sdf \
   --out prepared_db --force-field mmff
```
**The standard dataset-preparation procedure (user-confirmed):**
the input SDF blocks are **2D**; dbprep therefore (1) parses each block,
(2) **always** regenerates 3D coordinates with RDKit — all hydrogens added,
`randomSeed=42` (opt out only with `--skip-3d-gen`) — (3) minimizes with a
**configurable** force field (`--force-field default|mmff|uff|none`;
`default` = RDKit's current default FF for general use; **mmff** verified
best on this AdoMetDC control set) — (4) converts to PDBQT with meeko,
which removes non-polar Hs and keeps polar Hs (plus `REMARK SMILES IDX`).
(5) **v0.4.3 validation gate:** every generated PDBQT is checked for
3D-ness (not all z == 0), linear spread > 1 Å and heavy-heavy bond lengths
in 0.25–2.0 Å; **only PASSing ligands are written to `pdbqt/`** and may
proceed to docking. Per-ligand results land in
`prepared_db/validation.tsv` (+ `manifest.json`). `--no-validate` disables
the gate (not recommended); `--keep-invalid` writes FAILing PDBQTs too for
diagnostics. This gate is what catches 2SDF blocks that fail 3D embedding
upstream (e.g. the MGBG/SAM486A implicit-H vendor quirk fixed in v0.4.3) —
crucial for big libraries.

`check`: `prepared_db/pdbqt/` has 15 files and `validation.tsv` has
15 PASS rows; `bonding_atoms.tsv` resolves a bonding atom for the
covalent ligands (PYR → terminal −NH₂ N via the warhead table). Target
selection happens in `dock` — the prepared DB is reusable for any other
site's warheads.

### 4 — Dock (any engine; CPU Vina is the validated default)

```bash
scardock dock --scar 01_scar \
   --receptor-pdbqt 01_scar/receptor.pdbqt \
   --prepared prepared_db \
   --exclude 3H0V_M2T,3H0W_N8M,1I7C_MGBG,nsc354961 \
   --engine vina --vina-bin /path/to/vina \
   --exhaustiveness 30 --num-modes 20 --energy-range 3 --seed 42 \
   --out 03_dock
```
`--exclude` (v0.4.3) keeps the known **non-covalent** entries of this site
out of the covalent test — the 11 covalent ligands are docked.
(`--engine cli` / PocketVina-GPU needs an OpenCL GPU ≥ 24 GB;
`--engine gpu` / SCARdock-gpu additionally needs ADFR grid maps for the
box — then read its scores on the AutoDock-4.2.6 FF scale, not Vina's.)
`check`: `03_dock/posix_out/` has **11** `*_out.pdbqt`, each with multiple
`MODEL` blocks + `REMARK VINA RESULT` scores, and none of the excluded
names is present.

### 5 — Rule filter (conf) — the 2023 two-gate semantics

```bash
scardock conf --pose-dir 03_dock --scar 01_scar --prepared prepared_db \
   --score-thr -7.3 --ad-thr 0.28 --dist-thr 3.5 --top-window 10 \
   --max-out 50 --out 04_conf
```
Semantics: a ligand **PASSES if at least one of its top-10 conformations
fulfils all three** — score ≤ −7.3 **and** affinity density (score/heavy
atom) ≤ 0.28 **and** bonding-atom (terminal −NH₂ N) distance to the PYR
adduct C ≤ 3.5 Å (v0.4.3 default; the 2023 3.0 Å dropped 3DZ7_O8M) — and the pass is attributed to the *best rule-passing*
conformation.
`check`: `04_conf/ligand_verdicts.tsv` → **11 covalent ligands PASS** (the
4 excluded non-covalents have no rows; MGBG, when docked separately, FAILS).

### 6 — Optional: reference-anchored variant (the calibration control)

```bash
scardock conf --pose-dir 03_dock --scar 01_scar --prepared prepared_db \
   --ref 1I7M_SAM486A --ref-margin 0 \
   --score-thr -7.3 --ad-thr 0.28 --dist-thr 3.5 --top-window 10 \
   --out 04_conf_ref
```
`check`: the 11 covalent verdicts are unchanged; the score bar
auto-calibrates to `s(SAM486A) + 0`.

### 6 — Deliverables (final per-ligand SDFs)

```bash
scardock sdfout --sdf prepared_db/ligands.original.0.sdf \
   --pose-dir 03_dock --out 05_final
```
The docked poses are mapped back onto the **original 2D vendor blocks**
(vendor keywords preserved); H atoms that are absent from the docked pose
(e.g. the non-polar Hs meeko dropped) are **dropped from the output SDF**
instead of being left at their 2D coordinates, and bonds are renumbered
consistently. `check`: `05_final/` has one `<LIGAND>_out.sdf` per docked
ligand plus `identification.tsv` with **unmapped_atoms = 0** on every row
(`h_dropped` shows how many 2D-only Hs were removed per ligand — expected).

> **Note (v0.4.3):** the *combined* final SDF is optional (`sdfout
> --combined`) — the per-ligand SDFs + `identification.tsv` are the
> deliverable.

## Reusing the example as an agent test-drive

An AI agent (Hermes, Claude, GPT, Codex, …) can validate a whole install by
executing this README as its first task: it exercises all the commands,
RCSB access, receptor prep, dbprep (incl. the v0.4.3 validation gate),
docking and the filter — and lands on the single, unambiguous acceptance
bar (**11 covalent ligands PASS under the strict 3-criterion rule**). See
the repo's `agents/PROTOCOL_AGENT.md` (and the docs *Agent* page) for the
full production protocol this example is a miniature of.

## Troubleshooting

| Symptom | Fix |
|---|---|
| `scarify` finds no PYR-68 | 3DZ5 chains: the PYR cofactor is present on **A** (and B); `--chain A --scar-site 68` is the site; if you must use B, mirror the ref-atom coordinates |
| receptor prep fails | install ADFRsuite (`prepare_receptor`) or MGLTools; or point `SCARDOCK_ADFR_BIN`/`SCARDOCK_MGLTOOLS` at an existing install |
| `dock` fails on some ligand PDBQT types | the package auto-normalizes AD4 special types (CG0/G0/OD1/…) — if you still see parse errors, re-run `dbprep --re-prepare` |
| GPU engine dies `CL_OUT_OF_HOST_MEMORY` | 12-GB Volta limitation (driver reserves ~13.7 GiB); use another card ≥ 24 GB or `--engine vina` |
| ligand looks 2D/flat in a viewer | the v0.4.3 validation gate should have blocked it — check `prepared_db/validation.tsv`; if the block genuinely fails 3D embedding, inspect the vendor block (valence/implicit-H issues) |
| verdicts differ from the reference | check the three thresholds and the covalent atom (`C` for the *current* RCSB 3DZ5, (−22.695, −11.567, 10.587); `C2` at (8.269, −5.696, 46.870) for 2023-style re-preparations) — they are site-specific values, not defaults for other targets |
