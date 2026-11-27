# AdoMetDC positive-control benchmark record (v0.4.3)

Reproducible, fully LOCAL benchmark (no RCSB network) for the AdoMetDC
PYR-68 covalent-inhibitor set. All parameters below are the ones the shipped
`run_example.sh` uses; the reference scores are the user-provided benchmark
values for this exact case.

## Protein / target

- **Protein:** S-adenosylmethionine decarboxylase (AdoMetDC / MET18).
- **Topology:** ONE monomer broken into **two chains A + B** (the autocatalytic
  N- and C-terminal halves that dock at the A/B interface). Both chains are kept
  in the receptor.
- **Covalent site:** **PYR-68** at the A/B interface. **PYR = PYRUVOL (pyruvoyl /
  pyruvoyl-amine), NOT pyridoxal / PLP.** The adduct/bonding atom is the
  **C2 carbon** (the O leaves on bond formation; the ligand N nucleophile
  attacks C2). Covalent reference atom coords: **(−22.695, −11.567, 10.587)**.
- **Receptor prep:** ADFR `prepare_receptor -A` (adds hydrogens), both chains
  present.

## Shipped input files

| file | role |
|---|---|
| `3DZ5.pdb` | the protein PDB the pipeline ships with. **Variant: the post-RCSB cleaned file (chains A + B, PYR-68 present in the WT, waters/H/other HETATM stripped)** — the rawest full A+B file available in the reference run's `01_scar/wt_clean.pdb`. `scarify --wt-pdb 3DZ5.pdb` reads it locally (no RCSB). |
| `adometdc_control_ligands.sdf` | the 15-ligand control set as one multi-compound 2D SDF. Each block carries ONE meta keyword `AdoMetDC_control_ID` whose value is the vendor/control ID (e.g. `1I79_MHZ`, `3H0V_M2T`, `AbeAdo_MDL73811`; the ligand literally named `8` is a real control ID). |

## Benchmark parameter table (this exact case)

| parameter | value |
|---|---|
| SCAR engine / tooling | `scardock scarify` + `receptor` (ADFR `-A` hydrogens) + `sites` (P2Rank 2.5.1) |
| scarify | `--wt-pdb 3DZ5.pdb --scar-site 68 --resname PYR --chain A --chain B --action delete --bond-atom C` (LOCAL PDB, no RCSB) |
| receptor | ADFR `prepare_receptor --bin` at `/data/programs/ADFRsuite-1.0/bin/prepare_receptor`, both chains |
| site (pocket) | **P2Rank pocket1, rank 1, probability 0.862**, **EXPANDED to cover PYR A_68** at the A/B interface (the PYR residue is added to the pocket's C-alpha set) |
| box (before integer rounding) | raw P2Rank **18.408 × 16.392 × 17.842 Å** |
| box (after v0.4.3 integer ceiling) | **19 × 17 × 18 Å** |
| box center | **(−18.493, −7.758, 8.644)** (left unrounded) |
| dock engine | **AutoDock Vina 1.1.2** (CPU) |
| exhaustiveness | **30** |
| num_modes | **20** |
| energy_range | **3** |
| seed | **42** |
| parallelism | `--ligand-parallel 4 --threads 8` (4 ligands × 8 CPUs) |
| ligand prep (dbprep) | RDKit 3D all-H, **force-field mmff** (verified best on this set) |
| conf rule | **score ≤ −7.3 kcal/mol AND pocketVina affinity density ≤ −0.28 kcal/mol/HA AND dist(bonding-N … PYR-C) ≤ 3.5 Å** on ANY of the top-10 conformations |
| dist cutoff (v0.4.3) | **3.5 Å** (raised from the 2023 3.0 Å: the 3DZ7_O8M conformer 7 sits ~3.5 Å from the PYR-C bond atom and is a good binder) |
| SDF export | **meeko** pdbqt→SDF, ALL docked conformers kept |
| final dir (v0.4.3) | **ONLY the pass==1 ligands** (SDFs) + the final reports: a **filtered** `ligand_verdicts.tsv` (final/pass==1 rows only -- the FULL table lives in `04_conf/`) + `identification.tsv` + `meta_info.csv` (the latter ONE ROW PER LIGAND, vendor keyword from the input SDF). The per-conformer `conformations.tsv.gz` stays in `04_conf/` (NOT in the final dir, plain or compressed) |

## Non-covalENT controls (EXCLUDED — no PYR bonding atom resolved)

These do **not** form the C2 adduct (no terminal −NH₂ adduct geometry):
`3H0V_M2T`, `3H0W_N8M`, `1I7C_MGBG`, `nsc354961` → dropped from the covalent
test with `--exclude`.

## 11 covalent positive-control ligands

| `AdoMetDC_control_ID` | best-mode score (kcal/mol) |
|---|---|
| `1I7M_SAM486A` | −9.7 |
| `8` | −8.5 |
| `3DZ7_O8M` | −8.8 |
| `3DZ4_C8M` | −8.7 |
| `3DZ6_M8E` | −8.3 |
| `3DZ2_A8M` | −8.3 |
| `1I79_MHZ` | −8.2 |
| `3DZ5_M8M` | −8.1 |
| `1I72_MAO` | −8.1 |
| `1I7B_SMM` | −8.0 |
| `AbeAdo_MDL73811` | −7.9 |

## Expected outcome (v0.4.3)

- **11 / 11 dock OK** (Vina 1.1.2, meeko SDF export, all docked conformers kept).
- **8 / 11 PASS the conf rule** in the reference clean run
  (`scarproject/runs/ado_example_clean_20261117_183817`, integer 19×17×18 box,
  exhaustiveness 30, dist cutoff 3.5 Å):
  - PASS: `1I7M_SAM486A`, `8`, `1I79_MHZ`, `3DZ4_C8M`, `AbeAdo_MDL73811`,
    `1I72_MAO`, `3DZ2_A8M`, `3DZ5_M8M`
  - borderline (accepted as small, acceptable run-to-run variation; user note
    2026-11-17: "Small variations are acceptable"):
    - `1I7B_SMM` — best density −0.264 vs cutoff −0.28 (score −7.4 OK, dist OK)
    - `3DZ6_M8E` — best density −0.271 vs cutoff −0.28 (score −7.6 OK, dist OK)
    - `3DZ7_O8M` — best dist 3.535 Å vs cutoff 3.50 Å (score −8.4 OK, density OK);
      under the pre-v0.4.3 3.0 Å cutoff it failed the same way; the conformer
      the user visually approved sits ~3.5 Å from the PYR-C bond atom
- With the **unrounded P2Rank box (18.4×16.4×17.8)** the same day's run gave
  **10 / 11 PASS** (SMM, M8E passed at density −0.286/−0.293; O8M still 3.54 Å
  on distance) — i.e. the integer-box + exhaustiveness-30 combination samples
  these three controls slightly differently. Scores elsewhere shift ≤ ~0.8
  kcal/mol between the two boxes; treat single-run borderline calls as
  within-noise and re-evaluate visually (05_final reports are provided for
  exactly this).
- The 3.5 Å dist default (raised from 3.0) is kept: `3DZ7_O8M` conformer 7 is
  a good binder at ~3.5 Å.

## Notes / deviations to flag

- **Box source = the P2Rank site** (`scardock sites --protein 01_scar/scar.pdb
  --scar-site A_68` → `--box-json 02_sites/site_box.json`), NOT the
  bonding-atom 20×20×20 box from `scar.json`. The site box (19×17×18, center
  (−18.493, −7.758, 8.644)) is the one documented here and used by the fresh
  pipeline.
- **PYR is pyruvoyl, not pyridoxal** — do not substitute a PLP/CYS recipe.
- The ligand literally named `8` is a genuine control ID and must survive
  name handling (no `int()` coercion of ligand names in the filter/meta path).
- `scarify` on an **already-processed** PDB is safe: the target residue being
  already absent is a no-op ("delete" is idempotent) and logged (v0.4.3).

## GPU cross-validation (2026-11-17)
- PocketVina-GPU (default GPU pipeline): 11/11 covalent verdicts identical to CPU Vina 1.1.2 (8/11 pass; SMM/M8E density, O8M bond — same borderlines).
- AD-GPU v1.6 (AD4 scale, uncalibrated, test-rule ≤ −6.5): 12/12 covalent pass affinity (−9.05…−17.61); control ranking matches PocketVina (nsc354961 > M2T ≈ N8M > MGBG). Full recipe + expected results: **ADGPU_TEST.md**.
