# Changelog

## 2.0.1 (2026-11-21; warhead table encoded in-package)

- **Warhead embedding:** the 54-entry v5 warhead table is now embedded in-package
  (encoded with zlib + base64 inside `scardock_gpu/warheads.py` and decoded at
  import time; `data/warheads_v5.csv` is no longer shipped in the package.
  Runtime behaviour is unchanged — `dbprep` / `dock` / `conf` match every
  current-table warhead with NO extra input; `--warheads FILE` still accepts
  a user-supplied table.
- **Version stamps:** `pyproject.toml` `version`, `__init__.__version__`,
  README / INSTALL / docs site / `SCARDOCK_VER` fallbacks all read 2.0.1;
  stale build artifacts (old `build/`, `egg-info` with the plain table)
  removed from the source tree.
- **Verified (lab CPU node):** decoded table identical to the 2.0.0-RC
  table (54/54 entries); 8/8 warhead-matching probes and wh1/wh9
  bonding-atom matches identical to the 2.0.0-RC build; the AdoMetDC E2E
  verdicts, `meta_info.csv` and final SDF set are byte-identical to the
  validated 2.0.0 (r7) run.
- **SDF validator fix (src/scardock_gpu/validate_sdfs.py):** per-conformer / multi-record SDF
  files were mis-validated (the atom-line scan swept later records; records after the first
  failed strict RDKit parsing on leading blank lines at record boundaries; the atom regex
  rejected standard 3-space coordinate columns; the heavy-atom stability check was applied
  per file, flagging legitimate multi-ligand files). Rewritten: exact per-record atom/bond
  sections, multi-conformer coordinate-set checks, blank-line tolerant, per-ligand (name +
  atom count) heavy-count consistency. Verified on all 10 AdoMetDC E2E SDFs (20 records each,
  PASS) and the vendor 15-ligand example (PASS); negative tests (bad bond order, missing atom
  lines) correctly FAIL.

## 2.0.0 (2026-11-19; 3rd-party dependency update + Vina 1.2.7 CPU engine)


> **Re-versioning note (user direction 2026-11-19):** this build was developed as
> v0.4.4 and is released as **SCARdock 2.0 / 2.0.0** — the prior SCARdock protocol
> is already published, so the new code is presented as the SCARdock 2.0 successor.
> This section is the v0.4.4 work, not a duplicate of it.

- **r5 → r6 (2026-11-20, author corrections):** the pocket-definition stage (`sites` → `02_sites/site_box.json`) is now a first-class step in every workflow description (Manual, agent brief, README quickstart, Agent page; step counts 7 → 8); engine version strings aligned with the shipped set (Vina 1.1.2/1.2.x default; PocketVina 0.4.x); the SCARdock publication list expanded (incl. the SUMO E1 / MAT2A–AdoMetDC axis, *Bioorg. Chem.* 2025, 164, 108930) and the acknowledgements reworked per the author.
- **Version 2.0.0** (pyproject `version`, `__init__.__version__`, `sdfout.SCARDOCK_VER`,
  README Package line; author metadata Sen Liu <senliu.ctgu@gmail.com> in pyproject,
  `__init__`, README header, and the docs site). The v0.4.3 milestone (SHA a2a5eab7…da32)
  stays the frozen reference.
- **Third-party deps updated to current within constraints** (lab CPU node, Python 3.11.18): pocketvina 0.2.1 → **0.4.3** (newest on PyPI); rdkit 2026.9.1 → **2026.9.2**; meeko 0.8.0 / gemmi 0.7.5 / pandas 2.3.3 unchanged; scipy **1.17.1** and numpy **2.4.6** are the Python-3.11 max (1.18.1 / 2.5.5 require Python ≥3.12). See KNOWN_GOOD_VERSIONS.md "2.0.0" set.
- **CPU docking engine validated on AutoDock Vina 1.2.7** (prebuilt binary `AutoDock-Vina_1.2.7_linux_x86_64`; this build uses `--cpu`, NOT `--threads` — the package probes `--help` at runtime and passes the correct flag). Vina 1.1.2 remains the frozen-reference engine.
- **No code changes to the docking/filter pipeline in this version** — the 2.0.0 delta vs v0.4.3 is the updated dependencies + the Vina 1.2.7 engine, both re-validated against the frozen v0.4.3 AdoMetDC result (below).

### AdoMetDC reference benchmark (2.0.0 vs frozen v0.4.3, 8/11)
- 2.0.0 (Vina 1.2.7): **10/11** covalent PASS. The two extra passes are the reference-flagged borderlines (1I7B_SMM density, 3DZ7_O8M dist) that Vina 1.2.7 scoring now clears; 3DZ6_M8E still fails.
- Anchors hold: **1I7M_SAM486A qualifies** (best −9.727); **MGBG (1I7C_MGBG) fails** the score gate (best −6.854, below −7.3).
- Per-ligand best-score deltas (Vina 1.2.7 vs frozen 1.1.2 ref): max **0.58 kcal/mol** (1I7B_SMM, flagged borderline); all other 10 within ±0.2. **No systematic 1–2 kcal shift.**
- Robustness: num-modes 10 vs 20 give identical pass counts; a Vina 1.1.2 re-run on the 2.0.0 stack reproduces the reference (SAM486A exact, most within ±0.1) → code/deps behavior-preserving. Full run: project run dir `ado_v044_20261119_141124/` (lab CPU node).

### Installer revisions (Mac-mini blind test, 2026-11-19)

- **r1 → r2 (2026-11-19, user Mac test findings):** two installer fixes,
  version string unchanged (2.0.0):
  1. **Vina default = `pip install vina` into the scardock venv** (user
     directive). The official PyPI `vina` package (measured **1.2.7** on
     lab CPU node, 2026-11-19) is the complete Vina engine as a Python extension
     (bundled Boost on Linux) but ships **no CLI** — so `install.sh`
     installs it via pip AND adds the SCARdock `vina` CLI bridge
     (`vina_cli.py` → `<venv>/lib/scardock/vina_cli.py` + `<venv>/bin/vina`
     launcher, the standard Vina CLI surface speaking the 1.2 vocabulary).
     `scardock.env` records the venv `bin/` + `SCARDOCK_VINA_SOURCE`.
     The old official 1.1.2 prebuilt download is demoted to **fallback**
     (clearly labeled), and `--vina` (any binary) is always honored first.
     `--check` and the summary report the actual version + source.
     Verified on a lab CPU node: scratch-venv `vina --version` = 1.2.7; SAM486A
     re-docked through the pip+CLI path = **−9.731** (exact match with the
     prebuilt 1.2.7 reference; box 19×17×18 @ (−18.493, −7.758, 8.644),
     ex30/nm10/seed42).
  2. **Path-flag normalization:** `--adfr/--vina/--python/--java/--pkg/
     --venv/--prefix` are normalized to **absolute** paths at intake (the
     `cd $(dirname) && pwd -P` idiom — portable across Linux/macOS/WSL2,
     no `realpath`/`readlink -f` dependency), before existence checks and
     before `scardock.env` is written — `--adfr ../ADFR` now behaves
     exactly like the absolute form (the user's Mac failure mode).
- **r2 → r3 (2026-11-19, user Mac follow-up, macOS 27):** the pip vina 1.2.7
  engine links the **system Boost**, which Macs usually lack (the pip
  install succeeds; the engine then fails to load). `install.sh` now:
  (a) **checks for Boost first on macOS** (Homebrew boost, conda-forge
  `boost-cpp` envs, standard paths, or an already-working pip vina);
  (b) **Boost present** → `pip install vina` 1.2.x into the venv (the
  default) + the SCARdock `vina` CLI, verified before acceptance;
  (c) **Boost absent** → **still installs the prebuilt Vina 1.1.2**
  (working engine immediately) and prints the upgrade remedy with the
  **conda recipe first** (user-verified on macOS 27, where prebuilt boost
  is absent): `conda create -n vina python=3.11` → `conda activate vina` →
  `conda install -c conda-forge numpy boost-cpp swig` → `pip install vina`
  — "then re-run install.sh — it will detect Boost and use Vina 1.2"
  (`brew install boost` secondary). The env file records
  `SCARDOCK_VINA_SOURCE` (e.g. `prebuilt 1.1.2 (install.sh)`) so the
  upgrade is clean. Also: **fallback download URLs fixed** (the old
  `linux_64bit` scripps URL is a 404; correct 1.1.2 name is
  `autodock_vina_1_1_2_linux_x86.tgz`, verified 200) and a **v1.2.7
  prebuilt** (forlilab release — the latest stable per vina.scripps.edu)
  is now fallback #1 ahead of 1.1.2 (last resort) on the non-mac paths.
  Both macOS branches proven via a stub test matrix (macOS branch exercised on Linux through an OS-override seam) (fake brew /
  fake pip / boost-failing engine shims).

- **r3 → r4 (2026-11-19, user Mac follow-up #2 — "stuck at step 4/5 (Java)"):** root cause = the step-4 fallback (managed Temurin 17 download via api.adoptium.net → GitHub release assets) had no timeout and no progress display, so a slow/blocked network hung it indefinitely — while the local 17–21 Java scan missed common locations. `install.sh` now: (a) the managed-JRE download uses `--connect-timeout 20 --max-time 1800` + a progress bar, so it fails fast with the exact remedy instead of hanging; (b) detection also scans Homebrew `temurin@17/21`, Intel-Mac `/usr/local/opt/openjdk@17/21`, and the active conda base `bin/java`. Quick fix without waiting for this revision: put a 17–21 JDK on PATH (e.g. `conda install -c conda-forge openjdk=17` in the active env, or `brew install temurin@17`) and re-run install.sh — or pass `--java <dir containing bin/java>`.

