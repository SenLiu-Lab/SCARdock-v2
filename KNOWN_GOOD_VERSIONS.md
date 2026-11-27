# SCARdock v0.4.3 / 2.0.0 / 2.0.1 — KNOWN-GOOD VERSIONS (reference / lock)

**Why this file exists:** the SCARdock result (scores, passes, bond distances) depends on the
exact versions of the third-party engines and python packages. Those packages keep moving
(e.g. PyPI `pocketvina` went 0.2.1 → 0.4.2 within days; rdkit/meeko release frequently).
An un-pinned fresh install can therefore produce **different numbers than the validated runs**,
and that is a *dependency change*, not a code bug. This file records the exact versions
verified with SCARdock **v0.4.3 (0.4.3-rc)** — reinstall with these versions to stay
comparable. (User instruction 2026-11-18.)

All sets below are **verified end-to-end** with SCARdock v0.4.3:
- **Set M (first passing version, Mac release test)** — full blind test install + AdoMetDC E2E,
  2026-11-18 (milestone `scardock-v0.4.3-rc_20261118_mac.tar.gz`).
- **Set B (lab CPU node, reference baseline)** — AdoMetDC 8/11 clean baseline 2026-11-17.
- **Set G (lab GPU node)** — PocketVina-GPU AdoMetDC run 2026-11-17.

## 2.0.0 (developed as v0.4.4, 2026-11-19) — CPU leg, Vina 1.2.7 (ADDED — v0.4.3 sets below stay the frozen baseline)

Verified end-to-end on a lab CPU node (dedicated venv, Python 3.11.18) with the AdoMetDC reference
benchmark (Vina 1.2.7 dock; anchors hold; max per-ligand best-score delta 0.58 kcal/mol vs the
frozen v0.4.3/1.1.2 result, no systematic shift). Run id: `ado_v044_20261119_141124`.

| package | 2.0.0 (lab CPU node, py 3.11.18) | note |
|---|---|---|
| rdkit | **2026.9.2** | up from 2026.9.1 (Set B) |
| meeko | **0.8.0** | unchanged |
| gemmi | **0.7.5** | PyPI line is 0.x — never pin >0.7 |
| scipy | **1.17.1** | Python-3.11 max (1.18.1 requires py ≥3.12) |
| pandas | **2.3.3** | within `>=1.5,<3` |
| numpy | **2.4.6** | Python-3.11 max (2.5.5 requires py ≥3.12) |
| pocketvina | **0.4.3** | **newest on PyPI (2026-11-19)**; up from 0.4.2 (Set M) / 0.2.1 (Set B) |

| engine | version/build | where | role |
|---|---|---|---|
| AutoDock Vina (2.0.0 target) | **1.2.7** (prebuilt `AutoDock-Vina_1.2.7_linux_x86_64`) | lab CPU node (dedicated tools dir; the `vina127/AutoDock-Vina-1.2.7/` dir there is **source, no bin**) | CPU engine; uses `--cpu` (not `--threads`) — package probes `--help` |
| AutoDock Vina via **pip** (2.0.0 installer default, r2+) | **vina 1.2.7** (PyPI package, measured on a lab CPU node 2026-11-19; engine = Python extension + bundled Boost .so; **no CLI in the wheel**) | any venv: `pip install vina`; SCARdock `vina` CLI added by `install.sh` (venv `lib/scardock/vina_cli.py` + `bin/vina` launcher) | the default engine path of `install.sh` (2.0.0 r2/r3). macOS needs **system Boost** for the engine to load — conda-forge `boost-cpp` is the user-verified remedy (macOS 27); absent Boost → installer installs prebuilt 1.1.2 first. Same 1.2.7 scale: SAM486A −9.731 via the pip+CLI path (exact match vs the prebuilt reference) |
| AutoDock Vina prebuilt (fallback binaries) | **v1.2.7** (forlilab release `vina_1.2.7_{linux,mac}_{x86_64,aarch64}` — latest stable per vina.scripps.edu) → then **1.1.2** (scripps `autodock_vina_1_1_2_linux_x86.tgz` / `_mac_64bit.tar.gz`; the `linux_64bit` URL is a 404) | installer downloads to `~/scardock-tools/engines/vina` | fallback #1 / last resort (labeled in the install log) |
| AutoDock Vina (frozen reference) | **1.1.2 (May 11, 2011)** | lab CPU node (dedicated tools dir) | frozen v0.4.3 benchmark engine |

Pin the 2.0.0 CPU-node set manually:
```
rdkit==2026.9.2  meeko==0.8.0  gemmi==0.7.5  scipy==1.17.1  pandas==2.3.3
numpy==2.4.6  pocketvina==0.4.3
```
(The pyproject `lock` extra still pins the frozen v0.4.3 Set-M release set — `pip install 'scardock[lock]'`.)

## Python core (CPU pipeline: scarify / receptor / sites / dbprep / conf / sdfout)

| package | Set M (Mac release test, py 3.12.8) | Set B (lab CPU node, py 3.11.18) | note |
|---|---|---|---|
| rdkit | **2026.9.2** | 2026.9.1 | 3D gen / minimization / SDF |
| meeko | **0.8.0** | 0.8.0 | pdbqt generation |
| gemmi | **0.7.5** | 0.7.5 | meeko hard dep (undeclared!) — PyPI line is 0.x, never pin >0.7 |
| scipy | **1.18.1** | 1.17.1 | meeko hard dep (undeclared!) |
| pandas | **2.3.3** | 2.3.3 | |
| numpy | **2.5.5** | 2.4.6 | |
| pocketvina | **0.4.2** | 0.2.1 | PyPI package: sites/P2Rank launcher + CLI. Both produced consistent control results; 0.4.2 is the installer default (Mac). |
| P2Rank | **2.5.1** | 2.5.1 | model + `p2rank.jar` (bundled Groovy 4.0.28) — **Java 17–21 only** |
| Java (P2Rank) | **17.0.21+9 (Temurin, SCARdock-managed)** | 17.0.18 (system) | JDK 25 → P2Rank hang; JDK 27 → hard crash. Use 17–21. |
| Pillow | — | 13.0.0 | transitive (pandas/io) |

## Engines (binaries — version strings matter, do not hot-swap)

| engine | version/build | where | role |
|---|---|---|---|
| AutoDock Vina | **1.1.2 (May 11, 2011)** | Mac catalina build / lab CPU node (linux 64bit, dedicated tools dir) | CPU default engine (SCARdock) |
| ADFRsuite | **v1.0** (`ADFRsuite_x86_64Linux_1.0` / mac) | `bin/prepare_receptor` | receptor prep |
| PocketVina-GPU (PyPI pkg) | **0.3.0** (`__version__`, lab GPU node site-packages, py 3.9.18) | with `PocketVina-GPU` OpenCL engine (Vina-GPU backend), `OpenCL/` ICD libs | GPU default engine (SCARdock-gpu) |
| PocketVina-GPU deps (GPU node, py3.9) | rdkit 2024.3.2, numpy 2.0.2, pandas 2.3.2 | site-packages dir | env only |
| AutoDock-GPU | **v1.6** (`AutoDock-GPU-1.6` 128wi build, CUDA 12 target; runs on CUDA 13.1 node) | lab GPU node build dir / `AutoDockVina-GPU-v1.6_linux_x64_cuda12_128wi` | cross-validation leg only |
| OpenCL ICD (GPU node) | `/usr/lib64/libOpenCL.so.1.0.0` (LD_PRELOAD) | GPU compute node | PocketVina-GPU |
| GPU HW | NVIDIA RTX 5090 D 32 GB ×4 per node | lab GPU cluster | |

## How to pin (reproduce a verified run)
```bash
pip install 'scardock[lock]'          # exact pins = Set M (release-verified Mac set)
```
or manually (Set M):
```
rdkit==2026.9.2  meeko==0.8.0  gemmi==0.7.5  scipy==1.18.1  pandas==2.3.3
numpy==2.5.5  pocketvina==0.4.2
```
Engines are not pip packages: keep the binaries listed above (Vina 1.1.2 May-2011 build,
ADFRs v1.0, the GPU-node PocketVina-GPU 0.3.0 install, AD-GPU v1.6) — do **not** substitute a
newer engine binary when comparing with published/validated results.

## Change-control rule
- Before any benchmark comparison: record `pip list` + engine version strings at run start.
- If a third-party version differs from this file and a run looks "off", suspect the
  dependency first, before suspecting SCARdock code.
- A dependency bump that changes scores must be re-baselined (AdoMetDC controls) before use.
