# Installing SCARdock 2.0

**Author:** Sen Liu (senliu.ctgu@gmail.com)

SCARdock is a single Python package (`scardock`) with four pipelines:

| pipeline | engine | scale | notes |
|---|---|---|---|
| **cpu-vina** | AutoDock Vina **1.2.x** (default: `pip install vina` 1.2.7 into the scardock venv; prebuilt 1.1.2 = fallback) | benchmark scale (1.2.7 re-validated vs the 1.1.2 reference) | default `--engine vina` |
| **PocketVina** | pocketvina **0.4.x** (pip, CPU or **GPU**) | same scale as cpu-vina | `--engine api\|cli`; GPU via CUDA torch + cuDNN |
| **Vina-GPU** | AutoDock-GPU **v1.6** (binary) | different scale (do not mix scores with Vina/PocketVina) | separate binary, passed via `--vina-bin` |
| **CLI front-end** | `scardock …` | — | stages: scarify → receptor → sites → dbprep → dock → conf → sdfout |

Everything else the pipelines need is **pre-installed third-party** (the
package itself declares only `rdkit, pandas, numpy, meeko`):

| tool | why | used by | how to provide (preferred first) |
|---|---|---|---|
| Python **≥ 3.9** (3.9–3.12 tested; 3.11 recommended) | runtime | all | OS python / pyenv / conda → `--python PATH` |
| **AutoDock Vina 1.2.x** (engine) | cpu-vina engine | `dock` | **default: `pip install vina` (1.2.7) into the scardock venv + the SCARdock `vina` CLI** (installer does both); pre-installed binary: `--vina PATH` / `SCARDOCK_VINA_BIN`; fallback: official 1.1.2 prebuilt (installer downloads) |
| **PocketVina ≥ 0.3.0** | `sites` stage (P2Rank) + SCARdock-gpu | `sites`, `dock --engine` | `pip install 'pocketvina>=0.3.0'` (installer does this) |
| **Java 17+** | P2Rank inference (jvm) | `sites` | apt `openjdk-17-jre-headless` / brew `temurin@17` / `--java PATH` |
| **ADFRsuite 1.0** `prepare_receptor` | receptor prep (`-A hydrogens`) | `receptor` | pre-installed: `--adfr PATH` / `SCARDOCK_ADFR_BIN` |
| **MGLTools** `prepare_receptor4.py` | receptor-prep fallback | `receptor` | `conda install -c conda-forge mgltools` / `--mgltools PATH` |
| (optional) **CUDA + cuDNN** | PocketVina on GPU | `dock --engine api` on a GPU node (e.g. an RTX 5090-class card) | see "GPU" below |

> Mixing engines: **cpu-vina (1.2.x) and PocketVina share the same scoring
> scale** (the 1.2.7 AdoMetDC run re-validated the anchors vs the 1.1.2
> reference); Vina-GPU v1.6 is on a different scale — keep score thresholds
> per-engine.

## Vina engine (2.0.x default: `pip install vina`)

`install.sh` provides the cpu-vina engine in this order:

1. **You passed `--vina` (or `SCARDOCK_VINA_BIN`)** → used as-is (1.1.2 or
   1.2.x binary).
2. **Default: the official AutoDock Vina 1.2.x PyPI package** (`pip install
   vina` → **vina 1.2.7**) installed into the scardock venv. The package is
   the complete Vina engine compiled as a Python extension (bundled Boost on
   Linux), but ships **no CLI executable** — so `install.sh` also installs
   the **SCARdock `vina` CLI** (`<venv>/lib/scardock/vina_cli.py` + a
   `<venv>/bin/vina` launcher): the standard Vina CLI surface
   (`--receptor/--ligand/--center/--size/--exhaustiveness/--num_modes/--seed/
   --out/...`, Vina 1.2 vocabulary) driving that engine. `scardock.env`
   records the venv `bin/` so the CLI is found by `run_example.sh` and the
   `dock` stage. The actual version + source are reported in the
   `--check` table and the post-install summary
   (`SCARDOCK_VINA_SOURCE`).
3. **Fallback (pip unavailable / no wheel / engine won't load):** official
   prebuilt binaries, clearly labeled — first the **v1.2.7** binary
   (forlilab release, the latest stable per vina.scripps.edu), then the
   **1.1.2** prebuilt (vina.scripps.edu) as the last resort.

**macOS Boost note (verified 2026-11-19, macOS 27):** the pip vina 1.2.7
engine links the **system Boost**, which Macs usually lack. `install.sh`
checks for Boost (Homebrew boost, conda-forge boost-cpp envs, standard
paths, or an already-working pip vina). If Boost is absent it **still
completes the install with the prebuilt Vina 1.1.2** (working engine
immediately) and prints the upgrade remedy — the **conda** recipe first
(user-verified on macOS 27, where prebuilt boost is absent):

```
conda create -n vina python=3.11
conda activate vina
conda install -c conda-forge numpy boost-cpp swig
pip install vina
```

then **re-run `install.sh`** — it detects Boost and switches to Vina 1.2
(`brew install boost` works too, as a secondary alternative).

## Fresh install (Linux / macOS)

```bash
cd scardock-v2.0.1              # the unpacked tarball (or a package checkout)
./install.sh --yes                 # auto-detects platform, installs what is missing
source ~/scardock-tools/scardock.env
scardock --version                 # expect: SCARdock 2.0.1
```

Useful flags (all path flags **prefer your pre-installed tool** and skip the
install/download when given):

```
--check                  verify an environment only; installs nothing; rc = #failures
--pkg DIR                install the package from this local dir (default: script's dir if it is the package)
--python PATH            pre-installed Python ≥3.9 to build the venv from
--venv DIR               venv location            (default ~/scardock-venv)
--prefix DIR             tool prefix + env file   (default ~/scardock-tools)
--vina PATH              pre-installed Vina binary (1.1.2 or 1.2.x)   (SCARDOCK_VINA_BIN)
--adfr PATH              pre-installed prepare_receptor (ADFR) (SCARDOCK_ADFR_BIN)
--mgltools PATH          pre-installed prepare_receptor4.py      (SCARDOCK_MGLTOOLS)
--java PATH              pre-installed Java 17+ binary
--no-gpu                 skip PocketVina/torch (CPU-only minimal install)
```

> **Path flags accept relative and `~` paths** (`--adfr ../ADFR/...`,
> `--vina ./tools/vina`, `--java ~/jdk/bin/java`, `--python ~/envs/x/bin/python`):
> `install.sh` normalizes every path argument to an **absolute** path at
> intake (before existence checks and before it is recorded into
> `scardock.env`), so `--adfr ../ADFR` behaves exactly like the absolute form.

### Example: lab machine with pre-installed tools (a pre-provisioned lab node)

```bash
./install.sh \
  --python ~/envs/scardock/bin/python \
  --vina      ~/vina112/vina \
  --adfr      /data/programs/ADFRsuite-1.0/bin/prepare_receptor
```

### Verify any setup (works on a machine that already runs SCARdock)

```bash
./install.sh --check --vina ~/vina112/vina --adfr /data/programs/ADFRsuite-1.0/bin/prepare_receptor --python ~/envs/scardock/bin/python
# PASS/FAIL table; non-zero exit if anything core is missing
```

## Versions (known-good reference — read before trusting a fresh install)

SCARdock scores depend on the EXACT third-party versions (pocketvina, meeko, rdkit,
scipy, gemmi, the Vina/ADFR binaries). Those packages keep updating (e.g. PyPI
`pocketvina` 0.2.1 → 0.4.2 within days), and a newer un-pinned install can give
**different numbers than the validated runs** — a dependency change, not a bug.

- **Reference matrix (verified sets):** `KNOWN_GOOD_VERSIONS.md` (Mac first-passing set,
  CPU baseline set, GPU set + engine builds).
- **One-command pinning (Mac/release-verified set):** `pip install 'scardock[lock]'`.
- Record `pip list` + engine version strings at the start of any benchmark, and if a
  third-party version differs from the reference, suspect the dependency first.

## Platform notes

- **Linux (x86_64)** — full support. Package managers: apt, dnf, pacman are
  all probed for Java; pip wheels for RDKit/meeko/pocketvina are standard.
- **macOS**
  - *Intel*: full support (pip vina 1.2.7 needs **Boost** — see the
    "Vina engine" section above; the 1.1.2 fallback ships a mac x86_64 build).
  - *Apple Silicon*: RDKit/meeko/pocketvina have arm64 wheels; the pip
    vina 1.2.7 arm64 wheel works once **Boost** is present (conda-forge
    `boost-cpp` is the verified route on macOS 27). The 1.1.2 mac build is
    x86_64 — install Rosetta (`softwareupdate --install-rosetta
    --agree-to-license` or `brew install --cask rosetta`) if you use the
    1.1.2 fallback, or pass `--vina` with an M-series binary
    (e.g. the official v1.2.7 mac arm64 prebuilt). `brew install temurin@17`
    covers P2Rank.
- **Windows** — recommended route: **WSL2 (Ubuntu)** and run the same
  `./install.sh`. Native Windows best-effort: Python from python.org →
  `py -3.11 -m venv venv && venv\Scripts\pip install rdkit meeko pandas numpy
  pocketvina <pkg-dir>`; Vina 1.1.2 Windows build from
  <https://vina.scripps.edu/download/>, then set `SCARDOCK_VINA_BIN`
  (e.g. `setx SCARDOCK_VINA_BIN C:\tools\vina\bin\vina.exe`); Java 17 from
  Adoptium. Receptor prep: conda-forge `mgltools` → `prepare_receptor4.py`.

## GPU (PocketVina on a CUDA box)

```bash
pip install 'pocketvina>=0.3.0'            # CPU torch by default
# CUDA: install the matching torch+cuDNN for your driver first, e.g.
pip install torch --index-url https://download.pytorch.org/whl/cu121    # example: CUDA 12.1
```
P2Rank (used by `sites`) is **CPU/JVM** on GPU machines too — the jar +
models are auto-fetched to `~/.cache/pocketvina/` on first `sites` run
(needs Java 17+).

## What the env file does

`~/scardock-tools/scardock.env` (generated; safe to edit):

```bash
source ~/scardock-tools/scardock.env   # activates the venv, exports:
                                       #   SCARDOCK_VINA_BIN, SCARDOCK_ADFR_BIN,
                                       #   SCARDOCK_MGLTOOLS (if found), PATH
```

## Minimal sanity check after install

```bash
scardock --version
# full end-to-end check (self-contained, ships with the package):
cd examples/adometdc
OUT=~/ado_example ./run_example.sh   # local PDB + combined SDF, no network
```

## Uninstall

`uninstall.sh` in the package root removes what `install.sh` created
(the venv `~/scardock-venv` and the prefix `~/scardock-tools`):

```
./uninstall.sh              # interactive (asks for confirmation)
./uninstall.sh --yes        # non-interactive
./uninstall.sh --venv P --prefix P     # explicit locations
./uninstall.sh --keep-venv            # keep the Python venv, remove the rest
```

It does **not** touch tools you installed or passed yourself (`--vina`, `--adfr`,
`--java`, `--python`): a Vina you downloaded, ADFRsuite, or conda openjdk stay
where they are. Remove them with their own tools if you want
(e.g. `conda remove openjdk` in the env that got it).

## Java for P2Rank (sites stage)

**Use Java 17–21.** P2Rank 2.5.1 ships Groovy 4.0.28, which fails under
newer JDKs (25/27) with "Unsupported class file major version" — a known
P2Rank/Groovy limitation, not a SCARdock setting.

`install.sh` handles this for you:

* a Java 17–21 already on the box (or your `--java`, if in 17–21) is used as-is;
* otherwise it provisions a **managed Temurin JDK 17** under
  `~/scardock-tools/jre` and pins `JAVA_HOME` to it in `scardock.env`;
* `run_example.sh` checks the Java window before step 2 and says exactly what to do if it is off.

So a system/conda/brew Java 25+ can no longer break the sites stage, and
`uninstall.sh` removes the managed JRE with the rest (your own Java is never
touched).
