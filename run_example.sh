#!/bin/bash
# SCARdock release example — AdoMetDC (3DZ5) PYR-68 covalent-inhibitor benchmark.
# FRESH, FULLY-LOCAL pipeline (v0.4.3): NO RCSB network (uses the shipped
# 3DZ5.pdb), P2Rank site box via `sites`, Vina 1.1.2, meeko SDF, and a
# verdict-filtered final dir (ONLY pass==1 ligands + the conf reports).
#
# PIPELINE: scarify -> receptor -> sites -> dbprep -> dock -> conf -> sdfout
#   scarify : LOCAL PDB (3DZ5.pdb) -> SCAR-edited chain A (PYR-68 deleted, A+B kept)
#   receptor: ADFR `prepare_receptor -A` (adds hydrogens), both chains
#   sites   : P2Rank pocket1 (prob 0.862) EXPANDED to cover PYR A_68 -> 19x17x18 box
#   dbprep  : 2D SDF -> RDKit 3D all-H (mmff) -> PDBQT -> v0.4.3 validation gate
#   dock    : Vina 1.1.2, box from sites, 11 covalent ligands (4 parallel x 8 threads)
#   conf    : score <= -7.3 AND density <= -0.28 AND dist(PYR-C) <= 3.5 A, top-10
#   sdfout  : meeko SDF (all conformers), FINAL DIR = pass==1 ligands + reports
#
# Usage:  ./run_example.sh
#   Everything is created under $OUT (default: ./ado_example).
#   Tool paths: picked automatically from the SCARdock install environment
#   (~/.scardock-tools/…/scardock.env written by install.sh, e.g. the --vina
#   / --adfr / --java paths you passed). Override explicitly if needed:
#     VINA_BIN=/path/to/bin/vina ADFR_BIN=/path/to/bin/prepare_receptor ./run_example.sh
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"

# ---- 0) environment -------------------------------------------------------
# Prefer the env file install.sh generated (it records YOUR tool paths).
ENV_FILE="${SCARDOCK_ENV:-$HOME/scardock-tools/scardock.env}"
if [ -f "$ENV_FILE" ] && [ -r "$ENV_FILE" ]; then
  # shellcheck disable=SC1090
  . "$ENV_FILE" >/dev/null 2>&1 || true
fi

# scardock CLI: env PATH -> common venv locations
SCARDOCK="${SCARDOCK:-}"
if [ -z "$SCARDOCK" ]; then
  SCARDOCK="$(command -v scardock 2>/dev/null || true)"
fi
if [ -z "$SCARDOCK" ] && [ -x "$HOME/scardock-venv/bin/scardock" ]; then
  SCARDOCK="$HOME/scardock-venv/bin/scardock"
fi
if [ -z "$SCARDOCK" ] && [ -x "$HOME/envs/scardock/bin/scardock" ]; then
  SCARDOCK="$HOME/envs/scardock/bin/scardock"     # a dedicated env under the home dir
fi
[ -n "$SCARDOCK" ] && [ -x "$SCARDOCK" ] || {
  echo "FATAL: scardock CLI not found." >&2
  echo "  activate the install environment first:  source $HOME/scardock-tools/scardock.env" >&2
  echo "  or point at the CLI:  SCARDOCK=/path/to/bin/scardock ./run_example.sh" >&2
  exit 2; }
CLI_DIR="$(cd "$(dirname "$SCARDOCK")" && pwd)"

# Vina binary: env PATH/SCARDOCK_VINA_BIN -> vina on PATH
VINA_BIN="${VINA_BIN:-${SCARDOCK_VINA_BIN:-}}"
if [ -z "$VINA_BIN" ]; then VINA_BIN="$(command -v vina 2>/dev/null || true)"; fi
[ -n "$VINA_BIN" ] && [ -x "$VINA_BIN" ] || {
  echo "FATAL: Vina binary not found." >&2
  echo "  tell install.sh where it is:   ./install.sh --vina /path/to/autodock_vina_1_1_2.../bin/vina" >&2
  echo "  or for this run:               VINA_BIN=/path/to/bin/vina ./run_example.sh" >&2
  echo "  (Vina 1.1.2 downloads: https://vina.scripps.edu/downloads/)" >&2
  exit 2; }

# ADFR prepare_receptor: env → PATH
ADFR_BIN="${ADFR_BIN:-${SCARDOCK_ADFR_BIN:-}}"
if [ -z "$ADFR_BIN" ]; then ADFR_BIN="$(command -v prepare_receptor 2>/dev/null || true)"; fi
[ -n "$ADFR_BIN" ] && [ -x "$ADFR_BIN" ] || {
  echo "FATAL: ADFR prepare_receptor not found." >&2
  echo "  download ADFRsuite-1.0:  https://sannerlab.github.io/software/adfr/download.html" >&2
  echo "  then: ./install.sh --adfr /path/to/ADFRsuite-1.0/bin/prepare_receptor" >&2
  echo "  or for this run:          ADFR_BIN=/path/to/bin/prepare_receptor ./run_example.sh" >&2
  exit 2; }

OUT="${OUT:-$HERE/ado_example}"
PDB="${PDB:-$HERE/3DZ5.pdb}"                          # LOCAL PDB (never RCSB)
SDF="$HERE/adometdc_control_ligands.sdf"
THREADS="${THREADS:-8}"
LPAR="${LPAR:-4}"                                      # --ligand-parallel
FF="${FF:-mmff}"                                       # verified best on this set
SCORE_THR="${SCORE_THR:--7.3}"
AD_THR="${AD_THR:-0.28}"
DIST_THR="${DIST_THR:-3.5}"                            # v0.4.3 default (was 3.0)
BOND_ATOM="${BOND_ATOM:-C}"                            # PYR-68 C2 adduct carbon
EXCLUDE="${EXCLUDE:-3H0V_M2T,3H0W_N8M,1I7C_MGBG,nsc354961}"  # NON-covalent controls

echo "== SCARdock AdoMetDC benchmark (v0.4.3, fully local) -> $OUT"
echo "   scardock CLI: $SCARDOCK"
echo "   PDB(LOCAL)  : $PDB"
echo "   SDF         : $SDF"
echo "   VINA        : $VINA_BIN"
echo "   ADFR        : $ADFR_BIN"
[ -f "$PDB" ] || { echo "FATAL: local PDB not found: $PDB" >&2; exit 2; }

mkdir -p "$OUT" && cd "$OUT"
say() { printf "\n### %s\n" "$*"; }
chk() { if ! eval "$2"; then echo "CHECK FAILED: $1" >&2; exit 1; fi; echo "check OK: $1"; }

# ---- P2Rank model (needed by the sites stage) — auto-fetch if missing ----
# Java gate FIRST: P2Rank 2.5.1 (Groovy 4.0.28) only runs on Java 17–21;
# JDK 25/27 etc. break its build ("Unsupported class file major version").
JHOME="${JAVA_HOME:-}"
JAVABIN=""
for _cand in "${JHOME:-}/bin/java" "$HOME/scardock-tools/jre/bin/java" "$(command -v java 2>/dev/null || true)"; do
  [ -n "$_cand" ] && [ -x "$_cand" ] || continue
  JAVABIN="$_cand"; break
done
if [ -z "$JAVABIN" ]; then
  echo "FATAL: no Java found." >&2
  echo "  Fix A: re-run ./install.sh — it provisions a managed JRE 17 under ~/scardock-tools/jre, then: source ~/scardock-tools/scardock.env" >&2
  echo "  Fix B: install JDK 17 or 21 (apt openjdk-17-jre-headless | brew temurin@17 | conda openjdk=17) and export JAVA_HOME=/path/to/jdk" >&2
  exit 2
fi
JV="$("$JAVABIN" -version 2>&1 | head -1 | awk -F'"' '{print $2}' | awk -F. '{if ($1=="1") print $2; else print $1}')"
case "${JV:-}" in
  17|18|19|20|21) echo "   java (P2Rank) : $JAVABIN (v$JV — OK)" ;;
  *)
    echo "FATAL: Java v$JV found at $JAVABIN — P2Rank 2.5.1 needs Java 17–21 (JDK >= 25 breaks its Groovy build)." >&2
    echo "  Fix A: re-run ./install.sh — it provisions a managed JRE 17 under ~/scardock-tools/jre, then: source ~/scardock-tools/scardock.env" >&2
    echo "  Fix B: export JAVA_HOME=/path/to/jdk-17-or-21   (mac: …/jdk-17.0.x/Contents/Home)" >&2
    exit 2 ;;
esac
if ! ls "$HOME/.cache/pocketvina/"p2rank* >/dev/null 2>&1; then
  say "P2Rank model missing — fetching (pocketvina setup p2rank; needs Java 17+)"
  if [ -x "$CLI_DIR/pocketvina" ]; then
    "$CLI_DIR/pocketvina" setup p2rank
  elif command -v pocketvina >/dev/null 2>&1; then
    pocketvina setup p2rank
  else
    echo "FATAL: P2Rank model is missing and 'pocketvina' is not on PATH." >&2
    echo "  In the scardock venv run:  source $HOME/scardock-tools/scardock.env && pocketvina setup p2rank" >&2
    echo "  Java 17+ is required (conda: conda install -c conda-forge \"openjdk>=17\")." >&2
    exit 2
  fi
fi

say "1/6 scarify (LOCAL PDB -> SCAR structure) + receptor PDBQT (ADFR -A)"
"$SCARDOCK" scarify --wt-pdb "$PDB" --scar-site 68 --resname PYR \
   --chain A --chain B --action delete --bond-atom "$BOND_ATOM" \
   --out-dir 01_scar
chk "scar.json present" "test -s 01_scar/scar.json"
if grep -qE "^(ATOM|HETATM).*PYR" 01_scar/scar.pdb; then
  echo "CHECK FAILED: scar.pdb still has PYR rows (PYR-68 delete should have removed them)" >&2; exit 1
fi
echo "check OK: scar.pdb has no PYR rows (PYR-68 deleted)"
"$SCARDOCK" receptor --scar 01_scar --bin "$ADFR_BIN"
chk "receptor.pdbqt present" "test -s 01_scar/receptor.pdbqt"
N=$(grep -cE '^(ATOM|HETATM)' 01_scar/receptor.pdbqt)
echo "receptor atoms (both monomers A+B): $N"

say "2/6 sites (P2Rank pocket EXPANDED to PYR A_68 -> 19x17x18 box)"
"$SCARDOCK" sites --protein 01_scar/scar.pdb --scar 01_scar --scar-site A_68 \
   --out 02_sites
chk "site_box.json present" "test -s 02_sites/site_box.json"
SZ=$("$CLI_DIR/python" -c "import json;print('x'.join(str(s) for s in json.load(open('02_sites/site_box.json'))['size']))" 2>/dev/null \
   || python3 -c "import json;print('x'.join(str(s) for s in json.load(open('02_sites/site_box.json'))['size']))")
echo "P2Rank site box: $SZ (integer-rounded per v0.4.3; must be 19x17x18)"

say "3/6 dbprep (2D SDF -> RDKit 3D all-H [ff=$FF] -> PDBQT -> validation gate)"
"$SCARDOCK" dbprep --sdf "$SDF" --out prepared_db --force-field "$FF"
chk "15 prepared PDBQTs" "test \$(ls prepared_db/pdbqt/*.pdbqt 2>/dev/null | wc -l) -eq 15"
chk "validation.tsv: 15 PASS" "test \$(awk -F'\t' 'NR>1 && \$8==\"PASS\"' prepared_db/validation.tsv | wc -l) -eq 15"

say "4/6 dock (Vina 1.1.2, box from sites, 11 covalent ligands; non-covalent excluded: $EXCLUDE)"
"$SCARDOCK" dock --scar 01_scar --receptor-pdbqt 01_scar/receptor.pdbqt \
  --prepared prepared_db --exclude "$EXCLUDE" \
  --engine vina --vina-bin "$VINA_BIN" \
  --box-json 02_sites/site_box.json \
  --exhaustiveness 30 --num-modes 20 --energy-range 3 --seed 42 \
  --ligand-parallel "$LPAR" --threads "$THREADS" \
  --out 03_dock
chk "11 pose files" "test \$(ls 03_dock/posix_out/*_out.pdbqt 2>/dev/null | wc -l) -eq 11"

say "5/6 conf (score<=$SCORE_THR, AD<=$AD_THR, dist<=$DIST_THR A; top-10)"
"$SCARDOCK" conf --pose-dir 03_dock --scar 01_scar --prepared prepared_db \
   --score-thr "$SCORE_THR" --ad-thr "$AD_THR" --dist-thr "$DIST_THR" \
   --top-window 10 --out 04_conf
chk "11 verdict rows" "test \$(awk -F'\t' 'NF==11 && \$2 ~ /^[01]\$/ {n++} END{print n+0}' 04_conf/ligand_verdicts.tsv) -eq 11"
PASSN=$(awk -F'\t' 'NR>1 && $2=="1"' 04_conf/ligand_verdicts.tsv | wc -l)
FAILN=$(awk -F'\t' 'NR>1 && $2=="0"' 04_conf/ligand_verdicts.tsv | wc -l)
echo "verdicts: PASS=$PASSN FAIL=$FAILN (04_conf/ligand_verdicts.tsv)"
chk "04_conf has GZIP conformations.tsv.gz (and NO plain .tsv)" \
   "test -s 04_conf/conformations.tsv.gz && gunzip -t 04_conf/conformations.tsv.gz && test ! -e 04_conf/conformations.tsv"
echo "conformations.tsv.gz decompressed lines: $(gunzip -c 04_conf/conformations.tsv.gz 2>/dev/null | wc -l) (header + per-conf rows)"

say "6/6 sdfout (meeko SDF, FINAL DIR = pass==1 ligands + conf reports)"
"$SCARDOCK" sdfout --sdf prepared_db/ligands.original.0.sdf \
  --pose-dir 03_dock --out 05_final \
  --verdicts 04_conf/ligand_verdicts.tsv
chk "final dir has EXACTLY the 3 reports (ligand_verdicts.tsv, identification.tsv, meta_info.csv) and NO conformations.tsv(.gz)" \
   "test -s 05_final/ligand_verdicts.tsv && test -s 05_final/identification.tsv && test -s 05_final/meta_info.csv && test ! -e 05_final/conformations.tsv && test ! -e 05_final/conformations.tsv.gz"
ND=$(ls 05_final/*_out.sdf 2>/dev/null | wc -l)
echo "final SDFs (passers only): $ND"
NR=$(awk 'NR>1' 05_final/meta_info.csv 2>/dev/null | grep -c .)
echo "meta_info.csv data rows (ONE PER PASSING LIGAND): $NR"

say "done"
echo "  verdicts     : $OUT/04_conf/ligand_verdicts.tsv"
echo "  final (pass) : $OUT/05_final/  (pass==1 SDFs + ligand_verdicts.tsv [final ligands only] + identification.tsv + meta_info.csv)"
echo "  benchmark    : benchmark_record.md (next to this script)"
