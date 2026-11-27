#!/usr/bin/env bash
# ============================================================================
# SCARdock installer / environment checker  (v0.4.x)
#
# Sets up a fresh environment for the four SCARdock pipelines:
#   * cpu-vina      : AutoDock Vina 1.2.x (official 'vina' PyPI package —
#                     DEFAULT, installed into the scardock venv; the 1.1.2
#                     prebuilt download remains as a clearly-labeled FALLBACK)
#   * PocketVina    : pocketvina 0.3.0 (CPU or GPU)
#   * sites/P2Rank  : P2Rank via PocketVina (needs Java 17+; model auto-fetched)
#   * receptor prep : ADFRsuite prepare_receptor (or MGLTools fallback)
#   * core          : Python 3.9+ venv with RDKit, meeko, pandas, numpy
#
# Platforms: Linux (x86_64/arm64), macOS (Intel + Apple Silicon, best effort
# where a prebuilt binary is missing). Windows: run this script inside WSL2,
# or follow the manual steps in INSTALL.md.
#
# QUICK START (fresh machine):
#   cd <scardock-package-dir>
#   ./install.sh --yes
#   source ~/scardock-tools/scardock.env      # activates venv + tool paths
#   scardock --version
#
# USING PRE-INSTALLED TOOLS (preferred when the lab already has them):
#   ./install.sh --check --vina /opt/vina112/vina --adfr /data/programs/ADFRsuite-1.0/bin/prepare_receptor
#   ./install.sh --vina /opt/vina112/vina --adfr /opt/adfr/prepare_receptor --python /opt/python3.11/bin/python3
#
# Environment-variable equivalents of the path flags:
#   SCARDOCK_VINA_BIN, SCARDOCK_ADFR_BIN, SCARDOCK_MGLTOOLS, SCARDOCK_PYTHON
#
# Exit codes: 0 = all good (or --check all passed), 1 = failures, 2 = usage.
# ============================================================================
set -uo pipefail

# ---------------- defaults / arguments ----------------
CHECK_ONLY=0
YES=1
PKG=""                 # local package dir (default: script's own dir if it has src/)
VENV=""                # default: ~/scardock-venv
PREFIX=""              # default: ~/scardock-tools
VINA=""                # pre-installed vina binary (flag)
ADFR=""                # pre-installed prepare_receptor (ADFR)
MGLTOOLS=""            # pre-installed MGLTools prepare_receptor4.py
JAVABIN=""             # pre-installed java
NO_GPU=0
PYTHON_BIN=""          # pre-installed python interpreter (flag)

usage() { sed -n '2,40p' "$0" | sed 's/^# \{0,1\}//'; }

while [ $# -gt 0 ]; do
  case "$1" in
    --check)      CHECK_ONLY=1; shift ;;
    --yes)        YES=1; shift ;;
    --pkg)        PKG="$2"; shift 2 ;;
    --venv)       VENV="$2"; shift 2 ;;
    --prefix)     PREFIX="$2"; shift 2 ;;
    --vina)       VINA="$2"; shift 2 ;;
    --adfr)       ADFR="$2"; shift 2 ;;
    --mgltools)   MGLTOOLS="$2"; shift 2 ;;
    --java)       JAVABIN="$2"; shift 2 ;;
    --python)     PYTHON_BIN="$2"; shift 2 ;;
    --no-gpu)     NO_GPU=1; shift ;;
    -h|--help)    usage; exit 0 ;;
    *) echo "unknown option: $1 (try --help)" >&2; exit 2 ;;
  esac
done

VENV="${VENV:-$HOME/scardock-venv}"
PREFIX="${PREFIX:-$HOME/scardock-tools}"
[ -n "${SCARDOCK_VINA_BIN:-}" ]  && VINA="${VINA:-$SCARDOCK_VINA_BIN}"
[ -n "${SCARDOCK_ADFR_BIN:-}" ]  && ADFR="${ADFR:-$SCARDOCK_ADFR_BIN}"
[ -n "${SCARDOCK_MGLTOOLS:-}" ] && MGLTOOLS="${MGLTOOLS:-$SCARDOCK_MGLTOOLS}"
[ -n "${SCARDOCK_PYTHON:-}" ]   && PYTHON_BIN="${PYTHON_BIN:-$SCARDOCK_PYTHON}"
# (path normalization happens right after the abs_path definition below —
#  see "r2: normalize EVERY user-supplied path" there)

# Package dir default: the directory containing this script, if it looks like the package.
if [ -z "$PKG" ]; then
  SELF_DIR="$(cd "$(dirname "$0")" && pwd)"
  if [ -f "$SELF_DIR/pyproject.toml" ] || [ -d "$SELF_DIR/src/scardock_gpu" ]; then PKG="$SELF_DIR"; fi
fi

OS="${SCARDOCK_TEST_OS:-$(uname -s)}"; ARCH="${SCARDOCK_TEST_ARCH:-$(uname -m)}"
# (SCARDOCK_TEST_OS/ARCH = test seam used by the release test matrix to
#  exercise the macOS branches on a Linux box; never set on a real install.)
FAILS=0; WARNS=0; DOWNS=0
log()  { printf '        %s\n' "$*"; }
ok()   { printf '[PASS] %s\n' "$*"; }
warn() { printf '[WARN] %s\n' "$*"; WARNS=$((WARNS+1)); }
fail() { printf '[FAIL] %s\n' "$1"; if [ "$#" -ge 2 ]; then log "       -> hint: $2"; fi; FAILS=$((FAILS+1)); return 1; }
skip() { printf '[SKIP] %s\n' "$*"; }

say_section() { printf '\n=== %s ===\n' "$*"; }

have()  { command -v "$1" >/dev/null 2>&1; }
is_root_or_sudo() { if [ "$(id -u)" = 0 ]; then return 0; fi; have sudo && sudo -n true 2>/dev/null; }

python_ver_ok() { # $1 = interpreter
  [ -x "$1" ] || return 1
  "$1" -c 'import sys; sys.exit(0 if sys.version_info >= (3,9) else 1)' 2>/dev/null
}

# ----------------------------------------------------------------------------
# Path normalization (r2, 2026-11-19 — Mac-test feedback: `--adfr ../ADFR`
# must behave exactly like the absolute form). Every path flag is normalized
# to an ABSOLUTE path at intake — before existence checks and before anything
# is recorded in scardock.env.
# Portable (macOS-safe: no `realpath`, no `readlink -f`):
#   * expands a leading ~
#   * a bare name is resolved through PATH when not found in the CWD
#   * existing components are resolved physically (cd + pwd -P, so symlinks
#     collapse); trailing components that do not exist yet (e.g. a venv dir
#     about to be created) are appended verbatim.
abs_path() {
  local p="${1:-}"
  [ -n "$p" ] || return 1
  p="${p/#\~/$HOME}"
  case "$p" in
    */*) : ;;
    *)
      if [ ! -e "$p" ]; then
        local hit; hit="$(command -v "$p" 2>/dev/null)" && p="$hit"
      fi
      ;;
  esac
  case "$p" in
    */*) : ;;
    *) [ -e "$p" ] || { echo "$p"; return 0; } ;;
  esac
  local IFS='/'
  local -a segs; read -r -a segs <<< "$p"
  local cur i n s
  case "$p" in
    /*) cur="/" ;;
    *)  cur="$(pwd -P)" || return 1 ;;
  esac
  n=${#segs[@]}
  for ((i=0; i<n; i++)); do
    s="${segs[i]}"
    [ -z "$s" ] && continue
    if [ -d "$cur/$s" ]; then
      cur="$(cd "${cur%/}/$s" 2>/dev/null && pwd -P)" || return 1
    else
      local rest j
      rest="${s}"
      for ((j=i+1; j<n; j++)); do
        [ -n "${segs[j]}" ] && rest="$rest/${segs[j]}"
      done
      if [ "$cur" = "/" ]; then echo "/$rest"; else echo "$cur/$rest"; fi
      return 0
    fi
  done
  echo "$cur"
}

# r2: normalize EVERY user-supplied path to an absolute path at intake, so a
# relative form (`--adfr ../ADFR`, `--vina ./bin/vina`, `--java ~/jdk/bin/java`)
# behaves identically to the absolute form — before existence checks and
# before scardock.env is written. norm_path keeps the original value if
# abs_path fails (never silently empties a flag).
norm_path() {
  local r
  r="$(abs_path "$1" 2>/dev/null)" && [ -n "$r" ] && printf '%s' "$r" || printf '%s' "$1"
}
[ -n "$VENV" ]       && VENV="$(norm_path "$VENV")"
[ -n "$PREFIX" ]     && PREFIX="$(norm_path "$PREFIX")"
[ -n "$PKG" ]        && PKG="$(norm_path "$PKG")"
[ -n "$VINA" ]       && VINA="$(norm_path "$VINA")"
[ -n "$ADFR" ]       && ADFR="$(norm_path "$ADFR")"
[ -n "$MGLTOOLS" ]   && MGLTOOLS="$(norm_path "$MGLTOOLS")"
[ -n "$JAVABIN" ]    && JAVABIN="$(norm_path "$JAVABIN")"
[ -n "$PYTHON_BIN" ] && PYTHON_BIN="$(norm_path "$PYTHON_BIN")"

# ============================================================================
# 1. Python interpreter
# ============================================================================
find_python() {
  if [ -n "$PYTHON_BIN" ]; then python_ver_ok "$PYTHON_BIN" && { echo "$PYTHON_BIN"; return 0; }; fi
  # venv of a previous install?
  if [ -x "$VENV/bin/python" ]; then python_ver_ok "$VENV/bin/python" && { echo "$VENV/bin/python"; return 0; }; fi
  local c
  for c in python3.12 python3.11 python3.10 python3.9 python3 python; do
    if P="$(command -v $c 2>/dev/null)"; then python_ver_ok "$P" && { echo "$P"; return 0; }; fi
    [ -x "/usr/bin/$c" ] && python_ver_ok "/usr/bin/$c" && { echo "/usr/bin/$c"; return 0; }
    [ -x "/opt/homebrew/bin/$c" ] && python_ver_ok "/opt/homebrew/bin/$c" && { echo "/opt/homebrew/bin/$c"; return 0; }
  done
  # conda base?
  if [ -n "${CONDA_PREFIX:-}" ] && python_ver_ok "$CONDA_PREFIX/bin/python"; then echo "$CONDA_PREFIX/bin/python"; return 0; fi
  return 1
}

# ============================================================================
# 2. Vina discovery (pre-installed first, then common spots, then $PREFIX)
# ============================================================================
vina_usable() { # $1 = binary -> rc 0 iff it is a WORKING vina (engine present).
  # Gates on the `--version` banner: the 1.1.2 binary prints
  # "AutoDock Vina 1.1.2 (May 11, 2011)" (rc 0), 1.2.x prints
  # "AutoDock Vina v1.2.x", and the SCARdock bridge prints that same
  # "AutoDock Vina v1.2.x" line ONLY when the official engine package is
  # importable (without it the bridge exits 3 with an install hint — so a
  # fresh venv whose `vina` command exists but lacks the engine is rejected,
  # and install.sh goes on to `pip install vina`).
  local v="${1:-}" out
  [ -n "$v" ] && [ -x "$v" ] || return 1
  out="$("$v" --version 2>&1 | head -1 | tr -d '\r')"
  case "$out" in
    *AutoDock\ Vina*) return 0 ;;
    *1.1.2*|*1.2.*)   return 0 ;;
  esac
  return 1
}

vina_liberror() { # $1 = captured output of a vina invocation.
  # rc 0 if the output shows a shared-LIBRARY load failure — the macOS
  # Boost case (user-reported 2026-11-19): the pip vina 1.2.7 wheel loads
  # boost at runtime; macOS has no system boost, so a fresh Mac venv can
  # have the package installed yet the engine un-loadable:
  #   dyld: Library not loaded: @rpath/libboost_filesystem.dylib
  #   (… ImportError: dlopen(..., 2): image not found)
  case "$1" in
    *"Library not loaded"*|*"image not found"*|*"dyld:"*|*"dylib"*|*"boost"*|*"Boost"*|*"cannot open shared object"*|*"error while loading shared libraries"*)
      return 0 ;;
  esac
  return 1
}

find_vina() {
  local c
  for c in "$VINA" "${SCARDOCK_VINA_BIN:-}" "$VENV/bin/vina" "$PREFIX/engines/vina" "$PREFIX/bin/vina" \
           "$HOME/vina112/vina" /usr/local/bin/vina /usr/bin/vina; do
    if [ -n "$c" ] && vina_usable "$c"; then echo "$c"; return 0; fi
  done
  c="$(command -v vina 2>/dev/null || true)"
  if [ -n "$c" ] && vina_usable "$c"; then echo "$c"; return 0; fi
  return 1
}

find_vina_raw() { # first EXECUTABLE vina candidate, usability NOT checked
  local c
  for c in "$VINA" "${SCARDOCK_VINA_BIN:-}" "$VENV/bin/vina" "$PREFIX/engines/vina" "$PREFIX/bin/vina" \
           "$HOME/vina112/vina" /usr/local/bin/vina /usr/bin/vina; do
    if [ -n "$c" ] && [ -x "$c" ]; then echo "$c"; return 0; fi
  done
  command -v vina 2>/dev/null || return 1
}

vina_ver() { # $1 = binary -> version string. Never gates on exit code
  # (vina -h / no-input runs exit non-zero; 1.1.2 has no --version banner at
  # all) — capture whatever the binary prints.
  local v="${1:-}" line
  [ -n "$v" ] && [ -x "$v" ] || return 1
  line="$("$v" --version 2>&1 | head -1 | tr -d '\r')"
  if [ -z "$line" ]; then
    line="$("$v" -h 2>&1 | head -1 | tr -d '\r')"
  fi
  [ -n "$line" ] && echo "$line" || echo "vina binary (no version banner)"
}

# Source label for a found vina binary (reported by --check and the summary).
vina_source_of() { # $1 = binary path
  local v="${1:-}"
  if [ -n "$VINA" ] || [ -n "${SCARDOCK_VINA_BIN:-}" ]; then
    echo "user-provided (--vina / SCARDOCK_VINA_BIN)"
    return 0
  fi
  if [ -n "$VENV" ] && [ "$v" = "$VENV/bin/vina" ]; then
    echo "pip (scardock venv)"
    return 0
  fi
  local rel="${v#"$PREFIX"/}"
  if [ "$rel" != "$v" ]; then
    echo "prebuilt (installed by install.sh under $PREFIX)"
    return 0
  fi
  echo "found on this box (PATH / common spots)"
}

vina_ok() {
  local v; v="$(find_vina)" || return 1
  local ver src note
  ver="$(vina_ver "$v" 2>/dev/null || true)"
  src="$(vina_source_of "$v")"
  case "$ver" in
    *1.1.2*) note="1.1.2 scale (frozen v0.4.3 benchmark scale)" ;;
    *1.2.*)  note="1.2.x scale (SCARdock 2.0.x engine; AdoMetDC verified 10/11)" ;;
    *)       note="version string not recognized" ;;
  esac
  ok "vina: ${ver} | ${v} (source: ${src}; ${note})"
  return 0
}

# ============================================================================
# 3. Receptor-prep discovery
# ============================================================================
find_adfr() {
  local c
  for c in "$ADFR" "${SCARDOCK_ADFR_BIN:-}" "$PREFIX/engines/adfr/prepare_receptor" \
           /data/programs/ADFRsuite-1.0/bin/prepare_receptor \
           /usr/local/ADFRsuite-1.0/bin/prepare_receptor /usr/local/bin/prepare_receptor; do
    if [ -n "$c" ] && [ -x "$c" ]; then echo "$c"; return 0; fi
  done
  command -v prepare_receptor >/dev/null 2>&1 && command -v prepare_receptor
  return 1
}
find_mgl() {
  local c
  for c in "$MGLTOOLS" "${SCARDOCK_MGLTOOLS:-}" "$PREFIX/engines/mgltools/prepare_receptor4.py" \
           /usr/bin/prepare_receptor4.py /usr/local/bin/prepare_receptor4.py; do
    if [ -n "$c" ] && [ -e "$c" ]; then echo "$c"; return 0; fi
  done
  return 1
}

# ============================================================================
# 4. Java (P2Rank 2.5.1 needs Java 17–21)
#    P2Rank 2.5.1 ships Groovy 4.0.28, which breaks on JDK >= 25
#    (semantic-analysis: "Unsupported class file major version 7x").
#    So we pin 17–21 and provision a MANAGED JRE under $PREFIX/jre —
#    SCARdock's own copy — so user system/conda/brew Java versions can
#    never conflict with the sites stage (uninstall.sh removes it again).
# ============================================================================
find_java() {
  local c
  for c in "$JAVABIN" /usr/lib/jvm/java-17-openjdk*/bin/java /usr/bin/java /opt/homebrew/opt/openjdk@17/bin/java; do
    if [ -n "$c" ] && [ -x "$c" ]; then
      V="$("$c" -version 2>&1 | head -1)" || continue
      case "$V" in *'"17'*) echo "$c"; return 0;; *'"17.'*) echo "$c"; return 0;; esac
      # 18+ also fine
      "$c" -version 2>&1 | head -1 | grep -Eq '"(1[89]|[2-9][0-9])' && { echo "$c"; return 0; }
    fi
  done
  return 1
}

java_major() {  # $1 = java binary -> echoes major version (8, 17, 21, 25, ...)
  local v
  v="$("$1" -version 2>&1 | head -1 | awk -F'\"' '{print $2}' | awk -F. '{if ($1=="1") print $2; else print $1}')"
  case "${v:-}" in ""|*[!0-9]*) return 1 ;; esac
  echo "$v"
}
java_range_ok() {  # P2Rank-safe window: 17–21
  local m; m="$(java_major "$1")" || return 1
  [ "$m" -ge 17 ] && [ "$m" -le 21 ]
}
MANAGED_JRE="$PREFIX/jre"

download_managed_jre() {  # Temurin JDK 17 (LTS) from Adoptium -> $MANAGED_JRE
  local o a url dir tgz top ok_dl=0
  case "$OS" in Linux) o=linux ;; Darwin) o=mac ;; *) log "unsupported OS for managed JRE"; return 1 ;; esac
  case "$ARCH" in x86_64|amd64) a=x64 ;; aarch64|arm64) a=aarch64 ;; *) log "unsupported arch for managed JRE"; return 1 ;; esac
  url="https://api.adoptium.net/v3/binary/latest/17/ga/$o/$a/jdk/hotspot/normal/eclipse"
  log "managed JRE: downloading Temurin 17 (a few minutes; connect-timeout 20 s, hard cap 30 min, progress below)"
  log "managed JRE: $url"
  rm -rf "$MANAGED_JRE" "$MANAGED_JRE.tmp"
  dir="$MANAGED_JRE.tmp"; mkdir -p "$dir"
  tgz="$dir/tarball.tgz"
  if command -v curl >/dev/null 2>&1;  then curl -fL -# --retry 2 --connect-timeout 20 --max-time 1800 -o "$tgz" "$url" && ok_dl=1
  elif command -v wget >/dev/null 2>&1; then wget --timeout=20 --tries=2 -O "$tgz" "$url" && ok_dl=1; fi
  [ "$ok_dl" -eq 1 ] || { warn "managed JRE download failed" "check network; or install JDK 17/21 yourself (apt openjdk-17-jre-headless | brew temurin@17) and pass --java <dir-with-bin/java>"; return 1; }
  ( cd "$dir" && tar xzf tarball.tgz ) || { warn "managed JRE tarball failed to extract"; return 1; }
  top="$(ls "$dir" | grep -v '^tarball.tgz$' | head -1)"
  if [ -n "${top:-}" ] && [ -d "$dir/$top" ] && [ -x "$dir/$top/bin/java" ]; then
    mv "$dir/$top" "$MANAGED_JRE"; rm -rf "$dir"
  else
    warn "managed JRE layout unexpected under $dir" "expected <jdk-17...>/bin/java"; return 1
  fi
  return 0
}

ensure_jre() {  # $1 = 1(check-only, no downloads) | 0(install). Sets SCARDOCK_JRE on success; rc 0/1.
  local mode="${1:-0}" c jb
  SCARDOCK_JRE=""
  # 1) user-provided --java — ONLY if it is in the 17–21 window
  if [ -n "${JAVABIN:-}" ]; then
    jb="$JAVABIN"
    [ -x "$jb" ] || { [ -d "$jb" ] && jb="$jb/bin/java"; }
    if [ -x "$jb" ]; then
      if java_range_ok "$jb"; then SCARDOCK_JRE="$(cd "$(dirname "$jb")/.." && pwd)"; return 0; fi
      warn "--java gives JDK $(java_major "$jb" 2>/dev/null || echo '?')" \
           "P2Rank 2.5.1 needs Java 17–21 (JDK >= 25 breaks its Groovy build) — SCARdock will use a safe Java 17–21 (its own managed JRE if none is on this box)"
    else
      warn "--java path not usable: $JAVABIN" "SCARdock will use a safe Java 17–21 (its own managed JRE if none is on this box)"
    fi
  fi
  # 2) a 17–21 Java already on the box (env JAVA_HOME first, then common spots/PATH)
  if [ -n "${JAVA_HOME:-}" ] && [ -x "$JAVA_HOME/bin/java" ] && java_range_ok "$JAVA_HOME/bin/java"; then
    SCARDOCK_JRE="$JAVA_HOME"; return 0
  fi
  local conda_base=""
  [ -n "${CONDA_PREFIX:-}" ] && conda_base="${CONDA_PREFIX%/envs/*}"
  [ -z "$conda_base" ] && command -v conda >/dev/null 2>&1 && conda_base="$(conda info --base 2>/dev/null || true)"
  for c in "$(command -v java 2>/dev/null || true)" \
           /usr/lib/jvm/java-17-openjdk*/bin/java /usr/lib/jvm/java-21-openjdk*/bin/java \
           "$HOME/.sdkman/candidates/java/current/bin/java" \
           /opt/homebrew/opt/openjdk@17/bin/java /opt/homebrew/opt/openjdk@21/bin/java \
           /opt/homebrew/opt/temurin@17/libexec/openjdk.jdk/Contents/Home/bin/java \
           /opt/homebrew/opt/temurin@21/libexec/openjdk.jdk/Contents/Home/bin/java \
           /usr/local/opt/openjdk@17/bin/java /usr/local/opt/openjdk@21/bin/java \
           "$HOME/miniforge3/bin/java" "$HOME/miniforge3/envs/base/bin/java" /opt/conda/bin/java \
           "${conda_base:-}/bin/java"; do
    [ -n "$c" ] && [ -x "$c" ] || continue
    if java_range_ok "$c"; then SCARDOCK_JRE="$(cd "$(dirname "$c")/.." && pwd)"; return 0; fi
  done
  # 3) provision the managed JRE (install mode only)
  if [ "$mode" -eq 1 ]; then
    warn "no Java 17–21 present" "P2Rank (sites stage) will stop until a JDK 17 or 21 is available — apt openjdk-17-jre-headless | brew temurin@17 | conda-forge openjdk=17 — or re-run install.sh (it fetches a managed JRE for you)"
    return 1
  fi
  log "no Java 17–21 found — provisioning managed JRE 17 under $MANAGED_JRE …"
  if download_managed_jre; then
    SCARDOCK_JRE="$MANAGED_JRE"
    ok "managed JRE 17 provisioned at $SCARDOCK_JRE ($("$SCARDOCK_JRE/bin/java" -version 2>&1 | head -1 | tr -d '\r')) — removed by uninstall.sh"
    return 0
  fi
  warn "no Java 17–21 and managed JRE download failed" \
       "install JDK 17 or 21 yourself: apt 'openjdk-17-jre-headless' | brew 'temurin@17' | conda 'conda install -c conda-forge openjdk=17' — then pass --java <dir containing bin/java>. Until then only the sites (P2Rank) stage is blocked; scarify can still carry an explicit box."
  return 1
}

# ============================================================================
# pip stack check
# ============================================================================
PYTHON=""
if P="$(find_python)"; then
  PYTHON="$P"
  ok "python $("$P" -c 'import sys;print(f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}")') at $PYTHON"
else
  fail "no suitable Python (>=3.9) found" "install python3 via apt/brew/conda, or pass --python PATH"
fi

check_pip() { # $1 name  [$2 import  (default=$1)]  [$3 min-version check via pkg]
  local name="$1"; local imp="${2:-$1}"
  "$PYTHON" -c "import $imp" 2>/dev/null && ok "$name (import $imp)" || warn "$name missing (pip: $3)"
}
PKG_OK=()

check_core_pip() {
  [ -n "$PYTHON" ] || return 0
  local p
  for p in rdkit meeko pandas numpy; do
    if "$PYTHON" -c "import $p" 2>/dev/null; then
      ok "$p $( "$PYTHON" -c "import importlib.metadata as m;print(m.version({'rdkit':'rdkit','meeko':'meeko','pandas':'pandas','numpy':'numpy'}['$p']))" 2>/dev/null || echo '?')"
    else
      warn "$p missing"
    fi
  done
}
scardock_cli() {
  if [ -x "$VENV/bin/scardock" ]; then echo "$VENV/bin/scardock"; return 0; fi
  if [ -n "$PKG" ] && [ -x "$PKG/bin/scardock" ]; then echo "$PKG/bin/scardock"; return 0; fi
  command -v scardock 2>/dev/null && return 0
  return 1
}

# ============================================================================
# INSTALLERS
# ============================================================================
install_python_stack() {
  say_section "installing Python stack into venv: $VENV"
  "$PYTHON" -m venv "$VENV" 2>/dev/null || { fail "cannot create venv ($PYTHON -m venv failed)" "check python-venv package (apt: python3-venv) / Xcode CLT on macOS"; return 1; }
  local PIP="$VENV/bin/pip"
  "$VENV/bin/python" -m pip install --upgrade pip wheel >/dev/null
  say_section "pip: RDKit, meeko, scipy, gemmi, pandas, numpy (core)"
  # pandas capped <3: pocketvina (GPU engine) pins pandas<3 — keep the core
  # stack on a version both accept (otherwise pip downgrades pandas mid-install).
  # scipy: hard requirement of meeko 0.8.0 that meeko does NOT declare
  # ("import meeko" -> ModuleNotFoundError: scipy on a clean venv).
  "$PIP" install rdkit "pandas>=1.5,<3" numpy scipy meeko gemmi || { fail "pip install of core deps failed" "see pip output above; check network / wheels for this platform"; return 1; }
  say_section "pip: SCARdock package $( [ -n "$PKG" ] && echo "($PKG)" || echo 'NO --pkg given: installing from PyPI if published, else skipped' )"
  if [ -n "$PKG" ]; then
    "$PIP" install "$PKG" || "$PIP" install -e "$PKG" || fail "scardock install failed"
  else
    warn "no local package dir found for --pkg; if scardock is not on PyPI, copy the package directory and re-run: ./install.sh --pkg <package-dir>"
  fi
  if [ "$NO_GPU" -eq 0 ]; then
    say_section "pip: PocketVina 0.3.x (+ CPU torch by default; for GPU use a CUDA torch build — see INSTALL.md)"
    "$PIP" install "pocketvina>=0.3.0" || warn "pocketvina install failed (needed for the sites/P2Rank stage and SCARdock-gpu)"
  else
    skip "PocketVina (use without --no-gpu to install the sites/P2Rank + GPU path)"
  fi
}

mac_boost_available() { # rc 0 if a Boost usable by the pip vina 1.2.x engine
  # is available on this macOS box (user-tested 2026-11-19, macOS 27 — no
  # prebuilt boost there, so conda-forge boost-cpp is the primary route).
  # Detection order (most robust first):
  #   1) Homebrew boost: `brew --prefix boost` + its libboost dylibs
  #   2) conda envs: $CONDA_PREFIX and the common env roots (miniforge3 /
  #      anaconda3 / miniconda3 / /opt/conda) — lib/libboost_filesystem*.dylib
  #      (this is what the user-tested `conda install -c conda-forge boost-cpp`
  #      remedy produces, so a re-run of install.sh detects it and switches
  #      to Vina 1.2)
  #   3) standard macOS locations: /opt/homebrew/lib, /usr/local/lib, /usr/lib
  #   4) a pip vina that already loads in the scardock venv (strongest proof)
  local bp d e
  if command -v brew >/dev/null 2>&1; then
    bp="$(brew --prefix boost 2>/dev/null | tail -1 | tr -d '\r')"
    if [ -n "${bp:-}" ] && [ -d "${bp:-/nonexistent}" ]; then
      if ls "$bp"/lib/libboost_filesystem.dylib* >/dev/null 2>&1; then return 0; fi
    fi
  fi
  for e in "${CONDA_PREFIX:-}" \
           "$HOME/miniforge3" "$HOME/anaconda3" "$HOME/miniconda3" /opt/conda; do
    [ -n "$e" ] || continue
    [ -d "$e" ] || continue
    if ls "$e"/lib/libboost_filesystem.dylib* >/dev/null 2>&1; then return 0; fi
    if ls "$e"/envs/*/lib/libboost_filesystem.dylib* >/dev/null 2>&1; then return 0; fi
  done
  for d in /opt/homebrew/lib /usr/local/lib /usr/lib; do
    if ls "$d"/libboost_filesystem.dylib* >/dev/null 2>&1; then return 0; fi
  done
  if [ -n "$VENV" ] && [ -x "$VENV/bin/vina" ] && vina_usable "$VENV/bin/vina"; then
    return 0
  fi
  return 1
}

print_boost_remedy() { # macOS, Boost absent: exact remedy block (user spec
  # 2026-11-19 — the conda recipe goes FIRST, verbatim; brew is only the
  # secondary alternative).
  say_section "Boost is required for Vina 1.2 on macOS — how to upgrade"
  log "The pip vina 1.2.7 engine needs Boost, and none was found on this Mac."
  log "Recommended remedy (conda — verified on macOS 27, where prebuilt boost is absent):"
  log "    conda create -n vina python=3.11"
  log "    conda activate vina"
  log "    conda install -c conda-forge numpy boost-cpp swig"
  log "    pip install vina"
  log "then re-run install.sh — it will detect Boost and use Vina 1.2."
  log "Alternative (secondary): brew install boost — then re-run install.sh."
}

vina_bridge_src() { # locate the SCARdock `vina` CLI bridge source.
  # Canonical: the package module src/scardock_gpu/vina_cli.py (also declared
  # as the `vina` console entry point in pyproject). Legacy top-level
  # vina_cli.py is accepted for older checkouts.
  if [ -n "$PKG" ] && [ -f "$PKG/src/scardock_gpu/vina_cli.py" ]; then
    printf '%s' "$PKG/src/scardock_gpu/vina_cli.py"; return 0
  fi
  if [ -n "$PKG" ] && [ -f "$PKG/vina_cli.py" ]; then
    printf '%s' "$PKG/vina_cli.py"; return 0
  fi
  local S
  S="$(cd "$(dirname "$0")" 2>/dev/null && pwd)"
  if [ -n "$S" ] && [ -f "$S/src/scardock_gpu/vina_cli.py" ]; then
    printf '%s' "$S/src/scardock_gpu/vina_cli.py"; return 0
  fi
  if [ -n "$S" ] && [ -f "$S/vina_cli.py" ]; then printf '%s' "$S/vina_cli.py"; return 0; fi
  return 1
}

install_vina_pip() { # $1 = venv dir (must have bin/pip). rc 0 on success.
  # Official AutoDock Vina 1.2.x (PyPI package 'vina', 1.2.7): the complete
  # Vina engine compiled as a Python extension (bundled Boost on Linux; on
  # macOS the engine links the system Boost — that is the Boost requirement).
  # The package ships NO CLI executable, so install.sh also installs the
  # SCARdock `vina` CLI bridge at <venv>/bin/vina — the exact CLI surface the
  # SCARdock dock stage drives (--receptor/--ligand/--center/--size/
  # --exhaustiveness/--num_modes/--seed/--out/...), speaking the Vina 1.2
  # vocabulary and writing standard multi-model PDBQT.
  local VD="$1"
  local PIP="$VD/bin/pip"
  [ -x "$PIP" ] || return 1
  log "pip: official AutoDock Vina 1.2.x engine package ('vina') into $VD"
  "$PIP" install "vina>=1.2" || { VINA_PIP_FAIL_REASON="pip could not install the vina package (network / no wheel for this platform)"; return 1; }
  local B; B="$(vina_bridge_src || true)"
  if [ -z "$B" ]; then
    VINA_PIP_FAIL_REASON="the SCARdock vina CLI bridge (src/scardock_gpu/vina_cli.py) was not found in the package dir"
    warn "$VINA_PIP_FAIL_REASON" "use a tarball/checkout that ships the bridge module (src/scardock_gpu/vina_cli.py), or pass --vina with a standalone vina binary"
    return 1
  fi
  mkdir -p "$VD/lib/scardock"
  cp -f "$B" "$VD/lib/scardock/vina_cli.py" || { VINA_PIP_FAIL_REASON="could not copy the vina CLI bridge into the venv"; return 1; }
  cat > "$VD/bin/vina" <<'LAUNCHER'
#!/bin/sh
# SCARdock `vina` CLI — AutoDock Vina 1.2.x engine (official 'vina' PyPI
# package) + SCARdock CLI bridge. Installed by SCARdock install.sh (r3).
D=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
exec "$D/bin/python" "$D/lib/scardock/vina_cli.py" "$@"
LAUNCHER
  chmod +x "$VD/bin/vina" 2>/dev/null || true
  local probe first
  probe="$("$VD/bin/vina" --version 2>&1 || true)"
  first="$(printf '%s\n' "$probe" | head -1 | tr -d '\r')"
  case "$first" in
    "AutoDock Vina v1.2"*)
      ok "vina ${first} (source: pip — official 1.2.x engine in the scardock venv + SCARdock CLI bridge ${VD}/bin/vina)"
      VINA_SOURCE="pip 1.2.x engine + SCARdock CLI bridge (scardock venv)"
      return 0 ;;
  esac
  if vina_liberror "$probe"; then
    VINA_PIP_FAIL_REASON="pip vina 1.2.7 cannot load its shared libraries (Boost/dylib)"
    warn "pip vina installed but the engine does not load: $(printf '%s' "$probe" | tr '\n' ' ' | head -c 140)…" \
         "on macOS this is the Boost runtime dependency — see the remedy below; the prebuilt fallback keeps a working engine in the meantime"
  else
    VINA_PIP_FAIL_REASON="pip vina installed but the CLI/engine does not run"
    warn "pip vina installed but the engine does not run: $(printf '%s' "$probe" | tr '\n' ' ' | head -c 140)…" \
         "diagnose: $VD/bin/python -c 'from vina import Vina' — then re-run: $PIP install --force-reinstall 'vina>=1.2'"
  fi
  return 1
}

install_vina_prebuilt127() { # official AutoDock Vina v1.2.7 prebuilt binary
  # (forlilab/ccsb-scripps GitHub release — the latest stable per
  # vina.scripps.edu) — fallback #1: a genuine 1.2 engine, standalone.
  say_section "AutoDock Vina v1.2.7 prebuilt binary (FALLBACK engine — official latest stable)"
  local url=""
  case "$OS-$ARCH" in
    Linux-x86_64)        url="https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_linux_x86_64" ;;
    Linux-aarch64|Linux-arm64) url="https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_linux_aarch64" ;;
    Darwin-arm64)        url="https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_mac_aarch64" ;;
    Darwin-x86_64)       url="https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_mac_x86_64" ;;
    *) log "no official Vina 1.2.7 prebuilt for this platform"; return 1 ;;
  esac
  local dir tmp
  dir="$PREFIX/engines/vina127_src"
  tmp="$dir/vina127.tgz"
  mkdir -p "$dir"
  local DL_OK=0
  if command -v curl >/dev/null 2>&1 && curl -fL --retry 2 --max-time 300 -o "$tmp" "$url"; then DL_OK=1; fi
  if [ "$DL_OK" = "0" ] && command -v wget >/dev/null 2>&1 && wget -q -T 300 -O "$tmp" "$url"; then DL_OK=1; fi
  if [ "$DL_OK" = "0" ]; then
    warn "Vina v1.2.7 prebuilt download failed (network / blocked host)" "trying the 1.1.2 prebuilt next (last resort)"
    return 1
  fi
  ( cd "$dir" && tar xzf vina127.tgz ) 2>/dev/null || ( cd "$dir" && tar xf vina127.tgz ) 2>/dev/null
  local bin
  bin="$(find "$dir" -type f -name "vina*" \( -perm -u+x \) 2>/dev/null | grep -v "vina127.tgz" | head -1)"
  if [ -z "$bin" ] && file "$tmp" 2>/dev/null | grep -q "executable"; then bin="$tmp"; fi
  if [ -z "$bin" ]; then
    warn "v1.2.7 archive extracted but binary not found" "trying the 1.1.2 prebuilt next (last resort)"
    return 1
  fi
  mkdir -p "$PREFIX/bin" "$PREFIX/engines"
  mv "$bin" "$PREFIX/engines/vina"; ln -sf "$PREFIX/engines/vina" "$PREFIX/bin/vina"
  local v; v="$("$PREFIX/engines/vina" --version 2>&1 | head -1 | tr -d '\r')"
  ok "vina installed to $PREFIX/engines/vina (prebuilt ${v:-v1.2.7})"
  VINA_SOURCE="prebuilt 1.2.x (install.sh, official v1.2.7 binary)"
  return 0
}

install_vina_prebuilt112() { # official AutoDock Vina 1.1.2 prebuilt — last resort
  say_section "AutoDock Vina 1.1.2 prebuilt binary (LAST-RESORT fallback engine)"
  local url=""
  case "$OS-$ARCH" in
    Linux-x86_64)        url="https://vina.scripps.edu/wp-content/uploads/sites/55/2020/12/autodock_vina_1_1_2_linux_x86.tgz" ;;
    Linux-aarch64|Linux-arm64) log "no official Vina 1.1.2 arm64 Linux build — pass --vina with your own binary (or fix 'pip install vina')"; return 1 ;;
    Darwin-x86_64|Darwin-arm64) url="https://vina.scripps.edu/wp-content/uploads/sites/55/2020/12/autodock_vina_1_1_2_mac_64bit.tar.gz" ;;
    *) return 1 ;;
  esac
  [ "$OS" = "Darwin" ] && log "Note: Apple Silicon — the x86_64 binary needs Rosetta 2 (brew install --cask rosetta), or pass --vina with your own build."
  local dir tmp
  dir="$PREFIX/engines/vina112_src"
  tmp="$dir/vina112.tgz"
  mkdir -p "$dir"
  local DL_OK=0
  if command -v curl >/dev/null 2>&1 && curl -fL --retry 2 --max-time 300 -o "$tmp" "$url"; then DL_OK=1; fi
  if [ "$DL_OK" = "0" ] && command -v wget >/dev/null 2>&1 && wget -q -T 300 -O "$tmp" "$url"; then DL_OK=1; fi
  [ "$DL_OK" = "1" ] || { fail "vina 1.1.2 download failed" "download from https://vina.scripps.edu/downloads/ (autodock_vina_1_1_2_linux_x86.tgz / _mac_64bit.tar.gz) and pass --vina <dir>/bin/vina"; return 1; }
  ( cd "$dir" && tar xzf vina112.tgz ) 2>/dev/null || ( cd "$dir" && tar xf vina112.tgz ) 2>/dev/null
  local bin
  bin="$(find "$dir" -type f -name vina \( -perm -u+x \) 2>/dev/null | head -1)"
  if [ -z "$bin" ]; then fail "vina 1.1.2 archive extracted but binary not found" "inspect $dir and pass --vina"; return 1; fi
  mkdir -p "$PREFIX/bin" "$PREFIX/engines"
  mv "$bin" "$PREFIX/engines/vina"; ln -sf "$PREFIX/engines/vina" "$PREFIX/bin/vina"
  ok "vina installed to $PREFIX/engines/vina (prebuilt 1.1.2; $("$PREFIX/engines/vina" -h 2>&1 | head -1 | cut -c1-40)…)"
  VINA_SOURCE="prebuilt 1.1.2 (install.sh)"
  return 0
}

install_vina_prebuilt() { # fallback chain: official v1.2.7 binary, then 1.1.2
  install_vina_prebuilt127 && return 0
  install_vina_prebuilt112 && return 0
  fail "no Vina engine installed" "pass --vina /path/to/vina (a 1.1.2 or 1.2.x binary), or fix 'pip install vina' (PyPI access / Boost on macOS) and re-run"
  return 1
}

install_vina() {
  # r3 resolution (2026-11-19, user directives):
  #   (a) user --vina / SCARDOCK_VINA_BIN           -> always honored first
  #   macOS, Boost PRESENT  -> pip install vina (1.2.x) into the venv
  #   macOS, Boost ABSENT   -> prebuilt 1.1.2 FIRST (working engine now) +
  #                            the conda/brew Boost remedy + re-run note
  #   Linux/WSL2            -> pip install vina (1.2.x) default;
  #                            prebuilt 1.1.2 = last-resort fallback
  local V
  # (a) user-provided
  if [ -n "$VINA" ] || [ -n "${SCARDOCK_VINA_BIN:-}" ]; then
    V="$(find_vina)" && { VINA_SOURCE="$(vina_source_of "$V")"; vina_ok; return 0; }
    warn "user vina (--vina/SCARDOCK_VINA_BIN) is not usable" "continuing with the default engine flow (see below)"
  fi

  if [ "$OS" = "Darwin" ]; then
    if mac_boost_available; then
      # Boost present -> Vina 1.2 via pip (the default per user directive)
      if [ -n "$VENV" ] && [ -x "$VENV/bin/pip" ]; then
        say_section "installing AutoDock Vina 1.2.x via pip (default; Boost detected)"
        if install_vina_pip "$VENV"; then return 0; fi
        warn "pip vina 1.2.x failed: ${VINA_PIP_FAIL_REASON:-unknown}" "FALLBACK: the prebuilt 1.1.2 binary keeps the install working"
      else
        warn "no scardock venv available yet for the pip vina engine" "FALLBACK: the prebuilt 1.1.2 binary keeps the install working"
      fi
      # a previous fallback prebuilt still on this box? keep it
      if [ -x "$PREFIX/engines/vina" ] && vina_usable "$PREFIX/engines/vina"; then
        VINA_SOURCE="$(vina_source_of "$PREFIX/engines/vina")"
        ok "vina $(vina_ver "$PREFIX/engines/vina") (source: $VINA_SOURCE — already installed)"
        return 0
      fi
      install_vina_prebuilt && return 0
      fail "no Vina engine installed" "fix the pip/Boost situation (see note above) or pass --vina /path/to/vina"
      return 1
    fi
    # Boost ABSENT on macOS -> 1.1.2 FIRST (user spec 2026-11-19), remedy
    # block after (conda recipe first, brew as the secondary alternative)
    warn "Boost not found on this Mac — the pip vina 1.2.7 engine requires Boost" \
         "installing the prebuilt Vina 1.1.2 NOW so the install completes with a working engine; the Vina 1.2 upgrade remedy is printed afterwards"
    if install_vina_prebuilt112; then
      print_boost_remedy
      return 0
    fi
    print_boost_remedy
    fail "no Vina engine installed" "pass --vina /path/to/vina (a 1.1.2 or 1.2.x binary), or install Boost (remedy above) and re-run"
    return 1
  fi

  # Linux / WSL2
  V="$(find_vina)" && { VINA_SOURCE="$(vina_source_of "$V")"; vina_ok; return 0; }
  if [ -n "$VENV" ] && [ -x "$VENV/bin/pip" ]; then
    say_section "installing AutoDock Vina 1.2.x via pip (default)"
    if install_vina_pip "$VENV"; then return 0; fi
    warn "pip vina 1.2.x failed: ${VINA_PIP_FAIL_REASON:-unknown}" "FALLBACK (last resort): the official 1.1.2 prebuilt download"
  else
    warn "no scardock venv available yet for the pip vina engine" "FALLBACK (last resort): the official 1.1.2 prebuilt download"
  fi
  install_vina_prebuilt && return 0
  fail "no Vina engine installed" "pass --vina /path/to/vina (a 1.1.2 or 1.2.x binary), or fix 'pip install vina' (PyPI access / wheel for this platform) and re-run"
  return 1
}

install_receptor_prep() {
  say_section "receptor-preparation tool (ADFRsuite or MGLTools)"
  local A M
  A="$(find_adfr)" && { ok "receptor prep: ADFR prepare_receptor at $A"; return 0; }
  M="$(find_mgl)"  && { ok "receptor prep: MGLTools prepare_receptor4.py at $M (fallback path; SCARdock uses ADFR by default — set SCARDOCK_MGLTOOLS)"; return 0; }
  if have conda; then
    say_section "trying conda-forge mgltools (free fallback)"
    conda install -y -c conda-forge mgltools >/dev/null 2>&1 && \
      { M="$(find_mgl)"; ok "mgltools installed via conda (${M:-found})"; [ -z "$M" ] && M="$CONDA_PREFIX/bin/prepare_receptor4.py" && ok "mgltools at $M"; return 0; }
  fi
  warn "no receptor-prep tool found" \
       "install ADFRsuite-1.0 (https://sannerlab.github.io/software/adfr/download.html — macOS/Linux build; the binary is bin/prepare_receptor) and pass --adfr /path/to/bin/prepare_receptor, OR install MGLTools (conda install -c conda-forge mgltools) and pass --mgltools /path/to/prepare_receptor4.py. Alternatively prepare receptor.pdbqt out-of-band and use: scardock dock --receptor-pdbqt YOUR.pdbqt"
   return 0
}

# ============================================================================
# ENV FILE
# ============================================================================
write_env_file() {
  local F="$PREFIX/scardock.env"
  mkdir -p "$PREFIX"
  {
    echo "# SCARdock environment — generated by install.sh on $(date -u +%FT%TZ)"
    echo "# Usage:  source $F"
    echo "SCARDOCK_VENV=\"$VENV\";"
    echo '[ -f "$SCARDOCK_VENV/bin/activate" ] && . "$SCARDOCK_VENV/bin/activate" >/dev/null 2>&1'
    V="$(find_vina 2>/dev/null)";  [ -n "${V:-}" ] && { echo "export SCARDOCK_VINA_BIN=\"$V\";"; echo "export VINA_BIN=\"$V\";"; echo "export SCARDOCK_VINA_SOURCE=\"${VINA_SOURCE:-unknown}\";"; }
    A="$(find_adfr 2>/dev/null)";  [ -n "${A:-}" ] && echo "export SCARDOCK_ADFR_BIN=\"$A\";"
    M="$(find_mgl 2>/dev/null)";   [ -n "${M:-}" ] && echo "export SCARDOCK_MGLTOOLS=\"$M\";"
    # Java for P2Rank: SCARdock-managed JRE (17–21) first — this is what makes
    # the sites stage immune to whatever Java the user's box/conda/brew runs.
    if [ -n "${SCARDOCK_JRE:-}" ] && [ -x "$SCARDOCK_JRE/bin/java" ]; then
      echo "export JAVA_HOME=\"$SCARDOCK_JRE\";"
      echo "export PATH=\"$SCARDOCK_JRE/bin:\$PATH\";"
    else
      J="$(find_java 2>/dev/null)"; if [ -n "${J:-}" ] && java_range_ok "$J"; then
        JH="$(cd "$(dirname "$J")/.." 2>/dev/null && pwd)"; [ -n "${JH:-}" ] && echo "export JAVA_HOME=\"$JH\";"
        echo "export PATH=\"$(dirname "$J"):\$PATH\";"
      fi
    fi
    echo "export PATH=\"$PREFIX/bin:\$PATH\";"
  } > "$F"
  ok "env file written: $F   (run: source $F)"
}

# ============================================================================
# MAIN
# ============================================================================
printf 'SCARdock installer — platform: %s/%s, profile: %s\n' "$OS" "$ARCH" "$( [ "$CHECK_ONLY" -eq 1 ] && echo CHECK-ONLY || echo INSTALL )"

say_section "1/5 Python + core pip stack (RDKit, meeko, pandas, numpy)"
if [ "$CHECK_ONLY" -eq 1 ]; then
  [ -n "$PYTHON" ] && check_core_pip || true
else
  [ -n "$PYTHON" ] && install_python_stack || true
fi

say_section "2/5 AutoDock Vina (default: 1.2.x via 'pip install vina' into the scardock venv; macOS needs Boost; prebuilt 1.1.2 = fallback)"
if [ "$CHECK_ONLY" -eq 1 ]; then
  if vina_ok; then
    :
  else
    VR="$(find_vina_raw 2>/dev/null || true)"
    if [ -n "${VR:-}" ]; then
      VP="$(printf '%s\n' "$("$VR" --version 2>&1 | head -3 | tr -d '\r')" | tr '\n' ' ')"
      if [ "$OS" = "Darwin" ] && vina_liberror "$VP" && ! mac_boost_available; then
        fail "vina at $VR cannot load — Boost is missing on this Mac" \
             "remedy (conda first, user-verified): conda create -n vina python=3.11 && conda activate vina && conda install -c conda-forge numpy boost-cpp swig && pip install vina — then re-run install.sh (it will detect Boost and use Vina 1.2). Alternative: brew install boost."
      elif vina_liberror "$VP"; then
        fail "vina at $VR cannot load its shared libraries" "${VP:-<no output>}"
      else
        fail "vina binary present but not usable: $VR" "${VP:-<no output>} — re-run install.sh (it repairs via pip) or pass --vina PATH"
      fi
    else
      fail "vina binary not found" "run install.sh (default: pip install vina — 1.2.x into the venv; on macOS that needs Boost — conda-forge boost-cpp is the verified route; fallback: official 1.1.2 prebuilt) or pass --vina PATH"
    fi
  fi
else
  vina_ok || install_vina
fi

say_section "3/5 Receptor preparation (ADFRsuite / MGLTools)"
if [ "$CHECK_ONLY" -eq 1 ]; then
  R="$(find_adfr)" && ok "receptor prep: ADFR at $R" || { R2="$(find_mgl)" && ok "receptor prep: MGLTools at $R2" || fail "no receptor-prep tool" "--adfr PATH (ADFR: https://sannerlab.github.io/software/adfr/download.html) or --mgltools PATH"; }
else
  install_receptor_prep
fi

say_section "4/5 Java 17–21 for P2Rank (sites stage) — SCARdock provisions its own JRE if needed"
SCARDOCK_JRE=""
if [ "$CHECK_ONLY" -eq 1 ]; then
  ensure_jre 1 && ok "Java 17–21 available for P2Rank: $SCARDOCK_JRE"
else
  if ensure_jre 0; then
    ok "P2Rank Java: $SCARDOCK_JRE/bin/java (v$(java_major "$SCARDOCK_JRE/bin/java" 2>/dev/null || echo '?') — $( [ "$SCARDOCK_JRE" = "$MANAGED_JRE" ] && echo "SCARdock-managed, removed by uninstall.sh" || echo "already on this box" ))"
  fi
fi

say_section "5/5 scardock CLI"
if CLI="$(scardock_cli)"; then
  ok "scardock CLI: $("$CLI" --version 2>&1 | head -1)"
else
  [ "$CHECK_ONLY" -eq 1 ] && fail "scardock CLI not found" "re-run install.sh (installs the package) or pip install <package-dir>" || warn "scardock CLI not on PATH yet" "activate: source $PREFIX/scardock.env"
fi

# optional
if [ "$NO_GPU" -eq 1 ]; then
  skip "PocketVina/GPU (installed with --no-gpu=off)"
else
  if [ -n "$PYTHON" ] && "$PYTHON" -c "import pocketvina" 2>/dev/null; then
    ok "pocketvina $( "$PYTHON" -c 'import importlib.metadata as m;print(m.version("pocketvina"))' 2>/dev/null || echo '?' )"
    if [ "$CHECK_ONLY" -eq 0 ]; then
      if ls "$HOME/.cache/pocketvina/"p2rank* >/dev/null 2>&1; then
        ok "P2Rank model present (~/.cache/pocketvina)"
      else
        log "fetching P2Rank model: pocketvina setup p2rank …"
        PV="$VENV/bin/pocketvina"
        if [ -x "$PV" ] && JAVA_HOME="${SCARDOCK_JRE:-${JAVA_HOME:-}}" "$PV" setup p2rank >/dev/null 2>&1; then
          ok "P2Rank model ready (needed by the sites stage)"
        else
          warn "P2Rank model not fetched" "run manually: source $PREFIX/scardock.env && pocketvina setup p2rank (needs Java 17+ from step 4/5). Without it, 'scardock sites' cannot run — scarify can still carry an explicit box."
        fi
      fi
    fi
  elif [ "$CHECK_ONLY" -eq 1 ]; then
    warn "pocketvina missing (needed for the sites stage / SCARdock-gpu)"
  fi
fi

say_section "summary"
if [ "$CHECK_ONLY" -eq 0 ]; then
  write_env_file
  log "Next:  source $PREFIX/scardock.env && scardock --version"
  log "      then run the release example:  cd examples/adometdc && ./run_example.sh"
  log "      (outputs land in ./ado_example — everything stays in that dir)"
fi
if [ "$FAILS" -gt 0 ]; then
  log "$FAILS FAIL / $WARNS WARN"
  exit 1
elif [ "$CHECK_ONLY" -eq 1 ]; then
  log "ENVIRONMENT CHECK PASSED ($WARNS warnings)"
fi
exit 0
