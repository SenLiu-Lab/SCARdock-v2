#!/usr/bin/env bash
# ============================================================================
# SCARdock UNINSTALL — removes what install.sh created.
#
#   default scope:   ~/scardock-venv   (the Python venv)
#                    ~/scardock-tools  (installed engines + scardock.env)
#
#   It NEVER deletes tools you installed/downloaded yourself and passed via
#   --vina / --adfr / --java / --python (those live on YOUR paths — e.g. your
#   Vina download, ADFRsuite, conda openjdk). If you want those gone too:
#     Vina (downloaded):  rm -rf ~/Downloads/autodock_vina_1_1_2_mac_catalina_64bit
#     ADFR (downloaded):  rm -rf <your ADFRsuite-1.0 dir>
#     java (conda):       conda remove -n <env> openjdk   (or your package mgr)
#
# Usage:
#   ./uninstall.sh              # asks for confirmation, removes defaults
#   ./uninstall.sh --yes        # non-interactive
#   ./uninstall.sh --venv P --prefix P    # explicit locations
#   ./uninstall.sh --keep-venv / --keep-prefix   # remove one of the two
# Exit codes: 0 = removed, 1 = error/cancelled, 2 = usage.
# ============================================================================
set -uo pipefail

YES=0
VENV="${VENV:-$HOME/scardock-venv}"
PREFIX="${PREFIX:-$HOME/scardock-tools}"
KEEP_VENV=0
KEEP_PREFIX=0

while [ "$#" -gt 0 ]; do
  case "$1" in
    --yes)         YES=1; shift ;;
    --venv)        VENV="$2"; KEEP_VENV=0; shift 2 ;;
    --prefix)      PREFIX="$2"; KEEP_PREFIX=0; shift 2 ;;
    --keep-venv)   KEEP_VENV=1; shift ;;
    --keep-prefix) KEEP_PREFIX=1; shift ;;
    -h|--help)     sed -n '2,20p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "unknown option: $1 (try --help)" >&2; exit 2 ;;
  esac
done

echo "SCARdock uninstall — will remove:"
[ "$KEEP_VENV" -eq 0 ]   && echo "  venv:   $VENV$([ -d "$VENV" ] && echo "  (exists)" || echo "  (not found — skipped)")"
[ "$KEEP_PREFIX" -eq 0 ] && echo "  prefix: $PREFIX$([ -d "$PREFIX" ] && echo "  (exists)" || echo "  (not found — skipped)")"
echo
echo "NOT touched (your own tools): Vina / ADFR / Java / Python you installed or passed"
echo "with --vina/--adfr/--java/--python — live on your own paths."
if [ "$YES" -ne 1 ]; then
  printf 'Proceed? [y/N] '
  read -r ans
  case "$ans" in y|Y|yes|YES) ;; *) echo "cancelled — nothing removed."; exit 1 ;; esac
fi

RC=0
if [ "$KEEP_VENV" -eq 0 ]; then
  if rm -rf "$VENV"; then echo "removed: $VENV"; else echo "FAILED to remove: $VENV" >&2; RC=1; fi
fi
if [ "$KEEP_PREFIX" -eq 0 ]; then
  if rm -rf "$PREFIX"; then echo "removed: $PREFIX"; else echo "FAILED to remove: $PREFIX" >&2; RC=1; fi
fi
exit $RC
