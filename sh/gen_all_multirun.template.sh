#!/bin/sh
# Generated from gen_all_multirun.template.sh by setup.sh
#
# Usage: ./gen_all_multirun.sh [--launch]
#
# Creates the simulation folder SIM_DIR/SIMU_NAME and generates all
# input files in it, plus launch_all_simulations.sh and
# mextract_all_multirun.sh. A copy of this script is kept in
# SIM_DIR/SIMU_NAME/input/ as a record of the setup (setup.sh
# regenerates this file in sh/ on every run).
# An existing simulation folder of the same name is refused. If
# gen_all_multirun fails, the new folder is removed again.
#
# Options:
#   --launch    Run launch_all_simulations.sh afterwards (starts all
#               sub-runs in the background and returns).

# =============================================================================
# Edit: Simulation name = folder name (letters, digits, '.', '_', '-')
# =============================================================================
SIMU_NAME="jupiter"
# =============================================================================

SIM_DIR="__SIM_DIR__"
BIN_DIR="__BIN_DIR__"
SWIFT_EXE="__SWIFT_DIR__/main/swift_rmvs3_multirun"

# =============================================================================
# Edit: Simulation parameters (written to input/paramsmultirun.in)
# =============================================================================
T0="0.0d0"
TSTOP="1.0e2"
DT="0.05"
DTOUT="1.0e1"
DTDUMP="1.0e1"
LFLAGS="F T F F T F"
RMIN="0.005"
RMAX="1000."
RMAXU="-1."
QMIN="-1."
LCLOSE="F"
# =============================================================================

info()  { echo "[INFO]  $*"; }
error() { echo "[ERROR] $*" >&2; exit 1; }

# --- Arguments and checks (before anything is created) ---
DO_LAUNCH=0
for arg in "$@"; do
    case "$arg" in
        --launch) DO_LAUNCH=1 ;;
        *)        echo "[ERROR] Unknown option: $arg" >&2
                  echo "Usage: $0 [--launch]" >&2
                  exit 1 ;;
    esac
done

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)" || error "Cannot find script dir"
SCRIPT_PATH="${SCRIPT_DIR}/$(basename "$0")"
LAUNCH_TEMPLATE="${SCRIPT_DIR}/launch_all_simulations.template.sh"

case "$SIMU_NAME" in
    ''|.|..|-*|*[!A-Za-z0-9._-]*)
        error "Invalid SIMU_NAME '$SIMU_NAME' (allowed: letters, digits," \
              "'.', '_', '-'; must not start with '-')" ;;
esac
[ -f "$LAUNCH_TEMPLATE" ] || error "Launch template not found: $LAUNCH_TEMPLATE"

SIMU_DIR="${SIM_DIR}/${SIMU_NAME}"
[ -e "$SIMU_DIR" ] && error "Simulation folder already exists: $SIMU_DIR
        Remove or rename it, or change SIMU_NAME."

# --- Create the folder (mkdir without -p: never reuse a folder) ---
mkdir -p "$SIM_DIR" || error "Cannot create $SIM_DIR"
mkdir "$SIMU_DIR" || error "Cannot create $SIMU_DIR"

# From here on the folder was created by this run: remove it on failure.
fail() {
    echo "[ERROR] $*" >&2
    cd / && rm -rf -- "$SIMU_DIR"
    echo "[ERROR] Removed incomplete simulation folder: $SIMU_DIR" >&2
    exit 1
}

mkdir "${SIMU_DIR}/input" "${SIMU_DIR}/log" \
      "${SIMU_DIR}/snapshots_swift_pirates" "${SIMU_DIR}/extraction" \
    || fail "Cannot create subfolders in $SIMU_DIR"
cp "$SCRIPT_PATH" "${SIMU_DIR}/input/gen_all_multirun.sh" \
    || fail "Cannot copy $SCRIPT_PATH"

# Master parameter file. Only gen_all_multirun reads it. The last line
# must be a valid status flag for io_init_param_multirun; the per-run
# files written by gen_all_multirun always contain 'append'.
cat > "${SIMU_DIR}/input/paramsmultirun.in" <<PARAMS || fail "Cannot write input/paramsmultirun.in"
${T0} ${TSTOP} ${DT}
${DTOUT} ${DTDUMP}
${LFLAGS}
${RMIN}  ${RMAX} ${RMAXU} ${QMIN} ${LCLOSE}
snapshots_swift_pirates
run
bin_${SIMU_NAME}
append
PARAMS

cd "$SIMU_DIR" || fail "Cannot cd to $SIMU_DIR"

# =============================================================================
# Edit: Simulation parameters (piped to gen_all_multirun). Keep the
# file-name lines as plain names: gen_all_multirun adds input/ itself.
# =============================================================================
"${BIN_DIR}/gen_all_multirun" <<!
1   !   AU & Years
0   !   Invariable plane
0   !   No planet radii
1.   ! Mass of star
1   ! Number of planets
1.  ! Mass In Jupiter masses
5.2 0.03 0.000 0.00 0.00 0. ! a e i Omega omega M
plmultirun.in
2.0
654876543
${SIMU_DIR}
tpmultirun.in
paramsmultirun.in
100 ! # of particles
50    ! # of particles in first file
0. 0.01 ! Ex
3.  ! Max inc
2.4 2.6 !Amin & Amax
0
!
status=$?
[ "$status" -eq 0 ] || \
    fail "gen_all_multirun failed (exit status $status), see messages above."

# --- Launch script from template ---
LAUNCH_SCRIPT="${SIMU_DIR}/launch_all_simulations.sh"
sed -e "s|@SIMU_NAME@|${SIMU_NAME}|g" \
    -e "s|@SIMU_DIR@|${SIMU_DIR}|g" \
    -e "s|@SWIFT_EXE@|${SWIFT_EXE}|g" \
    -e "s|@GEN_DATE@|$(date)|g" \
    "$LAUNCH_TEMPLATE" > "$LAUNCH_SCRIPT" || fail "Cannot write $LAUNCH_SCRIPT"
chmod +x "$LAUNCH_SCRIPT" || fail "Cannot make $LAUNCH_SCRIPT executable"
echo ""
info "Created simulation folder: $SIMU_DIR"

if [ "$DO_LAUNCH" -eq 1 ]; then
    "$LAUNCH_SCRIPT"
    exit $?
fi
info "Next: \"$LAUNCH_SCRIPT\""
