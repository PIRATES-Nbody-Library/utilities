#!/bin/sh
# Generated from gen_all_multirun.template.sh by setup.sh
#
# Usage: ./gen_all_multirun.sh [--launch] [--overwrite] [--help]
#
# Creates the simulation folder SIM_DIR/SIMU_NAME and generates all
# input files in it, plus launch_all_simulations.sh and
# mextract_all_multirun.sh. A copy of this script is kept in
# SIM_DIR/SIMU_NAME/input/ as a record of the setup (setup.sh
# regenerates this file in sh/ on every run).
# The output of gen_all_multirun goes to log/gen_all_multirun.log. If
# it fails, the end of that log is shown and the new folder is removed
# again.
#
# Options:
#   --launch     Run launch_all_simulations.sh afterwards. Blocks until
#                all runs have finished.
#   --overwrite  Delete an existing simulation folder of the same name
#                first, with all its contents. Only folders created by
#                this script (containing input/gen_all_multirun.sh) are
#                deleted. Jobs still running there are not detected.
#   --help, -h   Show this help and exit.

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
warn()  { echo "[WARN]  $*"; }
error() { echo "[ERROR] $*" >&2; exit 1; }
print_help() {
    awk '!/^#/ { exit } /^# Usage:/ { p = 1 } p { sub(/^# ?/, ""); print }' "$0"
}

# Check DTOUT and DTDUMP: both > 0, and DTDUMP a whole multiple of
# DTOUT. Each sub-run uses dt = DTOUT/n, so only then does every dump
# land on a frame. Prints the reason and returns 1 if a check fails.
# Fortran exponents (1.0d1) are converted, because awk would read
# them as 1.0. awk is used because sh has no floating-point arithmetic.
check_dt() {
    awk -v dtout="$DTOUT" -v dtdump="$DTDUMP" '
    function num(s) {
        sub(/[dD]/, "e", s)
        return s + 0
    }
    BEGIN {
        out = num(dtout)
        dump = num(dtdump)
        if (out <= 0) {
            print "DTOUT must be > 0: DTOUT = " dtout
            exit 1
        }
        if (dump <= 0) {
            print "DTDUMP must be > 0: DTDUMP = " dtdump
            exit 1
        }
        n = int(dump / out + 0.5)
        diff = n * out - dump
        if (diff < 0) diff = -diff
        if (n < 1 || diff > 1e-10 * dump) {
            print "DTDUMP must be a whole multiple of DTOUT:" \
                  " DTOUT = " dtout ", DTDUMP = " dtdump
            exit 1
        }
    }'
}

# --- Arguments and checks (before anything is created or deleted) ---
DO_LAUNCH=0
DO_OVERWRITE=0
for arg in "$@"; do
    case "$arg" in
        --launch)    DO_LAUNCH=1 ;;
        --overwrite) DO_OVERWRITE=1 ;;
        --help|-h)   print_help; exit 0 ;;
        *)           echo "[ERROR] Unknown option: $arg" >&2
                     print_help >&2; exit 1 ;;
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
case "$SIM_DIR" in
    /*) ;;
    *)  error "SIM_DIR is empty or not absolute: '$SIM_DIR'; rerun setup.sh" ;;
esac

dt_msg=$(check_dt) || error "$dt_msg"

[ -f "$LAUNCH_TEMPLATE" ] || error "Launch template not found: $LAUNCH_TEMPLATE"
[ -x "${BIN_DIR}/gen_all_multirun" ] || \
    error "Not found: ${BIN_DIR}/gen_all_multirun (run ./setup.sh --build)"

SIMU_DIR="${SIM_DIR}/${SIMU_NAME}"
if [ -e "$SIMU_DIR" ]; then
    [ "$DO_OVERWRITE" -eq 1 ] || error "Simulation folder already exists: $SIMU_DIR
        Remove or rename it, change SIMU_NAME, or rerun with --overwrite."
        [ -f "${SIMU_DIR}/input/gen_all_multirun.sh" ] || error \
        "Not a simulation folder (no input/gen_all_multirun.sh): $SIMU_DIR
        Not deleted for safety: --overwrite only deletes folders
        created by gen_all_multirun.sh. Check its content and
        delete it by hand, or change SIMU_NAME."
    rm -rf -- "$SIMU_DIR" || error "Cannot remove $SIMU_DIR"
    warn "Removed existing simulation folder: $SIMU_DIR"
fi

# --- Create the folder (mkdir without -p: never reuse a folder) ---
mkdir -p "$SIM_DIR" || error "Cannot create $SIM_DIR"
mkdir "$SIMU_DIR" || error "Cannot create $SIMU_DIR"

# From here on the folder was created by this run: remove it on failure.
fail() {
    log="${SIMU_DIR}/log/gen_all_multirun.log"
    if [ -s "$log" ]; then
        echo "[ERROR] Last lines of log/gen_all_multirun.log:" >&2
        tail -n 30 "$log" >&2
    fi
    echo "[ERROR] $*" >&2
    rm -rf -- "$SIMU_DIR"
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
info "Running gen_all_multirun (output: log/gen_all_multirun.log)"
"${BIN_DIR}/gen_all_multirun" > log/gen_all_multirun.log 2>&1 <<!
1   !   AU & Years
0   !   <0> Ecliptic, <1> Invariable plane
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
[ "$status" -eq 0 ] || fail "gen_all_multirun failed (exit status $status)."

# --- Launch script from template ---
LAUNCH_SCRIPT="${SIMU_DIR}/launch_all_simulations.sh"
sed -e "s|@SIMU_NAME@|${SIMU_NAME}|g" \
    -e "s|@SIMU_DIR@|${SIMU_DIR}|g" \
    -e "s|@SWIFT_EXE@|${SWIFT_EXE}|g" \
    -e "s|@GEN_DATE@|$(date)|g" \
    "$LAUNCH_TEMPLATE" > "$LAUNCH_SCRIPT" || fail "Cannot write $LAUNCH_SCRIPT"
chmod +x "$LAUNCH_SCRIPT" || fail "Cannot make $LAUNCH_SCRIPT executable"
info "Created simulation folder: $SIMU_DIR"

if [ "$DO_LAUNCH" -eq 1 ]; then
    info "Launching all simulations (blocks until all have finished)..."
    "$LAUNCH_SCRIPT"
    exit $?
fi
info "To launch without blocking the terminal:"
info "  cd \"$SIMU_DIR\" && nohup ./launch_all_simulations.sh > log/launch.log 2>&1 &"
