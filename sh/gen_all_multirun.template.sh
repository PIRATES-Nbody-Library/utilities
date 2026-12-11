#!/bin/sh
# Generated from gen_all_multirun.template.sh by setup.sh

# --- Usage ---
# ./gen_all_multirun.sh [--launch]
#
# Options:
#   --launch    Automatically execute the generated launch script.
#
# If gen_all_multirun fails (e.g. more than 999 sub-runs or more than
# NTPMAX particles per sub-run), no launch script is written and the
# simulation folder is removed again, if this run created it.

# =============================================================================
# Edit: Simulation name (gets put in paramsmultirun and handed to
#       gen_all_multirun)
# =============================================================================
SIMU_NAME="jupiter"
# =============================================================================

MULTIRUN_DIR="__MULTIRUN_DIR__"
BIN_DIR="__BIN_DIR__"
TMP_DIR="__TMP_DIR__"

# =============================================================================
# Edit: Simulation parameters (written to paramsmultirun.in)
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

# =============================================================================
# Parse arguments (before anything is created)
# =============================================================================
DO_LAUNCH=0
for arg in "$@"; do
    case "$arg" in
        --launch)
            DO_LAUNCH=1
            ;;
        *)
            echo "[ERROR] Unknown option: $arg" >&2
            echo "Usage: $0 [--launch]" >&2
            exit 1
            ;;
    esac
done

# =============================================================================
# Directory containing this script (and the launch template).
# =============================================================================
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)" || error "Cannot find script dir"
LAUNCH_TEMPLATE="${SCRIPT_DIR}/launch_all_simulations.template.sh"

[ -f "$LAUNCH_TEMPLATE" ] || error "Launch template not found: $LAUNCH_TEMPLATE"

# =============================================================================
# Create simulation directory. Remember whether this run created it:
# only then is it removed if gen_all_multirun fails.
# =============================================================================
SIMU_DIR="${MULTIRUN_DIR}/simu_${SIMU_NAME}"
CREATED=0
[ -d "$SIMU_DIR" ] || CREATED=1
mkdir -p "${SIMU_DIR}/extraction" || error "Cannot create $SIMU_DIR"
# Absolute path: the cleanup below runs from /.
SIMU_DIR="$(cd "$SIMU_DIR" && pwd)" || error "Cannot cd to $SIMU_DIR"

fail() {
    echo "[ERROR] $*" >&2
    if [ "$CREATED" -eq 1 ]; then
        cd / && rm -rf -- "$SIMU_DIR"
        echo "[ERROR] Removed incomplete simulation folder: $SIMU_DIR" >&2
    else
        echo "[ERROR] $SIMU_DIR existed before and was not removed;" >&2
        echo "        it may now contain incomplete files." >&2
    fi
    exit 1
}

# =============================================================================
# Generate paramsmultirun.in directly in simulation directory.
# Only gen_all_multirun reads this master file. Its last line must be a
# valid status flag (io_init_param_multirun checks it). The generated
# per-run files paramsmultirun_NNN.in always contain 'append'.
# =============================================================================
cat > "${SIMU_DIR}/paramsmultirun.in" <<PARAMS || fail "Cannot write paramsmultirun.in"
${T0} ${TSTOP} ${DT}
${DTOUT} ${DTDUMP}
${LFLAGS}
${RMIN}  ${RMAX} ${RMAXU} ${QMIN} ${LCLOSE}
${TMP_DIR}
run_${SIMU_NAME}
bin_${SIMU_NAME}
append
PARAMS

# =============================================================================
# Move into simulation directory to run from there.
# =============================================================================
cd "$SIMU_DIR" || fail "Cannot cd to $SIMU_DIR"

# =============================================================================
# Edit Simulation parameters (directly piped to gen_all_multirun)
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
simu_${SIMU_NAME}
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

# =============================================================================
# Generate launch script from template
# =============================================================================
LAUNCH_SCRIPT="${SIMU_DIR}/launch_all_simulations.sh"

sed \
    -e "2s|.*|# launch_all_simulations.sh for simu_${SIMU_NAME}|" \
    -e "3s|.*|# Generated by gen_all_multirun.sh on $(date)|" \
    "$LAUNCH_TEMPLATE" > "$LAUNCH_SCRIPT" || fail "Cannot write $LAUNCH_SCRIPT"

chmod +x "$LAUNCH_SCRIPT"
echo ""
info "Created: $LAUNCH_SCRIPT"

# =============================================================================
# Optionally launch
# =============================================================================
if [ "$DO_LAUNCH" -eq 1 ]; then
    info "Launching all simulations..."
    "$LAUNCH_SCRIPT"
fi
