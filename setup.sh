#!/bin/sh
#
# setup.sh — Configuration and build script for PIRATES utilities
#
# Usage:
#   ./setup.sh [options]
#
# Description:
#   Generate Fortran sources, shell scripts and the build script from
#   templates by substituting paths, compiler settings and SBATCH
#   parameters, then optionally build the executables.
#
#   Steps, in this order:
#     1. Detect the operating system (linux, macos, unknown).
#     2. If --clean is given: remove generated files and exit.
#     3. Select and check the Fortran compiler, print its version.
#     4. Select compiler flags (production, --debug or --fflags).
#     5. Resolve and check directories (see "Directories").
#     6. Generate fortran/NAME.f from every fortran/NAME.template.f.
#     7. Generate sh/gen_all_multirun.sh from its template.
#     8. Generate python/paths.toml from its template.
#     9. Back up fortran/@make_utilities, then regenerate it.
#    10. If --build is given: compile (see --build).
#    11. Print a configuration summary.
#
#   Options may be given in any order. If an option with a value is
#   repeated, the last one wins. An empty value (e.g. --bin-dir=)
#   selects the default, except for the --sbatch-* options. An
#   unknown option prints this help and exits with status 1.
#
# Options:
#   --compiler=COMPILER    Fortran compiler (command name or path).
#                          Must be found by 'command -v' and accept
#                          '--version'. Default: the first working
#                          one of gfortran, ifort, ifx.
#   --fflags=FLAGS         Compiler flags. Replaces the default flags
#                          completely, including those of --debug.
#   --swift-dir=PATH       Path to swift_pirates/. Must exist and
#                          contain swift.inc, io/io.inc and libswift.a
#                          (default: ../Nbody_simulation_suite/
#                          swift_pirates, relative to this script).
#   --bin-dir=PATH         Executables directory, created if missing
#                          (default: ./bin)
#   --sim-dir=PATH         Folder that holds one subfolder per
#                          simulation, created if missing
#                          (default: ./simulations_swift_pirates)
#   --sbatch-account=NAME  SBATCH account (default: myaccount)
#   --sbatch-email=EMAIL   SBATCH e-mail (default: user@example.com)
#   --sbatch-partition=NAME
#                          SBATCH partition (default: standard)
#   --sbatch-time=TIME     SBATCH time limit (default: 240:00:00)
#   --sbatch-mem=MEM       SBATCH memory (default: 1gb)
#                          The --sbatch-* values are only used by the
#                          deprecated gen_multirun_reprise.
#   --debug                Use debug instead of production flags
#                          (no effect if --fflags is given).
#   --build                Generate files, then build all utilities
#                          by running fortran/@make_utilities.
#   --build=NAME           Generate files, then compile only
#                          fortran/NAME.f (NAME without .f) directly,
#                          bypassing @make_utilities, to BIN_DIR/NAME,
#                          linked against libswift.a. A later plain
#                          --build does not reset NAME.
#   --no-sim-dir           Do not create the simulations folder. Its
#                          path is still made absolute and substituted
#                          into the templates.
#   --clean                Remove generated files (see "Clean") and
#                          exit. All other valid options are ignored.
#   --help, -h             Show this help message and exit.
#
# Directories:
#   Default paths are relative to the directory of this script.
#   Paths given as options are relative to the current directory.
#   All directories are turned into absolute paths before
#   substitution.
#   SWIFT_DIR, BIN_DIR and SIM_DIR must not contain '"', '$', '`',
#   '\', '|' or '&': they are used in sed replacements and in
#   double-quoted shell strings, SIM_DIR also in a TOML string. Other
#   option values must not contain '|', '&', '\' or newlines.
#   If SWIFT_DIR/main/swift_rmvs3_multirun is missing, a warning is
#   printed; simulations cannot be launched without it.
#
# Default compiler flags:
#   gfortran    -O3 -frecursive -ffixed-line-length-none
#   ifort, ifx  -O3 -recursive -extend-source
#   other       -O3
#   With --debug:
#   gfortran    -O0 -g -frecursive -ffixed-line-length-none
#               -fbacktrace -ffpe-trap=zero,overflow,invalid
#               -fcheck=all -Wall
#   ifort, ifx  -O0 -g -recursive -extend-source -traceback -fpe0
#               -check all -warn all
#   other       -O0 -g
#
# Template placeholders:
#   fortran/*.template.f:
#     __SWIFT_DIR__ __BIN_DIR__
#     __SBATCH_ACCOUNT__ __SBATCH_EMAIL__ __SBATCH_PARTITION__
#     __SBATCH_TIME__ __SBATCH_MEM__
#   sh/gen_all_multirun.template.sh:
#     __BIN_DIR__ __SWIFT_DIR__ __SIM_DIR__
#   python/paths.template.toml:
#     __SIM_DIR__
#   fortran/@make_utilities.template:
#     __SWIFT_DIR__ __FORTRAN__ __FFLAGS__ __BIN_DIR__
#     Its template comment line is replaced by
#     "# Generated by setup.sh on DATE".
#   sh/launch_all_simulations.template.sh is filled in by
#   gen_all_multirun.sh (@NAME@ placeholders), not by setup.sh.
#
# Generated files:
#   fortran/NAME.f             from fortran/NAME.template.f
#   sh/gen_all_multirun.sh     from its template (executable)
#   python/paths.toml          from its template (sim_dir: default
#                              simulations folder for the Python tools)
#   fortran/@make_utilities    from its template (executable)
#   fortran/@make_utilities.backup.YYYYmmdd_HHMMSS
#                              copy of the previous @make_utilities,
#                              made on every run
#   BIN_DIR, SIM_DIR           created if missing (SIM_DIR not with
#                              --no-sim-dir)
#
# Clean (--clean) removes:
#   fortran/gen_all_multirun.f, fortran/gen_multirun_reprise.f,
#   all *.o below fortran/, fortran/@make_utilities,
#   sh/gen_all_multirun.sh, python/paths.toml, python/__pycache__/,
#   ./bin/ (default location only, not a custom --bin-dir), and
#   *.dSYM directories (macOS debug symbols) below the script
#   directory.
#   It keeps @make_utilities backups and the simulations folder.
#
# Requirements:
#   POSIX sh, sed, awk, find, uname, date; a Fortran compiler; a
#   built swift_pirates (libswift.a).
#
# Examples:
#   ./setup.sh                           # Auto-detect, generate files
#   ./setup.sh --compiler=gfortran       # Use gfortran
#   ./setup.sh --build                   # Generate files, build all
#   ./setup.sh --build=gen_all_multirun  # Build single utility
#   ./setup.sh --debug --build           # Debug build
#   ./setup.sh --sim-dir=/scratch/sims   # Custom simulations folder
#   ./setup.sh --no-sim-dir              # Do not create it
#   ./setup.sh --clean                   # Remove generated files
#

# ============================================================
# Default values
# ============================================================
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
SWIFT_DIR=""
FORTRAN=""
FFLAGS=""
BIN_DIR=""
SIM_DIR=""
SBATCH_ACCOUNT="myaccount"
SBATCH_EMAIL="user@example.com"
SBATCH_PARTITION="standard"
SBATCH_TIME="240:00:00"
SBATCH_MEM="1gb"
DO_BUILD=0
BUILD_TARGET=""
DO_CLEAN=0
DO_DEBUG=0
NO_SIM_DIR=0
OS=""

# ============================================================
# Parse command-line arguments
# ============================================================
print_help() {
    awk '!/^#/           { exit }
         /^# Usage:/     { p = 1 }
         p               { sub(/^# ?/, ""); print }' "$0"
}

for arg in "$@"; do
    case "$arg" in
        --compiler=*)
            FORTRAN="${arg#*=}"
            ;;
        --fflags=*)
            FFLAGS="${arg#*=}"
            ;;
        --swift-dir=*)
            SWIFT_DIR="${arg#*=}"
            ;;
        --bin-dir=*)
            BIN_DIR="${arg#*=}"
            ;;
        --sim-dir=*)
            SIM_DIR="${arg#*=}"
            ;;
        --sbatch-account=*)
            SBATCH_ACCOUNT="${arg#*=}"
            ;;
        --sbatch-email=*)
            SBATCH_EMAIL="${arg#*=}"
            ;;
        --sbatch-partition=*)
            SBATCH_PARTITION="${arg#*=}"
            ;;
        --sbatch-time=*)
            SBATCH_TIME="${arg#*=}"
            ;;
        --sbatch-mem=*)
            SBATCH_MEM="${arg#*=}"
            ;;
        --debug)
            DO_DEBUG=1
            ;;
        --build=*)
            DO_BUILD=1
            BUILD_TARGET="${arg#*=}"
            ;;
        --build)
            DO_BUILD=1
            ;;
        --no-sim-dir)
            NO_SIM_DIR=1
            ;;
        --clean)
            DO_CLEAN=1
            ;;
        --help|-h)
            print_help
            exit 0
            ;;
        *)
            echo "ERROR: Unknown option: $arg"
            print_help
            exit 1
            ;;
    esac
done

# ============================================================
# Utility functions
# ============================================================
info()  { echo "[INFO]  $*"; }
warn()  { echo "[WARN]  $*"; }
error() { echo "[ERROR] $*" >&2; exit 1; }

# Resolve a path to absolute, creating it if needed.
resolve_path() {
    mkdir -p "$1" 2>/dev/null || error "Cannot create directory: $1"
    (cd "$1" && pwd)
}

# Resolve a path to absolute without creating it.
resolve_existing_path() {
    if [ ! -d "$1" ]; then
        error "Directory does not exist: $1"
    fi
    (cd "$1" && pwd)
}

# Reject characters that break sed replacements or double-quoted
# shell strings in the generated files. $1 = name, $2 = path.
check_path() {
    case "$2" in
        *[\"\$\`\\\|\&]*)
            error "$1 contains an unsupported character" \
                  "(one of \" \$ \` \\ | &): $2"
            ;;
    esac
}

# ============================================================
# Detect operating system
# ============================================================
detect_os() {
    case "$(uname -s)" in
        Linux*)  OS="linux"  ;;
        Darwin*) OS="macos"  ;;
        *)       OS="unknown" ;;
    esac
    info "Detected OS: $OS"
}

# ============================================================
# Detect Fortran compiler
# ============================================================
detect_compiler() {
    if [ -n "$FORTRAN" ]; then
        if ! command -v "$FORTRAN" > /dev/null 2>&1; then
            error "Specified compiler '$FORTRAN' not found in PATH"
        fi
        if ! "$FORTRAN" --version > /dev/null 2>&1; then
            error "Specified compiler '$FORTRAN' found but not functional"
        fi
        info "Using user-specified compiler: $FORTRAN"
        return
    fi

    for candidate in gfortran ifort ifx; do
        if command -v "$candidate" > /dev/null 2>&1; then
            if "$candidate" --version > /dev/null 2>&1; then
                FORTRAN="$candidate"
                info "Auto-detected compiler: $FORTRAN"
                return
            else
                warn "'$candidate' found in PATH but not functional — skipping"
            fi
        fi
    done

    error "No Fortran compiler found. Install gfortran or use --compiler=<path>"
}

# ============================================================
# Detect compiler version
# ============================================================
detect_compiler_version() {
    case "$FORTRAN" in
        gfortran*|ifort*|ifx*)
            COMPILER_VERSION=$("$FORTRAN" --version 2>&1 | head -1)
            ;;
        *)
            COMPILER_VERSION="unknown"
            ;;
    esac
    info "Compiler version: $COMPILER_VERSION"
}

# ============================================================
# Set compiler flags
# ============================================================
set_fflags() {
    if [ -n "$FFLAGS" ]; then
        info "Using user-specified FFLAGS: $FFLAGS"
        return
    fi

    if [ "$DO_DEBUG" -eq 1 ]; then
        case "$FORTRAN" in
            gfortran*)
                FFLAGS="-O0 -g -frecursive -ffixed-line-length-none -fbacktrace -ffpe-trap=zero,overflow,invalid -fcheck=all -Wall"
                ;;
            ifort*)
                FFLAGS="-O0 -g -recursive -extend-source -traceback -fpe0 -check all -warn all"
                ;;
            ifx*)
                FFLAGS="-O0 -g -recursive -extend-source -traceback -fpe0 -check all -warn all"
                ;;
            *)
                warn "Unknown compiler '$FORTRAN' — using generic debug flags"
                FFLAGS="-O0 -g"
                ;;
        esac
    else
        case "$FORTRAN" in
            gfortran*)
                FFLAGS="-O3 -frecursive -ffixed-line-length-none"
                ;;
            ifort*)
                FFLAGS="-O3 -recursive -extend-source"
                ;;
            ifx*)
                FFLAGS="-O3 -recursive -extend-source"
                ;;
            *)
                warn "Unknown compiler '$FORTRAN' — using generic flags"
                FFLAGS="-O3"
                ;;
        esac
    fi

    info "FFLAGS: $FFLAGS"
}

# ============================================================
# Resolve all paths
# ============================================================
resolve_paths() {
    # Swift directory — must exist and contain required files
    if [ -z "$SWIFT_DIR" ]; then
        SWIFT_DIR="${SCRIPT_DIR}/../Nbody_simulation_suite/swift_pirates"
    fi
    SWIFT_DIR="$(resolve_existing_path "$SWIFT_DIR")" || exit 1
    check_path "SWIFT_DIR" "$SWIFT_DIR"

    # Validate swift directory contents
    if [ ! -f "$SWIFT_DIR/swift.inc" ]; then
        error "swift.inc not found in $SWIFT_DIR"
    fi
    if [ ! -f "$SWIFT_DIR/io/io.inc" ]; then
        error "io/io.inc not found in $SWIFT_DIR"
    fi
    if [ ! -f "$SWIFT_DIR/libswift.a" ]; then
        error "libswift.a not found in $SWIFT_DIR — build the simulation suite first"
    fi

    # The SWIFT driver is only needed to launch simulations: warn only.
    if [ ! -x "$SWIFT_DIR/main/swift_rmvs3_multirun" ]; then
        warn "SWIFT driver not found or not executable:"
        echo "        $SWIFT_DIR/main/swift_rmvs3_multirun"
        echo "        Build it: cd \"$(dirname "$SWIFT_DIR")\" && ./setup.sh --build-drivers"
    fi

    info "SWIFT_DIR: $SWIFT_DIR"

    # Bin directory
    if [ -z "$BIN_DIR" ]; then
        BIN_DIR="${SCRIPT_DIR}/bin"
    fi
    check_path "BIN_DIR" "$BIN_DIR"
    BIN_DIR="$(resolve_path "$BIN_DIR")" || exit 1
    check_path "BIN_DIR" "$BIN_DIR"
    info "BIN_DIR: $BIN_DIR"

    # Simulations directory
    if [ -z "$SIM_DIR" ]; then
        SIM_DIR="${SCRIPT_DIR}/simulations_swift_pirates"
    fi
    check_path "SIM_DIR" "$SIM_DIR"
    if [ "$NO_SIM_DIR" -eq 0 ]; then
        if [ -d "$SIM_DIR" ]; then
            info "Directory already exists, skipping: $SIM_DIR"
        fi
        SIM_DIR="$(resolve_path "$SIM_DIR")" || exit 1
    else
        # Absolute path without creating the folder
        case "$SIM_DIR" in
            /*) ;;
            *)  SIM_DIR="$(pwd)/${SIM_DIR}" ;;
        esac
        info "Skipping simulations folder creation (--no-sim-dir)"
    fi
    check_path "SIM_DIR" "$SIM_DIR"
    info "SIM_DIR: $SIM_DIR"
}

# ============================================================
# Clean
# ============================================================
do_clean() {
    if [ "$DO_CLEAN" -eq 1 ]; then
        info "Cleaning..."

        # Remove generated Fortran source files (from templates)
        for f in gen_all_multirun gen_multirun_reprise; do
            target="$SCRIPT_DIR/fortran/${f}.f"
            [ -f "$target" ] && rm -f "$target" && info "Removed: $target"
        done

        # Remove object files
        find "$SCRIPT_DIR/fortran" -name "*.o" -delete 2>/dev/null

        # Remove generated makefile
        rm -f "$SCRIPT_DIR/fortran/@make_utilities"

        # Remove generated shell script
        rm -f "$SCRIPT_DIR/sh/gen_all_multirun.sh"

        # Remove generated Python configuration and bytecode cache
        rm -f "$SCRIPT_DIR/python/paths.toml"
        rm -rf "$SCRIPT_DIR/python/__pycache__"

        # Remove executables
        if [ -d "$SCRIPT_DIR/bin" ]; then
            rm -rf "$SCRIPT_DIR/bin"
            info "Removed bin/"
        fi

        # Remove macOS debug symbol bundles
        find "$SCRIPT_DIR" -name "*.dSYM" -type d \
            -exec rm -rf {} + 2>/dev/null

        info "Clean complete"
        exit 0
    fi
}

# ============================================================
# Generate Fortran source from templates
# ============================================================
generate_fortran() {
    info "Generating Fortran source files from templates..."

    for template in "$SCRIPT_DIR"/fortran/*.template.f; do
        [ -f "$template" ] || continue
        base="$(basename "$template" .template.f)"
        target="$SCRIPT_DIR/fortran/${base}.f"

        sed \
            -e "s|__SWIFT_DIR__|${SWIFT_DIR}|g" \
            -e "s|__BIN_DIR__|${BIN_DIR}|g" \
            -e "s|__SBATCH_ACCOUNT__|${SBATCH_ACCOUNT}|g" \
            -e "s|__SBATCH_EMAIL__|${SBATCH_EMAIL}|g" \
            -e "s|__SBATCH_PARTITION__|${SBATCH_PARTITION}|g" \
            -e "s|__SBATCH_TIME__|${SBATCH_TIME}|g" \
            -e "s|__SBATCH_MEM__|${SBATCH_MEM}|g" \
            "$template" > "$target"

        info "  ${base}.template.f -> ${base}.f"
    done
}

# ============================================================
# Generate shell scripts from templates
# ============================================================
generate_shell() {
    info "Generating shell scripts from templates..."

    # gen_all_multirun.template.sh -> gen_all_multirun.sh
    template="$SCRIPT_DIR/sh/gen_all_multirun.template.sh"
    target="$SCRIPT_DIR/sh/gen_all_multirun.sh"
    if [ -f "$template" ]; then
        sed \
        -e "s|__BIN_DIR__|${BIN_DIR}|g" \
        -e "s|__SWIFT_DIR__|${SWIFT_DIR}|g" \
        -e "s|__SIM_DIR__|${SIM_DIR}|g" \
        "$template" > "$target"
        chmod +x "$target"
        info "  gen_all_multirun.template.sh -> gen_all_multirun.sh"
    else
        warn "Template not found: $template"
    fi
}

# ============================================================
# Generate Python configuration from template
# ============================================================
generate_python() {
    info "Generating Python configuration from template..."

    # paths.template.toml -> paths.toml. The TOML string is safe:
    # check_path rejects '"' and '\' in SIM_DIR.
    template="$SCRIPT_DIR/python/paths.template.toml"
    target="$SCRIPT_DIR/python/paths.toml"
    if [ -f "$template" ]; then
        sed -e "s|__SIM_DIR__|${SIM_DIR}|g" "$template" > "$target" \
            || error "Cannot write $target"
        info "  paths.template.toml -> paths.toml"
    else
        warn "Template not found: $template"
    fi
}

# ============================================================
# Backup and generate @make_utilities
# ============================================================
generate_makefile() {
    template="$SCRIPT_DIR/fortran/@make_utilities.template"
    target="$SCRIPT_DIR/fortran/@make_utilities"

    if [ ! -f "$template" ]; then
        error "Template file not found: $template"
    fi

    # Backup existing @make_utilities
    if [ -f "$target" ]; then
        timestamp=$(date +%Y%m%d_%H%M%S)
        backup="${target}.backup.${timestamp}"
        cp "$target" "$backup"
        info "Backed up @make_utilities to $(basename "$backup")"
    fi

    date_str=$(date)

    sed \
        -e "s|__SWIFT_DIR__|${SWIFT_DIR}|g" \
        -e "s|__FORTRAN__|${FORTRAN}|g" \
        -e "s|__FFLAGS__|${FFLAGS}|g" \
        -e "s|__BIN_DIR__|${BIN_DIR}|g" \
        "$template" > "$target"

    # Replace template comment with generated-file header
    if [ "$OS" = "macos" ]; then
        sed -i '' \
            -e "s|^# @make_utilities template — used by setup.sh to generate @make_utilities|# Generated by setup.sh on ${date_str}|" \
            "$target"
    else
        sed -i \
            -e "s|^# @make_utilities template — used by setup.sh to generate @make_utilities|# Generated by setup.sh on ${date_str}|" \
            "$target"
    fi

    chmod +x "$target"
    info "Generated @make_utilities from template"
}

# ============================================================
# Build
# ============================================================
do_build() {
    if [ "$DO_BUILD" -eq 0 ]; then
        return
    fi

    if [ -n "$BUILD_TARGET" ]; then
        # Build a single file
        info "Building single target: $BUILD_TARGET"
        src="$SCRIPT_DIR/fortran/${BUILD_TARGET}.f"
        if [ ! -f "$src" ]; then
            error "Source file not found: $src"
        fi
        SWIFT_INC="$SWIFT_DIR"
        IO_INC="$SWIFT_DIR/io"
        echo "Compiling: $BUILD_TARGET"
        $FORTRAN $FFLAGS -I"$SWIFT_INC" -I"$IO_INC" \
            -o "$BIN_DIR/$BUILD_TARGET" "$src" \
            -L"$SWIFT_DIR" -lswift
        status=$?
        if [ $status -eq 0 ]; then
            info "Built: $BIN_DIR/$BUILD_TARGET"
        else
            error "Build failed for $BUILD_TARGET (exit code $status)"
        fi
    else
        # Build all
        info "Building all utilities..."
        cd "$SCRIPT_DIR/fortran" || error "Cannot cd to fortran/"
        sh "@make_utilities"
        status=$?
        if [ $status -eq 0 ]; then
            info "All utilities built successfully"
        else
            error "Build failed with exit code $status"
        fi
    fi
}

# ============================================================
# Print summary
# ============================================================
print_summary() {
    echo ""
    echo "========================================"
    echo "  PIRATES Utilities Configuration"
    echo "========================================"
    echo "  OS:              $OS"
    echo "  SWIFT_DIR:       $SWIFT_DIR"
    echo "  FORTRAN:         $FORTRAN"
    echo "  FFLAGS:          $FFLAGS"
    echo "  BIN_DIR:         $BIN_DIR"
    echo "  SIM_DIR:         $SIM_DIR"
    if [ "$DO_DEBUG" -eq 1 ]; then
        echo "  MODE:            debug"
    else
        echo "  MODE:            production"
    fi
    echo "========================================"
    echo ""
    if [ "$DO_BUILD" -eq 0 ]; then
        echo "To build all:      ./setup.sh --build"
        echo "To build one:      ./setup.sh --build=<name>"
        echo ""
        echo "Or manually:"
        echo "  cd fortran && sh @make_utilities"
    fi
}

# ============================================================
# Main
# ============================================================
main() {
    echo "========================================"
    echo "  setup.sh — Utilities Configuration"
    echo "========================================"
    echo ""

    detect_os

    # Handle clean early (before compiler detection)
    do_clean

    detect_compiler
    detect_compiler_version
    set_fflags
    resolve_paths

    generate_fortran
    generate_shell
    generate_python
    generate_makefile

    do_build

    print_summary
}

main "$@"
