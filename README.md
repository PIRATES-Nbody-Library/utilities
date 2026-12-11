# Utilities

This suite contains auxiliary software to set up, organize, post-process, and
analyze the results from SWIFT N-body simulations.

## Prerequisites

- A Fortran compiler (`gfortran`, `ifort`, or `ifx`)
- A built copy of the
  [Nbody_simulation_suite](https://github.com/PIRATES-Nbody-Library/Nbody_simulation_suite),
  with `libswift.a` compiled

## Installation

### Clone from GitHub

```
git clone git@github.com:PIRATES-Nbody-Library/utilities.git
```

### Configure and generate files

From the `utilities/` directory, run `setup.sh`.  By default it looks
for the simulation suite at `../Nbody_simulation_suite/swift_pirates`:

```
./setup.sh
```

To point to a different location:

```
./setup.sh --swift-dir=/path/to/swift_pirates
```

### Build all utilities

```
./setup.sh --build
```

Or build a single utility:

```
./setup.sh --build=gen_all_multirun
```

### Debug build

```
./setup.sh --debug --build
```

### Clean generated files

```
./setup.sh --clean
```

## Directory Layout

After running `setup.sh`:

```
utilities/
├── setup.sh                        # Configuration script
├── TODO.md
├── README.md
├── .gitignore
├── bin/                             # Compiled executables
├── fortran/
│   ├── @make_utilities.template     # Build script template
│   ├── @make_utilities              # Generated build script
│   ├── *.f                          # Fortran source files (tracked)
│   ├── gen_all_multirun.template.f     # Template (tracked, needs setup.sh)
│   ├── gen_multirun_reprise.template.f # Template (tracked, needs setup.sh)
│   ├── gen_all_multirun.f              # Generated from template (ignored)
│   └── gen_multirun_reprise.f          # Generated from template (ignored)
├── sh/
│   ├── gen_all_multirun.template.sh    # Shell script template (tracked)
│   ├── gen_all_multirun.sh             # Generated shell script (ignored)
│   ├── paramsmultirun.template.in      # Input file template (tracked)
│   └── paramsmultirun.in               # Generated input file (ignored)
└── workspace/                       # Runtime directories (ignored)
    ├── working/
    ├── TMP/
    └── multirun/
```

## Options

Run `./setup.sh --help` for all options including SBATCH parameters
for HPC job submission and custom directory paths.

## Limits

- At most 999 sub-runs per simulation, because sub-run files are numbered with
  three digits (`_001` … `_999`). If more would be needed, `gen_all_multirun`
  stops with an error. Increase the number of particles in the first file
  (`NTPFIRST`) or reduce the total number of particles.
- At most `NTPMAX` test particles per sub-run. `NTPMAX` is set in
  `swift_pirates/swift.inc` and is currently 1001. If that is not enough,
  increase it there, rebuild the suite, and then rebuild the utilities
  (`./setup.sh --build`).
- `NTPFIRST` must be between 1 and the total number of particles; otherwise
  `gen_all_multirun` stops with an error.
- The extraction programs (`mbodies_multirun`, `mbodies_comet_multirun`) open
  all binary files at the same time. The open-file limit (`ulimit -n`) must be
  larger than the number of sub-runs plus about 10.

## Status

This repository is in early development.
