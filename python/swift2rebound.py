"""Convert SWIFT frames of a PIRATES simulation to REBOUND snapshots.

Usage:
  python3 python/swift2rebound.py --name=NAME [--sim-dir=PATH]
      (--list | --all | --index=K[,K...] | --time=T[,T...])
      [--overwrite]

Reads the xv8_ files of all sub-runs (swift_reader.py) and writes one
REBOUND Simulationarchive per frame to
<sim-dir>/<name>/snapshots_rebound/frame_KKKKKK.bin, plus
snapshots_rebound/manifest.toml.

Units: G = 1 with AU, Msun and yr/2pi, using SWIFT's own TWOPI. With
f = mass_factor and s = sqrt(f): mass m/f, position unchanged,
velocity v/s, time t*s. Only the state is stored: no integrator, no
dt, heliocentric frame (no move_to_com). Set these after loading.

Frames are matched by index across sub-runs. The planets come from
the first sub-run that has the frame. A sub-run with fewer frames
adds no particles, but only if it finished normally.
Exit status: 0 on success, 1 on any error.
"""

import argparse
import math
import os
import sys
import tomllib
import warnings

try:
    import numpy as np
    import rebound
    import tomli_w
except ImportError as e:
    sys.exit(
        f"[ERROR] {e}. Install the requirements: pip install -r python/requirements.txt"
    )

import swift_reader as sr

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PATHS_FILE = os.path.join(SCRIPT_DIR, "paths.toml")
OUT_DIR = "snapshots_rebound"
MANIFEST = "manifest.toml"
TIME_RTOL = 1e-12  # sub-run times: one rounding apart since A2
DIVERGE_WARN = 1e-3  # relative planet position difference


class ConvertError(Exception):
    """An error that stops the conversion."""


def info(msg):
    """Print an [INFO] message."""
    print(f"[INFO]  {msg}")


def warn(msg):
    """Print a [WARN] message."""
    print(f"[WARN]  {msg}")


# ----------------------------------------------------------------------
# Arguments
# ----------------------------------------------------------------------
class _Parser(argparse.ArgumentParser):
    """Argument parser that exits with status 1 on errors."""

    def error(self, message):
        """Print the usage and the error, then exit with status 1."""
        self.print_usage(sys.stderr)
        sys.exit(f"[ERROR] {message}")


def _int_list(s):
    """Parse a comma-separated list of frame indices >= 0."""
    try:
        vals = [int(x) for x in s.split(",")]
    except ValueError:
        raise argparse.ArgumentTypeError(f"not a list of integers: {s}") from None
    if any(v < 0 for v in vals):
        raise argparse.ArgumentTypeError(f"frame indices must be >= 0: {s}")
    return vals


def _float_list(s):
    """Parse a comma-separated list of finite times."""
    try:
        vals = [float(x) for x in s.split(",")]
    except ValueError:
        raise argparse.ArgumentTypeError(f"not a list of numbers: {s}") from None
    if not all(math.isfinite(v) for v in vals):
        raise argparse.ArgumentTypeError(f"times must be finite: {s}")
    return vals


def parse_args(argv):
    """Parse the command line."""
    p = _Parser(
        prog="swift2rebound.py",
        description="Convert SWIFT frames to REBOUND snapshots.",
    )
    p.add_argument(
        "--name", required=True, help="simulation name (folder in the sim-dir)"
    )
    p.add_argument(
        "--sim-dir", help="simulations folder (default: sim_dir from python/paths.toml)"
    )
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--list", action="store_true", help="list the frames and exit")
    g.add_argument("--all", action="store_true", help="convert all frames")
    g.add_argument(
        "--index",
        type=_int_list,
        metavar="K[,K...]",
        help="convert frames by index (0 = initial state)",
    )
    g.add_argument(
        "--time",
        type=_float_list,
        metavar="T[,T...]",
        help="convert the frames nearest to these times (years)",
    )
    p.add_argument(
        "--overwrite", action="store_true", help="replace existing snapshot files"
    )
    return p.parse_args(argv)


# ----------------------------------------------------------------------
# Set-up
# ----------------------------------------------------------------------
def check_rebound():
    """Stop if the installed REBOUND is older than version 5."""
    try:
        major = int(rebound.__version__.split(".")[0])
    except ValueError:
        raise ConvertError(
            f"Cannot parse REBOUND version {rebound.__version__!r}"
        ) from None
    if major < 5:
        raise ConvertError(f"REBOUND >= 5 is required, found {rebound.__version__}")


def default_sim_dir():
    """Return sim_dir from python/paths.toml."""
    try:
        with open(PATHS_FILE, "rb") as f:
            return tomllib.load(f)["sim_dir"]
    except FileNotFoundError:
        raise ConvertError(
            f"{PATHS_FILE} not found. Run ./setup.sh or give --sim-dir"
        ) from None
    except (tomllib.TOMLDecodeError, KeyError) as e:
        raise ConvertError(f"Cannot read sim_dir from {PATHS_FILE}: {e}") from None


def index_subruns(sim_path, meta):
    """Index the xv8_ file of every sub-run.

    Warnings are printed and kept per sub-run for the manifest.
    """
    runs = []
    for n, xv8, _ in sr.subrun_files(sim_path, meta):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", sr.SwiftReadWarning)
            byteorder, entries = sr.index_xv8(xv8)
        msgs = [str(w.message) for w in caught]
        for m in msgs:
            warn(m)
        runs.append(
            {
                "n": n,
                "path": xv8,
                "byteorder": byteorder,
                "entries": entries,
                "finished": sr.finished_normally(sim_path, n),
                "warnings": msgs,
            }
        )
    return runs


def frame_spacing(runs):
    """Return the time between frames 0 and 1 (SWIFT units), or None."""
    for r in runs:
        e = r["entries"]
        if len(e) >= 2:
            return e[1]["t"] - e[0]["t"]
    return None


def frame_time(runs, k):
    """Return the time of frame k in the first sub-run that has it."""
    for r in runs:
        if len(r["entries"]) > k:
            return r["entries"][k]["t"]
    return None


def _ranges(ns):
    """Format sorted integers as ranges, e.g. [1, 2, 3, 5] -> '1-3,5'."""
    out = []
    i = 0
    while i < len(ns):
        j = i
        while j + 1 < len(ns) and ns[j + 1] == ns[j] + 1:
            j += 1
        out.append(str(ns[i]) if i == j else f"{ns[i]}-{ns[j]}")
        i = j + 1
    return ",".join(out)


# ----------------------------------------------------------------------
# Listing and selection
# ----------------------------------------------------------------------
def list_frames(runs, nmax, s, twopi):
    """Print the frame table and warn about unfinished sub-runs."""
    for r in runs:
        nr = len(r["entries"])
        if nr < nmax and not r["finished"]:
            warn(
                f"run_{r['n']:03d} has only {nr} frame(s) and did not "
                "finish normally (still running or crashed). Frames "
                f">= {nr} cannot be converted yet."
            )
    print(f"{'k':>6}  {'t [yr]':>16}  {'active':>8}  sub-runs")
    for k in range(nmax):
        used = [r for r in runs if len(r["entries"]) > k]
        ty = used[0]["entries"][k]["t"] * s / twopi
        ntot = sum(r["entries"][k]["nleft"] for r in used)
        subs = _ranges([r["n"] for r in used])
        print(f"{k:6d}  {ty:16.10g}  {ntot:8d}  {subs}")


def select_frames(args, runs, nmax, spacing, s, twopi):
    """Return the sorted indices of the frames selected by args."""
    if args.all:
        return list(range(nmax))
    if args.index is not None:
        return sorted(set(args.index))
    if spacing is None:
        raise ConvertError(
            "Only one frame exists, so --time cannot be used. Use --index=0"
        )
    years = np.array([frame_time(runs, k) * s / twopi for k in range(nmax)])
    half = 0.5 * spacing * s / twopi
    selected = set()
    for t in args.time:
        k = int(np.argmin(np.abs(years - t)))
        if abs(years[k] - t) > half:
            raise ConvertError(
                f"No frame near t = {t} yr (nearest: frame {k} at {float(years[k])} yr)"
            )
        selected.add(k)
    return sorted(selected)


def frame_plan(runs, k, nmax, spacing):
    """Return the sub-runs (used, ended) for frame k.

    used holds the sub-runs that have frame k, ended those that
    finished normally before it. Also checks that the times agree.
    """
    if k >= nmax:
        raise ConvertError(f"Frame {k} does not exist (frames 0..{nmax - 1})")
    used = [r for r in runs if len(r["entries"]) > k]
    ended = []
    for r in runs:
        nr = len(r["entries"])
        if nr <= k:
            if not r["finished"]:
                raise ConvertError(
                    f"Frame {k}: run_{r['n']:03d} has only {nr} "
                    "frame(s) and did not finish normally: still "
                    f"running or crashed (see log/run_{r['n']:03d}.log)"
                )
            ended.append(r)
    t = used[0]["entries"][k]["t"]
    tol = TIME_RTOL * max(abs(t), spacing or 0.0)
    for r in used[1:]:
        tr = r["entries"][k]["t"]
        if abs(tr - t) > tol:
            raise ConvertError(
                f"Frame {k}: time of run_{r['n']:03d} ({tr}) differs "
                f"from run_{used[0]['n']:03d} ({t})"
            )
    return used, ended


# ----------------------------------------------------------------------
# Conversion
# ----------------------------------------------------------------------
def build_simulation(used, k, f, s):
    """Build the REBOUND simulation for frame k.

    Return (sim, n_planets, n_testparticles, max_rel_diff, t).
    """
    frames = [
        (r["n"], sr.read_xv8_frame(r["path"], r["byteorder"], r["entries"][k]))
        for r in used
    ]
    n0, ref = frames[0]
    refpos = ref["pl"][:, :3]
    refnorm = np.linalg.norm(refpos, axis=1)
    rel = 0.0
    for n, fr in frames[1:]:
        if not np.array_equal(fr["mass"], ref["mass"]):
            raise ConvertError(
                f"Frame {k}: masses of run_{n:03d} differ from run_{n0:03d}"
            )
        d = np.linalg.norm(fr["pl"][:, :3] - refpos, axis=1) / refnorm
        if d.size:
            rel = max(rel, float(d.max()))

    sim = rebound.Simulation()
    sim.add(m=float(ref["mass"][0]) / f, name="star")
    planets = zip(ref["mass"][1:], ref["pl"], strict=True)
    for i, (m, xv) in enumerate(planets, start=1):
        sim.add(
            m=float(m) / f,
            x=float(xv[0]),
            y=float(xv[1]),
            z=float(xv[2]),
            vx=float(xv[3]) / s,
            vy=float(xv[4]) / s,
            vz=float(xv[5]) / s,
            name=f"planet_{i}",
        )
    ntp = 0
    for n, fr in frames:
        for pid, xv in zip(fr["ids"], fr["tp"], strict=True):
            sim.add(
                m=0.0,
                x=float(xv[0]),
                y=float(xv[1]),
                z=float(xv[2]),
                vx=float(xv[3]) / s,
                vy=float(xv[4]) / s,
                vz=float(xv[5]) / s,
                name=f"tp_{n:03d}_{int(pid):04d}",
            )
        ntp += len(fr["ids"])
    nbod = len(ref["mass"])
    sim.N_active = nbod
    sim.testparticle_type = 0
    sim.t = ref["t"] * s
    return sim, nbod - 1, ntp, rel, ref["t"]


def load_manifest_frames(out_dir):
    """Return the frame entries of an existing manifest, or []."""
    path = os.path.join(out_dir, MANIFEST)
    if not os.path.exists(path):
        return []
    try:
        with open(path, "rb") as f:
            return tomllib.load(f).get("frames", [])
    except tomllib.TOMLDecodeError as e:
        raise ConvertError(
            f"Cannot parse {path}: {e}. Remove it and convert again"
        ) from None


def write_manifest(out_dir, meta, name, old, new):
    """Write the manifest; new entries replace old ones."""
    merged = {e["frame"]: e for e in old}
    merged.update({e["frame"]: e for e in new})
    doc = {
        "units": {
            "G": 1.0,
            "length": "AU",
            "mass": "Msun",
            "time": "yr/2pi (SWIFT twopi)",
            "iuflg": meta["iuflg"],
            "mass_factor": meta["mass_factor"],
            "twopi": meta["twopi"],
        },
        "source": {
            "format": "xv8 v1",
            "simulation": name,
            "coordinates": "heliocentric",
        },
        "frames": [merged[k] for k in sorted(merged)],
    }
    path = os.path.join(out_dir, MANIFEST)
    tmp = path + ".tmp"
    with open(tmp, "wb") as f:
        tomli_w.dump(doc, f)
    os.replace(tmp, path)


def run(args):
    """List or convert the frames selected by args."""
    check_rebound()
    sim_dir = args.sim_dir if args.sim_dir else default_sim_dir()
    sim_path = os.path.join(sim_dir, args.name)
    meta = sr.load_info(sim_path)
    f = float(meta["mass_factor"])
    s = math.sqrt(f)
    twopi = float(meta["twopi"])

    runs = index_subruns(sim_path, meta)
    nmax = max(len(r["entries"]) for r in runs)
    if nmax == 0:
        raise ConvertError("No complete frame in any sub-run")
    spacing = frame_spacing(runs)

    if args.list:
        list_frames(runs, nmax, s, twopi)
        return 0

    # All checks before anything is written
    frames = select_frames(args, runs, nmax, spacing, s, twopi)
    plans = [(k, *frame_plan(runs, k, nmax, spacing)) for k in frames]
    out_dir = os.path.join(sim_path, OUT_DIR)
    targets = {k: os.path.join(out_dir, f"frame_{k:06d}.bin") for k in frames}
    existing = [p for p in targets.values() if os.path.exists(p)]
    if existing and not args.overwrite:
        raise ConvertError(
            f"{len(existing)} snapshot file(s) already exist in "
            f"{out_dir} (e.g. {os.path.basename(existing[0])}). "
            "Rerun with --overwrite."
        )
    old = load_manifest_frames(out_dir)
    os.makedirs(out_dir, exist_ok=True)

    new = []
    try:
        for k, used, ended in plans:
            sim, npl, ntp, rel, t = build_simulation(used, k, f, s)
            msgs = [m for r in used + ended for m in r["warnings"]]
            if rel > DIVERGE_WARN:
                m = (
                    f"Frame {k}: planet positions differ between "
                    f"sub-runs by up to {rel:.3g} (relative)"
                )
                warn(m)
                msgs.append(m)
            sim.save_to_file(targets[k], delete_file=True)
            entry = {
                "frame": k,
                "file": os.path.basename(targets[k]),
                "t_swift": t,
                "t_years": t * s / twopi,
                "t_rebound": t * s,
                "n_planets": npl,
                "n_testparticles": ntp,
                "subruns_used": [r["n"] for r in used],
            }
            if ended:
                entry["subruns_finished"] = [r["n"] for r in ended]
            entry["max_planet_rel_diff"] = rel
            entry["rebound_version"] = rebound.__version__
            if msgs:
                entry["warnings"] = msgs
            new.append(entry)
            info(
                f"Frame {k}: t = {t * s / twopi:.10g} yr, {npl} "
                f"planet(s), {ntp} test particle(s)"
            )
    finally:
        if new:
            write_manifest(out_dir, meta, args.name, old, new)
    info(f"Wrote {len(new)} snapshot(s) and {MANIFEST} to {out_dir}")
    return 0


def main(argv=None):
    """Run the converter and return the exit status."""
    args = parse_args(argv)
    try:
        return run(args)
    except (ConvertError, sr.SwiftReadError, OSError) as e:
        print(f"[ERROR] {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
