"""Readers for the output of swift_rmvs3_multirun (PIRATES utilities).

Files read (formats: swift_pirates/README.first, flag L5):
  input/simulation_info.toml    written by gen_all_multirun
  <dirs>/run_NNN/xv8_<outfile>  REAL*8 positions and velocities,
                                Fortran stream file, no record markers
  <dirs>/run_NNN/<outfile>      REAL*8 element frames, Fortran
                                unformatted sequential file
  log/run_NNN.log               stdout of SWIFT

Errors raise SwiftReadError. Recoverable problems (an incomplete last
frame, e.g. of a run that is still going) are reported with
warnings.warn and the category SwiftReadWarning, so callers can collect
them with warnings.catch_warnings(record=True).
"""

import math
import os
import struct
import tomllib
import warnings

import numpy as np

INFO_FILE = os.path.join("input", "simulation_info.toml")
INFO_FORMAT_VERSION = 1
NORMAL_END = "Normal termination of SWIFT"

# xv8 frame header: time (REAL*8), nstep (INTEGER*8), nbod, nleft
# (INTEGER*4). With '<' or '>' struct uses standard sizes, no padding.
XV8_HEADER = "dqii"
XV8_HEADER_SIZE = 24

# Element file: header record 16 bytes, body record 52 bytes, each
# with a 4-byte length marker before and after it.
EL_HEADER_SIZE = 16
EL_LINE_SIZE = 52

# Plausibility limits for the byte-order test and the header checks
MAX_NBOD = 100000
MAX_NLEFT = 10**7


class SwiftReadError(Exception):
    """A SWIFT output file is missing, corrupt or inconsistent."""


class SwiftReadWarning(UserWarning):
    """A recoverable problem, e.g. an incomplete last frame."""


def _warn(msg):
    # stacklevel 4: _warn <- reader helper <- public function <- caller
    warnings.warn(msg, SwiftReadWarning, stacklevel=4)


# ----------------------------------------------------------------------
# Simulation folder
# ----------------------------------------------------------------------
def load_info(sim_path):
    """Read input/simulation_info.toml of a simulation folder."""
    path = os.path.join(sim_path, INFO_FILE)
    try:
        with open(path, "rb") as f:
            info = tomllib.load(f)
    except FileNotFoundError:
        raise SwiftReadError(
            f"{path} not found. Recreate the folder with gen_all_multirun.sh"
        ) from None
    except tomllib.TOMLDecodeError as e:
        raise SwiftReadError(f"Cannot parse {path}: {e}") from None
    if info.get("format_version") != INFO_FORMAT_VERSION:
        raise SwiftReadError(
            f"{path}: format_version is {info.get('format_version')!r}, "
            f"expected {INFO_FORMAT_VERSION}"
        )
    return info


def subrun_files(sim_path, info):
    """Return [(n, xv8_path, element_path), ...] for n = 1..n_subruns.

    The names are built as in swift_rmvs3_multirun:
    diro = dirs/run_NNN, diro/xv8_<outfile> and diro/<outfile>.
    """
    files = []
    for n in range(1, info["n_subruns"] + 1):
        diro = os.path.join(sim_path, info["dirs"], f"run_{n:03d}")
        files.append(
            (
                n,
                os.path.join(diro, "xv8_" + info["outfile"]),
                os.path.join(diro, info["outfile"]),
            )
        )
    return files


def finished_normally(sim_path, n):
    """Return True if log contains SWIFT's normal-end message."""
    path = os.path.join(sim_path, "log", f"run_{n:03d}.log")
    try:
        with open(path, errors="replace") as f:
            return any(NORMAL_END in line for line in f)
    except FileNotFoundError:
        return False


# ----------------------------------------------------------------------
# xv8 file (positions and velocities)
# ----------------------------------------------------------------------
def xv8_frame_size(nbod, nleft):
    """Return the size of one xv8 frame in bytes."""
    return XV8_HEADER_SIZE + 8 * nbod + 48 * (nbod - 1) + 52 * nleft


def _header_ok(t, nstep, nbod, nleft):
    return (
        1 <= nbod <= MAX_NBOD
        and 0 <= nleft <= MAX_NLEFT
        and nstep >= 0
        and math.isfinite(t)
    )


def _xv8_byteorder(path, header, size):
    """Return the byte order of the first header: '<' or '>'.

    A plausible header whose frame fits in the file wins. If only the
    frame does not fit (incomplete first frame), the plausible order
    is returned and the caller drops the frame.
    """
    candidates = []
    for bo in ("<", ">"):
        t, nstep, nbod, nleft = struct.unpack(bo + XV8_HEADER, header)
        if _header_ok(t, nstep, nbod, nleft):
            if xv8_frame_size(nbod, nleft) <= size:
                return bo
            candidates.append(bo)
    if candidates:
        return candidates[0]
    raise SwiftReadError(
        f"{path}: not an xv8 file (no plausible frame header in either byte order)"
    )


def index_xv8(path):
    """Index the frames of an xv8 file, reading only the headers.

    Returns (byteorder, entries). byteorder is '<' or '>', or None if
    the file holds no complete header. Each entry is a dict with the
    keys offset, t, nstep, nbod, nleft. An incomplete last frame is
    dropped with a warning. Times must increase strictly. nstep is
    stored but not checked.
    """
    try:
        with open(path, "rb") as f:
            size = os.fstat(f.fileno()).st_size
            return _index_xv8_file(path, f, size)
    except OSError as e:
        raise SwiftReadError(f"Cannot read {path}: {e}") from None


def _index_xv8_file(path, f, size):
    """Index the frames of the open xv8 file f of the given size."""
    if size < XV8_HEADER_SIZE:
        if size > 0:
            _warn(f"{path}: incomplete frame at offset 0 dropped ({size} bytes)")
        return None, []
    byteorder = _xv8_byteorder(path, f.read(XV8_HEADER_SIZE), size)
    fmt = byteorder + XV8_HEADER
    entries = []
    offset = 0
    while offset < size:
        if size - offset < XV8_HEADER_SIZE:
            _warn(
                f"{path}: incomplete last frame at offset "
                f"{offset} dropped ({size - offset} bytes)"
            )
            break
        f.seek(offset)
        t, nstep, nbod, nleft = struct.unpack(fmt, f.read(XV8_HEADER_SIZE))
        if not _header_ok(t, nstep, nbod, nleft):
            raise SwiftReadError(
                f"{path}: corrupt frame header at offset {offset} "
                f"(t={t}, nstep={nstep}, nbod={nbod}, nleft={nleft})"
            )
        fsize = xv8_frame_size(nbod, nleft)
        if offset + fsize > size:
            _warn(
                f"{path}: incomplete last frame at offset "
                f"{offset} dropped ({size - offset} of {fsize} "
                "bytes)"
            )
            break
        if entries and not t > entries[-1]["t"]:
            raise SwiftReadError(
                f"{path}: frame times do not increase at offset "
                f"{offset} (t={t} after t={entries[-1]['t']}). "
                "Was a run appended to old output?"
            )
        entries.append(
            {"offset": offset, "t": t, "nstep": nstep, "nbod": nbod, "nleft": nleft}
        )
        offset += fsize
    return byteorder, entries


def read_xv8_frame(path, byteorder, entry):
    """Read one xv8 frame, given an entry from index_xv8.

    Returns a dict with native-endian numpy arrays:
      t, nstep       from the header
      mass[nbod]     masses, star first (SWIFT units)
      pl[nbod-1, 6]  x y z vx vy vz of the planets 2..nbod
      ids[nleft]     index of each active particle in its tp file
      tp[nleft, 6]   x y z vx vy vz of these particles
    All coordinates are heliocentric.
    """
    nbod, nleft = entry["nbod"], entry["nleft"]
    with open(path, "rb") as f:
        f.seek(entry["offset"])
        buf = f.read(xv8_frame_size(nbod, nleft))
    f8 = np.dtype(byteorder + "f8")
    i4 = np.dtype(byteorder + "i4")
    pos = XV8_HEADER_SIZE
    mass = np.frombuffer(buf, f8, nbod, pos)
    pos += 8 * nbod
    pl = np.frombuffer(buf, f8, 6 * (nbod - 1), pos)
    pos += 48 * (nbod - 1)
    ids = np.frombuffer(buf, i4, nleft, pos)
    pos += 4 * nleft
    tp = np.frombuffer(buf, f8, 6 * nleft, pos)
    return {
        "t": entry["t"],
        "nstep": entry["nstep"],
        "mass": mass.astype(np.float64),
        "pl": pl.astype(np.float64).reshape(nbod - 1, 6),
        "ids": ids.astype(np.int32),
        "tp": tp.astype(np.float64).reshape(nleft, 6),
    }


# ----------------------------------------------------------------------
# Element file (Fortran unformatted sequential)
# ----------------------------------------------------------------------
def read_element_frames(path):
    """Read all frames of a REAL*8 element file.

    Returns a list of dicts with the keys t, nbod, nleft,
    ids[nbod-1+nleft] (planets -2..-nbod first, then the particle
    indices) and el[nbod-1+nleft, 6] (a, e, inc, capom, omega, capm;
    angles in radians). Record markers are checked at both ends. An
    incomplete last frame is dropped with a warning.
    """
    try:
        with open(path, "rb") as f:
            return _read_element_file(path, f)
    except OSError as e:
        raise SwiftReadError(f"Cannot read {path}: {e}") from None


def _read_element_file(path, f):
    """Read all frames of the open element file f."""
    frames = []
    first = f.read(4)
    if len(first) < 4:
        if first:
            _warn(f"{path}: incomplete first record dropped")
        return frames
    for bo in ("<", ">"):
        if struct.unpack(bo + "i", first)[0] == EL_HEADER_SIZE:
            break
    else:
        raise SwiftReadError(
            f"{path}: not an element file (first record marker "
            f"is not {EL_HEADER_SIZE} in either byte order)"
        )
    f.seek(0)
    hdr_fmt = bo + "idiii"  # marker, time, nbod, nleft, marker
    hdr_size = EL_HEADER_SIZE + 8
    rec = np.dtype(
        [
            ("m1", bo + "i4"),
            ("id", bo + "i4"),
            ("el", bo + "f8", (6,)),
            ("m2", bo + "i4"),
        ]
    )
    while True:
        offset = f.tell()
        hdr = f.read(hdr_size)
        if not hdr:
            break
        if len(hdr) < hdr_size:
            _warn(f"{path}: incomplete last frame at offset {offset} dropped")
            break
        m1, t, nbod, nleft, m2 = struct.unpack(hdr_fmt, hdr)
        if m1 != EL_HEADER_SIZE or m2 != EL_HEADER_SIZE:
            raise SwiftReadError(
                f"{path}: bad header record markers at offset {offset} ({m1}, {m2})"
            )
        n = nbod - 1 + nleft
        body = f.read(n * rec.itemsize)
        if len(body) < n * rec.itemsize:
            _warn(f"{path}: incomplete last frame at offset {offset} dropped")
            break
        r = np.frombuffer(body, rec, n)
        if np.any(r["m1"] != EL_LINE_SIZE) or np.any(r["m2"] != EL_LINE_SIZE):
            raise SwiftReadError(
                f"{path}: bad body record markers in the frame at offset {offset}"
            )
        frames.append(
            {
                "t": t,
                "nbod": nbod,
                "nleft": nleft,
                "ids": r["id"].astype(np.int32),
                "el": r["el"].astype(np.float64),
            }
        )
    return frames
