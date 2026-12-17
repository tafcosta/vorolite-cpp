"""Read VoroLite++ output files (text or HDF5) into a pandas DataFrame.

    from read_vorolite import read_output, list_outputs
    d = read_output("rt_output/HIIfraction_010.hdf5")     # or .txt

Columns: index, x, y, z, xHII, xHI, xHeII, xHeIII, rate, time, T.
For HDF5 outputs, positions are taken from HIIfraction_000.hdf5 in the same directory (pass coords=False to skip).
"""
import glob
import os
import re
import numpy as np
import pandas as pd

TEXT_COLUMNS = ["index", "x", "y", "z", "xHII", "xHeII", "xHeIII", "rate", "time", "T"]


def read_output(path, coords=True, fields=None):
    """Read one output. fields: optional list of columns to read (HDF5 reads only those, which is faster)."""
    if path.endswith(".txt"):
        d = pd.read_csv(path, sep=r"\s+", header=None, engine="c")
        d.columns = TEXT_COLUMNS[:d.shape[1]]
        d["xHI"] = 1.0 - d["xHII"]
        return d

    import h5py
    want = set(fields) if fields else None
    out = {}
    with h5py.File(path, "r") as f:
        out["index"] = f["Index"][:]
        n = len(out["index"])
        time = float(f.attrs["Time"])
        if want is None or want & {"xHI", "xHII"}:
            out["xHI"] = f["HI"][:].astype(np.float64)
            out["xHII"] = 1.0 - out["xHI"]
        if want is None or "xHeII" in want:
            out["xHeII"] = f["HeII"][:]
        if want is None or "xHeIII" in want:
            out["xHeIII"] = f["HeIII"][:]
        if want is None or "rate" in want:
            out["rate"] = f["IncomingPhotonRate"][:]
        if want is None or "T" in want:
            out["T"] = f["Temperature"][:]
        xyz = f["Coordinates"][:] if "Coordinates" in f else None
    if coords and (want is None or want & {"x", "y", "z"}):
        if xyz is None:
            first = os.path.join(os.path.dirname(path) or ".", "HIIfraction_000.hdf5")
            import h5py
            with h5py.File(first, "r") as f0:
                if not np.array_equal(f0["Index"][:], out["index"]):
                    raise ValueError(f"{first} has different cells from {path}")
                xyz = f0["Coordinates"][:]
        out["x"], out["y"], out["z"] = xyz[:, 0], xyz[:, 1], xyz[:, 2]
    out["time"] = np.full(n, time)
    return pd.DataFrame(out)


def list_outputs(directory):
    """All HIIfraction_NNN files in a directory (HDF5 preferred over text), sorted by output number."""
    files = glob.glob(os.path.join(directory, "HIIfraction_*.hdf5"))
    if not files:
        files = glob.glob(os.path.join(directory, "HIIfraction_*.txt"))
    number = lambda p: int(re.search(r"HIIfraction_(\d+)\.", os.path.basename(p)).group(1))
    return sorted(files, key=number)
