#!/usr/bin/env python3
"""Collect a run's text snapshot files into two compressed NetCDF4 files.

    python gcm2netcdf.py [RUNDIR] [--delete] [--fort7 PATH]

RUNDIR (default: the current directory) holds the model output:
  last-orbit series  fort.26xx (3-D), fort.50xx (p*), fort.64xx (TOA fluxes)
                     -> snapshots_orbit.nc
  whole-run series   fort.27xx (3-D), fort.70xx (p*), fort.90xx (TOA fluxes)
                     -> snapshots_run.nc
Each NetCDF file has dimensions (time, lev, lat, lon) and is float32 with
zlib compression, roughly 5-10x smaller than the text.

Every value is checked after writing (read back and compared with what
was parsed). With --delete the numbered text files are removed, but
only once both NetCDF files are written and checked; fort.26, fort.50
and fort.64 (the latest snapshot) are always kept.

fort.7 (default RUNDIR/fort.7) supplies P0 and OOM_IN, for the sigma
levels and the surface pressure in Pa; without it the levels are
indices and p* is stored as p*/P0 - 1, as the model writes it.

Open the result with xarray: xr.open_dataset('snapshots_run.nc'); the
time coordinate is the model day, e.g. ds.sel(time=9.9, method='nearest').
"""
import argparse
import glob
import os
import re
import sys

import numpy as np

try:
    import netCDF4
except ImportError:
    sys.exit("gcm2netcdf.py needs the netCDF4 module "
             "(e.g. 'pip install --user netCDF4'); nothing was changed.")

# Pre-2026 output wrote exponents below -99 without the E ("0.32206-314").
_BAD_EXP = re.compile(r"(?<=\d)([+-]\d{3})(?=\s|$)")


def read_snapshot(path):
    """Parse one text snapshot: header ints, data rows, (day, sslon, sslat)."""
    with open(path) as f:
        text = f.read()
    lines = text.split("\n")
    header = [int(x) for x in lines[0].split()]
    i = text.find("OUTPUTS FOR DAY")
    if i < 0:
        raise ValueError(f"{path}: no 'OUTPUTS FOR DAY' footer (incomplete file?)")
    footer = text[i:]
    nums = re.findall(r"[-+]?\d+\.?\d*(?:[Ee][-+]?\d+)?", footer)
    day, sslon, sslat = (float(x) for x in nums[:3])
    body = text[len(lines[0]) + 1:i]
    body = _BAD_EXP.sub(r"E\1", body)
    ncol = len(body.split("\n", 1)[0].split())
    data = np.array(body.split(), dtype=float).reshape(-1, ncol)
    return header, data, (day, sslon, sslat)


def read_fort7(path):
    """P0 (Pa) and OOM_IN from fort.7, or None for any not found."""
    if not path or not os.path.exists(path):
        return None, None
    with open(path) as f:
        text = f.read()

    def grab(name):
        m = re.search(rf"^\s*{name}\s*=\s*([-+0-9.EeDd]+)", text,
                      re.IGNORECASE | re.MULTILINE)
        return float(m.group(1).replace("D", "E").replace("d", "e")) if m else None

    return grab("P0"), grab("OOM_IN")


def numbered(rundir, base, span):
    """{offset: path} for the files fort.<base+offset>, 0 <= offset < span."""
    out = {}
    for p in glob.glob(os.path.join(rundir, "fort.[0-9]*")):
        tail = os.path.basename(p).split(".", 1)[1]
        if tail.isdigit() and base <= int(tail) < base + span:
            out[int(tail) - base] = p
    return out


def grid_index(data, lats, lons):
    """Row -> (lat, lon) indices for a snapshot whose first columns are lon, lat."""
    ilon = np.searchsorted(lons, data[:, 0])
    ilat = np.searchsorted(lats, data[:, 1])
    if not (np.allclose(lons[ilon], data[:, 0]) and np.allclose(lats[ilat], data[:, 1])):
        raise ValueError("snapshot grid does not match the first snapshot")
    return ilat, ilon


def convert(rundir, series, outname, p0, oom):
    """Write one series; return the text files it covered (all checked)."""
    base3d, base2d, basefx, span = series
    by3d = numbered(rundir, base3d, span)
    if not by3d:
        return []
    files2d = numbered(rundir, base2d, span)
    filesfx = numbered(rundir, basefx, span)
    offsets = sorted(by3d)
    files3d = [by3d[k] for k in offsets]

    header, data, _ = read_snapshot(files3d[0])
    nlat, nlon, nl = header
    ncol = data.shape[1]
    ndye = ncol - 7
    if ndye < 0 or data.shape[0] != nlat * nlon * nl:
        raise ValueError(f"{files3d[0]}: unexpected layout {data.shape}")
    lons = np.unique(data[:, 0])
    lats = np.unique(data[:, 1])
    fields = [("u", "m s-1", "eastward wind"),
              ("v", "m s-1", "northward wind"),
              ("T", "K", "temperature")]
    fields += [(f"dye{k}", "1", f"dye tracer {k + 2} (units of deep abundance)")
               for k in range(ndye)]
    fields += [("w", "m s-1", "vertical velocity (positive up)")]

    path = os.path.join(rundir, outname)
    nc = netCDF4.Dataset(path, "w", format="NETCDF4")
    nc.source = "RM-GCM text snapshots, converted by gcm2netcdf.py"
    nc.createDimension("time", None)
    nc.createDimension("lev", nl)
    nc.createDimension("lat", nlat)
    nc.createDimension("lon", nlon)
    v = nc.createVariable("lat", "f8", ("lat",)); v[:] = lats; v.units = "degrees_north"
    v = nc.createVariable("lon", "f8", ("lon",)); v[:] = lons; v.units = "degrees_east"
    lev = nc.createVariable("lev", "i4", ("lev",)); lev[:] = np.arange(1, nl + 1)
    lev.long_name = "model level, 1 = top"
    if oom is not None and oom != 0.0:
        sig = 10.0 ** (-oom * (nl - np.arange(1, nl + 1) + 0.5) / nl)
        v = nc.createVariable("sigma", "f8", ("lev",)); v[:] = sig
        v.long_name = "sigma = p / p*, so p = sigma * ps"
    tday = nc.createVariable("time", "f8", ("time",))
    tday.units = "days"
    tday.long_name = "model day"
    tlon = nc.createVariable("substellar_lon", "f8", ("time",)); tlon.units = "degrees_east"
    tlat = nc.createVariable("substellar_lat", "f8", ("time",)); tlat.units = "degrees_north"
    tsrc = nc.createVariable("source_file", str, ("time",))

    def mk(name, units, long_name, dims):
        var = nc.createVariable(name, "f4", dims, zlib=True, complevel=4, shuffle=True,
                                chunksizes=tuple(1 if d == "time" else len(nc.dimensions[d])
                                                 for d in dims))
        var.units = units
        var.long_name = long_name
        return var

    var3d = {n: mk(n, u, ln, ("time", "lev", "lat", "lon")) for n, u, ln in fields}
    if p0 is not None:
        vps = mk("ps", "Pa", "surface pressure p*", ("time", "lat", "lon"))
    else:
        vps = mk("ps_over_p0_minus_1", "1", "p*/P0 - 1 (P0 not found in fort.7)",
                 ("time", "lat", "lon"))
    vfx = {n: mk(n, "W m-2", ln, ("time", "lat", "lon")) for n, ln in
           [("olr", "outgoing longwave flux at TOA"),
            ("sw_down_toa", "downward shortwave flux at TOA"),
            ("sw_up_toa", "upward shortwave flux at TOA")]}

    covered = []
    for t, (off, p3) in enumerate(zip(offsets, files3d)):
        header, data, (day, sslon, sslat) = read_snapshot(p3)
        if header != [nlat, nlon, nl] or data.shape[1] != ncol:
            raise ValueError(f"{p3}: grid or columns differ from {files3d[0]}")
        ilat, ilon = grid_index(data, lats, lons)
        ilev = data[:, 2].astype(int) - 1
        tday[t], tlon[t], tlat[t], tsrc[t] = day, sslon, sslat, os.path.basename(p3)
        for k, (name, _, _) in enumerate(fields):
            arr = np.full((nl, nlat, nlon), np.nan, dtype=np.float32)
            arr[ilev, ilat, ilon] = data[:, 3 + k]
            var3d[name][t] = arr
            check(var3d[name][t], arr, p3, name)
        covered.append(p3)

        # The matching 2-D files have the same offset in their series.
        p2 = files2d.get(off)
        if p2:
            _, d2, _ = read_snapshot(p2)
            jl, il = grid_index(d2, lats, lons)
            arr = np.full((nlat, nlon), np.nan, dtype=np.float32)
            arr[jl, il] = p0 * (1.0 + d2[:, 2]) if p0 is not None else d2[:, 2]
            vps[t] = arr
            check(vps[t], arr, p2, vps.name)
            covered.append(p2)
        pf = filesfx.get(off)
        if pf:
            _, df, _ = read_snapshot(pf)
            jl, il = grid_index(df, lats, lons)
            for k, name in enumerate(["olr", "sw_down_toa", "sw_up_toa"]):
                arr = np.full((nlat, nlon), np.nan, dtype=np.float32)
                arr[jl, il] = df[:, 2 + k]
                vfx[name][t] = arr
                check(vfx[name][t], arr, pf, name)
            covered.append(pf)
    nc.close()
    print(f"{outname}: {len(files3d)} snapshots from {len(covered)} files, "
          f"{os.path.getsize(path) / 1e6:.1f} MB "
          f"(text {sum(os.path.getsize(p) for p in covered) / 1e6:.1f} MB)")
    return covered


def check(stored, expected, path, name):
    """Stop unless what was written reads back exactly (as float32)."""
    got = np.ma.filled(stored, np.nan)
    if not np.array_equal(got, expected, equal_nan=True):
        raise ValueError(f"{path}: {name} did not read back correctly")
    if np.isnan(expected).any():
        raise ValueError(f"{path}: {name} has grid points the snapshot did not fill")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("rundir", nargs="?", default=".")
    ap.add_argument("--delete", action="store_true",
                    help="remove the numbered text files after a checked conversion")
    ap.add_argument("--fort7", default=None, help="fort.7 for P0 and OOM_IN")
    a = ap.parse_args()
    p0, oom = read_fort7(a.fort7 or os.path.join(a.rundir, "fort.7"))
    covered = []
    # (3-D, p*, TOA-flux unit bases, units per series): the last-orbit
    # series has at most 100 files, the whole-run one NSNAPRUN+1 <= 2001.
    for series, name in [((2600, 5000, 6400, 100), "snapshots_orbit.nc"),
                         ((2700, 7000, 9000, 2001), "snapshots_run.nc")]:
        covered += convert(a.rundir, series, name, p0, oom)
    if not covered:
        print("no snapshot files found in", a.rundir)
    elif a.delete:
        for p in covered:
            os.remove(p)
        print(f"removed {len(covered)} text files")


if __name__ == "__main__":
    main()
