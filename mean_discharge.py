#!/usr/bin/env python3
"""
Add the long-term mean river discharge 'dis' to a CHyM static file.

The mean discharge of the static file is used by CHyM_cpl for the river
outlets given to the ocean (the largest mouths are kept as outlets, and the
outlet discharge sets the radius over which RegESM spreads the river water
on the ocean surface), and by both codes as the mean inflow of the dams and
lakes of the tables without one. hydro2chym.py cannot compute it: it comes
from a CHyM-roff simulation on the same static file, ideally a long one
(decades) with the same dams and irrigation of the coupled runs.

Usage:
  python3 mean_discharge.py STATIC 'OUTPUT_GLOB' OUT [--first Y] [--last Y]

  STATIC       static file of the simulation (chym_stk.nc of hydro2chym.py)
  OUTPUT_GLOB  CHyM-roff output files, quoted, e.g. 'output/med_??????????.nc'
               (the _qmax files are skipped)
  OUT          new static file: a copy of STATIC with 'dis' added (or
               replaced); OUT may be STATIC itself to change it in place
  --first, --last  years of the mean (default: all the records)

The mean is taken over all the records of the period, weighted by their
length (time_bnds), and is zero outside the river network. Only netCDF4 and
numpy are needed.
"""

import argparse
import glob
import os
import shutil
import sys
import numpy as np
from netCDF4 import Dataset, num2date


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("static")
    p.add_argument("outputs")
    p.add_argument("out")
    p.add_argument("--first", type=int, default=None)
    p.add_argument("--last", type=int, default=None)
    a = p.parse_args()

    files = sorted(f for f in glob.glob(a.outputs) if not f.endswith("_qmax.nc"))
    if not files:
        sys.exit(f"no output files match {a.outputs}")
    with Dataset(a.static) as s:
        shape = s["lon"].shape
    tot = np.zeros(shape, np.float64)
    wsum = 0.0
    used, y0, y1, first = 0, None, None, None
    for f in files:
        with Dataset(f) as d:
            t = d["time"]
            years = np.array([x.year for x in num2date(t[:], t.units,
                              getattr(t, "calendar", "standard"))])
            sel = np.ones(years.size, bool)
            if a.first is not None:
                sel &= years >= a.first
            if a.last is not None:
                sel &= years <= a.last
            if not sel.any():
                continue
            if d["dis"].shape[1:] != shape:
                sys.exit(f"{f}: grid {d['dis'].shape[1:]}, static {shape}")
            if "time_bnds" in d.variables:
                b = d["time_bnds"][:]
                w = np.asarray(b[:, 1] - b[:, 0], np.float64)
            else:
                w = np.ones(years.size)
            for n in np.flatnonzero(sel):
                q = np.ma.filled(d["dis"][n].astype(np.float64), 0.0)
                q[(q > 1.0e10) | (q < 0.0)] = 0.0
                tot += w[n] * q
                wsum += w[n]
            used += 1
            first = first or os.path.basename(f)
            y0 = years[sel].min() if y0 is None else min(y0, years[sel].min())
            y1 = years[sel].max() if y1 is None else max(y1, years[sel].max())
    if wsum == 0.0:
        sys.exit("no records in the period")
    mean = (tot / wsum).astype(np.float32)
    print(f"{used} files, {wsum:.0f} days, {y0}-{y1}; largest mean discharge "
          f"{mean.max():.1f} m3/s")

    if os.path.abspath(a.out) != os.path.abspath(a.static):
        shutil.copyfile(a.static, a.out)
    with Dataset(a.out, "a") as s:
        if "dis" in s.variables:
            v = s["dis"]
        else:
            dims = s["lon"].dimensions
            v = s.createVariable("dis", "f4", dims, zlib=True)
        v[:] = mean
        v.standard_name = "water_volume_transport_in_river_channel"
        v.long_name = "Long-term mean river discharge leaving the cell"
        v.units = "m3 s-1"
        v.coordinates = "lat lon"
        v.comment = (f"mean {y0}-{y1} of the CHyM-roff output "
                     f"{first} ... ({used} files), "
                     "made by mean_discharge.py; zero outside the network")
    print(f"wrote dis to {a.out}")


if __name__ == "__main__":
    main()
