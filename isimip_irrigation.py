#!/usr/bin/env python3
"""
Monthly irrigation water consumption on the CHyM grid, from the ISIMIP
water sector output (variable airruse, "actual irrigation water
consumption", kg m-2 s-1 on the 0.5 degree ISIMIP grid).

The consumption, not the withdrawal: the return flows of the irrigation go
back to the rivers, so the routing loses only the water evaporated by the
crops.

Input: an ensemble product of isimip_ensemble.py (one file):
  hindcast runs (reanalysis forcing), ISIMIP3a observed climate:
    airruse_isimip3a_obsclim_histsoc_ensemble_monthly_1901_2021.nc
  scenario runs, ISIMIP3b historical + scenario, calibrated on the hindcast:
    airruse_isimip3b_<ssp>_2015soc_ensemble_monthly_1850_2100.nc
    (irrigated area of 2015), or the H08 sensitivity with the irrigated area
    of the scenario: airruse_isimip3b_<ssp>_<ssp>soc-<variant>_ensemble_...
Raw ISIMIP files can also be given: the mean of those files over their
common months is written (the models differ by a factor of two: ISIMIP3a
obsclim histsoc, 2001-2010, H08 1490, LPJmL 790, MIROC-INTEG-LAND 1560
km3/yr over the globe). Use --years: a 1850-2100 product on a fine grid is
large.

The volume of each 0.5 degree cell (airruse times the cell area) is shared
among the routed CHyM land cells whose centre falls in it, in proportion to
their area, so the total is conserved on any CHyM grid (regular or
curvilinear). The volume of the 0.5 degree cells with no routed CHyM cell
(coast, outside the basins) is reported and lost.

The demand of a cell is then moved to its supply cell, the routed cell with
the largest upstream area within --supply-km (default 25 km): on a 0.05
degree grid most irrigated cells hold little river water of their own, and
the irrigation draws from the main rivers, canals and reservoirs nearby.

No irrigation is given to the basins of the prescribed rivers of the
experiment configuration (--config; their discharge at the sea is given and
already net of the irrigation, e.g. the Nile: outlets and delta boxes), nor
to irrigation: exclude_basins / exclude_boxes of the configuration.

Output: irr(time, lat, lon), m3/s of consumption of each cell, with the
integer variables year(time) and month(time). The model takes it from the
river storage of the cell, times the namelist factor irrfrac (the share
taken from the rivers rather than the groundwater); years outside the file
use the same month of the nearest year.

Usage:
  python3 isimip_irrigation.py chym_stk.nc irrigation.nc AIRRUSE_FILE [...]
          [--config ../experiments/med.yaml] [--years 1960 2021]
          [--supply-km 25] [--no-exclude]
"""

import argparse
import os
import sys

import numpy as np
from netCDF4 import Dataset, num2date

import chym_config

OCEAN = 15
IR = np.array([-1, 0, 1, 1, 1, 0, -1, -1, 0])
JR = np.array([1, 1, 1, 0, -1, -1, -1, 0, 0])
ERAD = 6371.0e3


def gc_km(la1, lo1, la2, lo2):
    p1, p2 = np.radians(la1), np.radians(la2)
    a = (np.sin((p2 - p1) / 2) ** 2 +
         np.cos(p1) * np.cos(p2) * np.sin(np.radians(lo2 - lo1) / 2) ** 2)
    return 2 * ERAD / 1e3 * np.arcsin(np.sqrt(np.minimum(a, 1.0)))


def outlets(fdm, lus):
    """Flat index of the last land cell of the path of every cell."""
    ny, nx = fdm.shape
    nxt = np.full(ny * nx, -1, np.int64)
    jj, ii = np.nonzero((fdm >= 1) & (fdm <= 8) & (lus != OCEAN))
    f = fdm[jj, ii] - 1
    j2, i2 = jj + JR[f], ii + IR[f]
    ok = (j2 >= 0) & (j2 < ny) & (i2 >= 0) & (i2 < nx)
    land = np.zeros_like(ok)
    land[ok] = lus[j2[ok], i2[ok]] != OCEAN
    nxt[(jj * nx + ii)[land]] = (j2 * nx + i2)[land]
    p = np.where(nxt >= 0, nxt, np.arange(ny * nx))
    for _ in range(64):                   # pointer doubling
        q = p[p]
        if np.array_equal(q, p):
            break
        p = q
    return p.reshape(ny, nx)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("stk")
    ap.add_argument("out")
    ap.add_argument("files", nargs="+", help="ISIMIP airruse files (ensemble)")
    ap.add_argument("--years", nargs=2, type=int, metavar=("FIRST", "LAST"))
    chym_config.add_argument(ap)
    ap.add_argument("--supply-km", type=float, default=None,
                    help="the demand of a cell is taken from the routed cell with "
                         "the largest upstream area within this distance "
                         "(default: irrigation: supply_km of the configuration, "
                         "25 km; 0: from the cell itself)")
    ap.add_argument("--no-exclude", action="store_true",
                    help="irrigation also in the basins of the prescribed rivers "
                         "and in the excluded areas of the configuration")
    a = ap.parse_args()
    exp = chym_config.Experiment(a.config)
    ic = exp["irrigation"]
    if a.supply_km is None:
        a.supply_km = float(ic["supply_km"])
    basins = exp.prescribed_outlets() + [
        (name, float(lo), float(la), 30.0)
        for name, (lo, la) in ic["exclude_basins"].items()]
    boxes = exp.prescribed_boxes() + [
        (name, *map(float, b)) for name, b in ic["exclude_boxes"].items()]

    with Dataset(a.stk) as s:
        lon = np.asarray(s["lon"][:], float)
        lat = np.asarray(s["lat"][:], float)
        lus = np.asarray(s["lus"][:])
        fdm = np.asarray(s["fdm"][:])
        area = np.asarray(s["aer"][:], float)          # km2
        upa = area + np.asarray(s["dra"][:], float)     # upstream area, km2
    if lon.ndim == 1:
        lon, lat = np.meshgrid(lon, lat)
    lon = (lon + 180.0) % 360.0 - 180.0
    ny, nx = fdm.shape
    routed = (lus != OCEAN) & (fdm >= 1) & (fdm <= 8)
    inner = np.zeros_like(routed)
    inner[1:-1, 1:-1] = True
    routed &= inner

    if not a.no_exclude and (basins or boxes):
        out = outlets(fdm, lus)
        for label, elo, ela, rad in basins:
            near = gc_km(ela, elo, lat, lon) <= rad
            ids = np.unique(out[near & routed])
            basin = np.isin(out, ids) & routed
            if basin.any():
                print(f"no irrigation in the basin of {label}: "
                      f"{basin.sum()} cells, {area[basin].sum():.0f} km2")
                routed &= ~basin
        for label, lo0, lo1, la0, la1 in boxes:
            box = (lon >= lo0) & (lon <= lo1) & (lat >= la0) & (lat <= la1) & routed
            if box.any():
                print(f"no irrigation in the box of {label}: "
                      f"{box.sum()} cells, {area[box].sum():.0f} km2")
                routed &= ~box

    # Supply cell of every routed cell: the routed cell with the largest
    # upstream area within --supply-km (the main river, or a dam on it,
    # standing for the canals); 0 = the cell itself.
    flat = np.flatnonzero(routed)
    sup = flat.copy()
    if a.supply_km > 0:
        from scipy.spatial import cKDTree
        cl, sl = np.cos(np.radians(lat.ravel()[flat])), np.sin(np.radians(lat.ravel()[flat]))
        xyz = np.c_[cl * np.cos(np.radians(lon.ravel()[flat])),
                    cl * np.sin(np.radians(lon.ravel()[flat])), sl]
        tree = cKDTree(xyz)
        u = upa.ravel()[flat]
        for n, nb in enumerate(tree.query_ball_point(xyz, a.supply_km * 1e3 / ERAD)):
            sup[n] = flat[nb[int(np.argmax(u[nb]))]]
        print(f"supply cells within {a.supply_km:.0f} km: {np.unique(sup).size} "
              f"for {flat.size} routed cells")

    # ISIMIP cell of every CHyM cell centre
    with Dataset(a.files[0]) as d:
        slat = np.asarray(d["lat"][:], float)
        slon = np.asarray(d["lon"][:], float)
    dla, dlo = slat[1] - slat[0], slon[1] - slon[0]
    js = np.floor((lat - (slat[0] - dla / 2)) / dla).astype(int)
    iz = np.floor((lon - (slon[0] - dlo / 2)) / dlo).astype(int)
    js = np.clip(js, 0, slat.size - 1)
    iz = np.clip(iz, 0, slon.size - 1)
    src = js * slon.size + iz                           # flat ISIMIP index
    # share of each routed CHyM cell in the volume of its ISIMIP cell
    w = np.where(routed, area, 0.0)
    tot = np.bincount(src.ravel(), w.ravel(), minlength=slat.size * slon.size)
    share = np.where(routed, w / np.maximum(tot[src], 1e-30), 0.0)
    # area (m2) of the ISIMIP cells
    sarea = (ERAD ** 2 * np.radians(abs(dlo)) *
             np.abs(np.sin(np.radians(slat + dla / 2)) -
                    np.sin(np.radians(slat - dla / 2))))
    # ISIMIP cells overlapping the grid, to report the volume lost
    j0, j1 = js.min(), js.max() + 1
    i0, i1 = iz.min(), iz.max() + 1
    covered = (tot > 0).reshape(slat.size, slon.size)[j0:j1, i0:i1]
    inside = np.zeros((slat.size, slon.size), bool)
    inside[js.ravel(), iz.ravel()] = True
    inside = inside[j0:j1, i0:i1]

    # common months of the files
    series = []
    for f in a.files:
        with Dataset(f) as d:
            t = d["time"]
            dates = num2date(t[:], t.units, getattr(t, "calendar", "standard"))
            series.append({(x.year, x.month): k for k, x in enumerate(dates)})
    months = sorted(set.intersection(*[set(s) for s in series]))
    if a.years:
        months = [m for m in months if a.years[0] <= m[0] <= a.years[1]]
    if not months:
        sys.exit("no common months in the files (and --years)")
    print(f"{len(a.files)} files, {len(months)} months "
          f"{months[0][0]}-{months[0][1]:02d} to {months[-1][0]}-{months[-1][1]:02d}")

    srcs = [Dataset(f) for f in a.files]
    with Dataset(a.out, "w") as o:
        o.createDimension("time", None)
        o.createDimension("lat", ny)
        o.createDimension("lon", nx)
        vy = o.createVariable("year", "i4", ("time",))
        vm = o.createVariable("month", "i4", ("time",))
        vi = o.createVariable("irr", "f4", ("time", "lat", "lon"), zlib=True,
                              complevel=4, chunksizes=(1, ny, nx))
        vi.long_name = "irrigation water consumption of the cell"
        vi.units = "m3 s-1"
        o.title = "CHyM irrigation water consumption (ISIMIP airruse)"
        o.source = " ".join(os.path.basename(f) for f in a.files)
        o.method = ("ensemble mean of airruse; the volume of each ISIMIP cell is "
                    "shared among the routed CHyM cells whose centre falls in it")
        o.static_file = os.path.basename(a.stk)
        o.supply_km = a.supply_km
        o.experiment = exp.name
        if not a.no_exclude and (basins or boxes):
            o.no_irrigation = "; ".join(sorted({b[0].split(" (")[0] for b in basins + boxes}))
        o.history = " ".join(sys.argv)
        lost_tot = all_tot = 0.0
        yearly = {}
        for n, (y, m) in enumerate(months):
            v = np.zeros((j1 - j0, i1 - i0))
            for s, d in zip(series, srcs):
                x = d["airruse"][s[(y, m)], j0:j1, i0:i1]
                v += np.ma.filled(np.ma.masked_invalid(x), 0.0)
            v /= len(srcs)
            vol = np.maximum(v, 0.0) * sarea[j0:j1, None] / 1000.0   # m3/s
            full = np.zeros((slat.size, slon.size))
            full[j0:j1, i0:i1] = vol
            cell = full.ravel()[src.ravel()[flat]] * share.ravel()[flat]
            irr = np.bincount(sup, cell, minlength=ny * nx).reshape(ny, nx)
            irr = irr.astype(np.float32)
            vy[n], vm[n], vi[n] = y, m, irr
            all_tot += vol[inside].sum()
            lost_tot += vol[inside & ~covered].sum()
            yearly[y] = yearly.get(y, 0.0) + irr.sum() / 12.0
    for d in srcs:
        d.close()
    print(f"written {a.out}; ISIMIP volume over the grid not irrigated here (other seas, sinks, coast, excluded areas): "
          f"{100 * lost_tot / max(all_tot, 1e-30):.1f}%")
    ys = sorted(yearly)
    for y in ys[:: max(1, len(ys) // 8)] + [ys[-1]]:
        print(f"  {y}: {yearly[y] * 365.25 * 86400 / 1e9:6.1f} km3/yr on the routed cells")


if __name__ == "__main__":
    main()
