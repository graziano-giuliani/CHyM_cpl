#!/usr/bin/env python3
"""
Ensemble datasets of irrigation water consumption from the ISIMIP water
sector (variable airruse, kg m-2 s-1, monthly, 0.5 degrees), for the
hindcast and the scenario runs of CHyM (input of isimip_irrigation.py).

Products, written in OUTDIR on the ISIMIP grid (or the --bbox part of it):

  hindcast   airruse_isimip3a_obsclim_histsoc_ensemble_monthly_Y0_Y1.nc
             ISIMIP3a, observed climate (reanalyses) and historical irrigated
             area: mean over models x climate forcings. The forcings end in
             different years (20crv3 2015, gswp3-w5e5 and 20crv3-w5e5 2019,
             20crv3-era5 2021): after the last year common to all members
             the mean of the members left is rescaled to the full ensemble,
             per cell and calendar month, over the 10 common years before.

  scenario   airruse_isimip3b_<ssp>_2015soc_ensemble_monthly_1850_2100.nc
             ISIMIP3b, climate of the CMIP6 GCMs: historical with histsoc
             (1850-2014), then the scenario with the irrigated area of 2015
             (2015soc-from-histsoc, the continuation of the historical runs,
             where it exists, otherwise 2015soc): mean over models x GCMs.
             Calibrated on the hindcast: each member is multiplied, per cell
             and calendar month, by hindcast / ISIMIP3b ensemble mean over
             --calibration (default 1991-2014), the factor kept in [0, 5];
             where the ISIMIP3b mean is ~0 the difference is added instead.
             Scenario and hindcast runs then have the same irrigation over
             the calibration period, and the scenario keeps the change of
             the GCM-driven models. The factor is written (calfac) to undo it.

  socio      airruse_isimip3b_<ssp>_<ssp>soc-<variant>_ensemble_monthly_1850_2100.nc
             As scenario, with the irrigated area changing with the scenario:
             only H08 has these runs (ssp*soc-adapt/-noadapt with the land
             use of IMAGE or MAgPIE), so the H08 change (GCM mean of the
             ssp*soc run minus the 2015soc run, same GCMs) is added to the
             scenario ensemble before the calibration.

Each file has airruse (ensemble mean), airruse_std (spread of the members),
nmember(time) and year(time), month(time) for isimip_irrigation.py.

The ISIMIP files are found under ROOT (any layout) by their names:
  <model>_<forcing>_obsclim_histsoc_default_airruse_global_monthly_Y0_Y1.nc
  <model>_<gcm>_w5e5_<experiment>_<soc>_default_airruse_global_monthly_Y0_Y1.nc
Download: https://data.isimip.org (CC0 1.0; please cite the dataset DOIs:
ISIMIP3a water global doi:10.48364/ISIMIP.398165, ISIMIP3b water global
doi:10.48364/ISIMIP.230418, in the version used).

Usage:
  python3 isimip_ensemble.py ROOT OUTDIR [--products hindcast,scenario,socio]
          [--ssp ssp126,ssp370,ssp585] [--calibration 1991 2014]
          [--bbox WEST EAST SOUTH NORTH] [--workers 8]
"""

import argparse
import glob
import os
import sys
import time
import warnings
from multiprocessing import Pool

import cftime
import numpy as np
from netCDF4 import Dataset, num2date

VAR = "airruse"
EPS = 1.0e-10          # kg m-2 s-1 (3 mm/yr): below this the ensemble is "zero"
MAXFAC = 5.0           # largest calibration factor
TUNITS = "days since 1850-01-01 00:00:00"
CAL = "proleptic_gregorian"
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:7.0f} s]", *a, flush=True)


# ------------------------------------------------------------------ files
class Member:
    """An ISIMIP run: one or more files covering consecutive years."""

    def __init__(self, label):
        self.label = label
        self.parts = []                 # (y0, y1, path)

    def add(self, y0, y1, path):
        self.parts.append((y0, y1, path))
        self.parts.sort()

    @property
    def years(self):
        return self.parts[0][0], self.parts[-1][1]

    def read(self, year, win):
        """The 12 months of a year, NaN where missing (ocean)."""
        for y0, y1, path in self.parts:
            if y0 <= year <= y1:
                with Dataset(path) as d:
                    k = (year - y0) * 12
                    j0, j1, i0, i1 = win
                    x = d[VAR][k:k + 12, j0:j1, i0:i1]
                return np.ma.filled(np.ma.masked_invalid(x).astype(np.float64), np.nan)
        raise ValueError(f"{self.label}: no {year}")


def find(root):
    """ISIMIP3a members {(model, forcing)} and ISIMIP3b runs
    {(model, gcm, experiment, soc)}."""
    a3, b3 = {}, {}
    for path in sorted(glob.glob(os.path.join(root, "**", f"*_{VAR}_global_monthly_*.nc"),
                                 recursive=True)):
        parts = os.path.basename(path)[:-3].split("_")
        pre = parts[:parts.index(VAR)]
        try:
            y0, y1 = int(parts[-2]), int(parts[-1])
        except ValueError:
            continue
        if len(pre) == 5 and pre[2] == "obsclim":
            # ISIMIP3a: model_forcing_obsclim_soc_sens
            if pre[3] == "histsoc" and pre[4] == "default":
                key = (pre[0], pre[1])
                a3.setdefault(key, Member("_".join(key))).add(y0, y1, path)
        elif len(pre) == 6 and pre[5] == "default":
            # ISIMIP3b: model_gcm_bias-adjustment_experiment_soc_sens
            key = (pre[0], pre[1], pre[3], pre[4])
            b3.setdefault(key, Member("_".join(key))).add(y0, y1, path)
    return a3, b3


def grid(path, bbox):
    with Dataset(path) as d:
        lat = np.asarray(d["lat"][:], float)
        lon = np.asarray(d["lon"][:], float)
    if bbox:
        w, e, s, n = bbox
        jj = np.flatnonzero((lat >= s) & (lat <= n))
        ii = np.flatnonzero((lon >= w) & (lon <= e))
        win = (jj[0], jj[-1] + 1, ii[0], ii[-1] + 1)
    else:
        win = (0, lat.size, 0, lon.size)
    return lat[win[0]:win[1]], lon[win[2]:win[3]], win


# ------------------------------------------------------------------ output
def create(path, lat, lon, title, history, comment):
    o = Dataset(path + ".part", "w")
    o.createDimension("time", None)
    o.createDimension("bnds", 2)
    o.createDimension("lat", lat.size)
    o.createDimension("lon", lon.size)
    v = o.createVariable("time", "f8", ("time",))
    v.standard_name, v.units, v.calendar, v.axis = "time", TUNITS, CAL, "T"
    v.bounds = "time_bnds"
    o.createVariable("time_bnds", "f8", ("time", "bnds"))
    for name, x, units, axis in (("lat", lat, "degrees_north", "Y"),
                                 ("lon", lon, "degrees_east", "X")):
        v = o.createVariable(name, "f8", (name,))
        v.standard_name = {"lat": "latitude", "lon": "longitude"}[name]
        v.units, v.axis = units, axis
        v[:] = x
    for name in ("year", "month", "nmember"):
        o.createVariable(name, "i4", ("time",))
    o["nmember"].long_name = "number of ensemble members"
    for name, long in ((VAR, "Actual Irrigation Water Consumption, ensemble mean"),
                       (VAR + "_std", "Actual Irrigation Water Consumption, "
                                      "standard deviation of the members")):
        v = o.createVariable(name, "f4", ("time", "lat", "lon"), zlib=True,
                             complevel=4, chunksizes=(1, lat.size, lon.size),
                             fill_value=np.float32(1.0e20), significant_digits=4)
        v.long_name, v.units = long, "kg m-2 s-1"
    o.Conventions = "CF-1.8"
    o.title = title
    o.source = ("ISIMIP3a/ISIMIP3b global water sector simulations, variable "
                f"{VAR}, https://data.isimip.org (CC0 1.0)")
    o.references = ("ISIMIP3a Simulation Data from the Global Water Sector, "
                    "doi:10.48364/ISIMIP.398165; ISIMIP3b Simulation Data from "
                    "the Global Water Sector, doi:10.48364/ISIMIP.230418")
    o.comment = comment
    o.history = time.strftime("%Y-%m-%d %H:%M ") + history
    return o


def put_month(o, n, year, month, mean, std, nmem):
    t0 = cftime.datetime(year, month, 1, calendar=CAL)
    t1 = cftime.datetime(year + month // 12, month % 12 + 1, 1, calendar=CAL)
    o["time"][n] = cftime.date2num(t0, TUNITS, CAL)
    o["time_bnds"][n, :] = [cftime.date2num(t0, TUNITS, CAL),
                            cftime.date2num(t1, TUNITS, CAL)]
    o["year"][n], o["month"][n], o["nmember"][n] = year, month, nmem
    o[VAR][n] = np.where(np.isfinite(mean), mean, 1.0e20).astype(np.float32)
    o[VAR + "_std"][n] = np.where(np.isfinite(std), std, 1.0e20).astype(np.float32)


def finish(o, path):
    o.close()
    os.replace(path + ".part", path)
    log("written", path)


# ------------------------------------------------------------------ helpers
def ens(stack):
    """Mean and standard deviation over the members (axis 0), NaN-aware."""
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        n = np.sum(np.isfinite(stack), axis=0)
        mean = np.where(n > 0, np.nansum(stack, axis=0) / np.maximum(n, 1), np.nan)
        dev = np.where(np.isfinite(stack), stack - mean, 0.0)
        std = np.where(n > 0, np.sqrt(np.sum(dev ** 2, axis=0) / np.maximum(n, 1)), np.nan)
    return mean, std


def climatology(members, years, win):
    """Monthly climatology (12, lat, lon) of each member over years."""
    out = []
    for m in members:
        acc = None
        for y in years:
            x = m.read(y, win)
            acc = x if acc is None else acc + x
        out.append(acc / len(years))
    return np.array(out)


def factor(target, base):
    """Calibration base -> target: (multiplicative factor, additive term)."""
    with np.errstate(invalid="ignore", divide="ignore"):
        fac = np.where(base > EPS, target / base, 1.0)
    fac = np.clip(np.where(np.isfinite(fac), fac, 1.0), 0.0, MAXFAC)
    add = np.where(base > EPS, 0.0, np.nan_to_num(target - base))
    return fac, add


# ------------------------------------------------------------------ products
def hindcast(a3, outdir, win, lat, lon, history):
    members = sorted(a3.values(), key=lambda m: m.label)
    if not members:
        sys.exit("no ISIMIP3a obsclim histsoc default files found")
    first = max(m.years[0] for m in members)
    common = min(m.years[1] for m in members)
    last = max(m.years[1] for m in members)
    ref = list(range(common - 9, common + 1))
    log(f"hindcast: {len(members)} members, {first}-{last}, all members to "
        f"{common}, rescaling reference {ref[0]}-{ref[-1]}")
    for m in members:
        log(f"    {m.label} {m.years[0]}-{m.years[1]}")
    clim = climatology(members, ref, win) if last > common else None
    path = os.path.join(outdir, f"{VAR}_isimip3a_obsclim_histsoc_ensemble_monthly_"
                                f"{first}_{last}.nc")
    o = create(path, lat, lon, "Irrigation water consumption, ISIMIP3a obsclim "
               "histsoc ensemble", history,
               f"mean over models x climate forcings ({', '.join(m.label for m in members)}); "
               f"after {common} the members left are rescaled to the full "
               f"ensemble (per cell and calendar month, {ref[0]}-{ref[-1]})")
    o.members = " ".join(m.label for m in members)
    n = 0
    for y in range(first, last + 1):
        have = [k for k, m in enumerate(members) if m.years[0] <= y <= m.years[1]]
        stack = np.array([members[k].read(y, win) for k in have])
        mean, std = ens(stack)
        if len(have) < len(members):
            full, _ = ens(clim)
            part, _ = ens(clim[have])
            fac, add = factor(full, part)
            mean = np.maximum(mean * fac + add, 0.0)
            std = std * fac
        for mo in range(12):
            put_month(o, n, y, mo + 1, mean[mo], std[mo], len(have))
            n += 1
        if y % 20 == 0:
            log(f"    hindcast {y}")
    finish(o, path)
    return path


def scenario_members(b3, ssp):
    """(model, gcm) -> (historical, scenario) members, 2015soc."""
    out = {}
    for (model, gcm, exp, soc), hist in b3.items():
        if exp != "historical" or soc != "histsoc":
            continue
        fut = b3.get((model, gcm, ssp, "2015soc-from-histsoc")) or \
            b3.get((model, gcm, ssp, "2015soc"))
        if fut:
            out[(model, gcm)] = (hist, fut)
    return dict(sorted(out.items()))


def scenario(job):
    (ssp, soc, b3, outdir, win, lat, lon, history, calib, hpath) = job
    pairs = scenario_members(b3, ssp)
    if not pairs:
        log(f"{ssp}: no members")
        return None
    delta = []
    if soc != "2015soc":                           # H08 socio-economic runs
        for (model, gcm) in pairs:
            var = b3.get((model, gcm, ssp, soc))
            fix = b3.get((model, gcm, ssp, "2015soc"))
            if var and fix:
                delta.append((var, fix))
        if not delta:
            log(f"{ssp} {soc}: no runs")
            return None
    y_first = max(h.years[0] for h, _ in pairs.values())
    y_last = min(f.years[1] for _, f in pairs.values())
    y_split = min(f.years[0] for _, f in pairs.values())
    labels = [f"{m}_{g}" for (m, g) in pairs]
    log(f"{ssp} {soc}: {len(pairs)} members, {y_first}-{y_last}" +
        (f", {soc} change from {len(delta)} H08 runs" if delta else ""))

    # calibration on the hindcast
    fac = add = None
    if hpath:
        cal = list(range(calib[0], calib[1] + 1))
        with Dataset(hpath) as h:
            hy, hm = h["year"][:], h["month"][:]
            tgt = np.zeros((12,) + (lat.size, lon.size))
            for mo in range(12):
                k = np.flatnonzero((hm == mo + 1) & np.isin(hy, cal))
                x = np.ma.filled(np.ma.masked_greater(h[VAR][k], 1e19), np.nan)
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    tgt[mo] = np.nanmean(x, axis=0) if len(k) else np.nan
        base, _ = ens(climatology([h for h, _ in pairs.values()], cal, win))
        fac, add = factor(np.nan_to_num(tgt), np.nan_to_num(base))

    soc_name = soc
    path = os.path.join(outdir, f"{VAR}_isimip3b_{ssp}_{soc_name}_ensemble_monthly_"
                                f"{y_first}_{y_last}.nc")
    comment = (f"mean over models x GCMs ({', '.join(labels)}): historical histsoc "
               f"to {y_split - 1}, then {ssp} with the irrigated area of 2015 "
               "(2015soc-from-histsoc where available, otherwise 2015soc)")
    if delta:
        comment += (f"; plus the change of the H08 {soc} runs with respect to "
                    f"H08 2015soc (mean over {len(delta)} GCMs)")
    if hpath:
        comment += (f"; calibrated on {os.path.basename(hpath)} over "
                    f"{calib[0]}-{calib[1]} (calfac, caladd: airruse = "
                    "max(raw * calfac + caladd, 0) per calendar month)")
    o = create(path, lat, lon, f"Irrigation water consumption, ISIMIP3b {ssp} "
               f"{soc_name} ensemble", history, comment)
    o.members = " ".join(labels)
    if hpath:
        o.createDimension("calmonth", 12)
        for name, x, long in (("calfac", fac, "calibration factor"),
                              ("caladd", add, "calibration additive term")):
            v = o.createVariable(name, "f4", ("calmonth", "lat", "lon"), zlib=True)
            v.long_name = long
            v.units = "1" if name == "calfac" else "kg m-2 s-1"
            v[:] = x.astype(np.float32)
    n = 0
    for y in range(y_first, y_last + 1):
        stack = np.array([(h if y < f.years[0] else f).read(y, win)
                          for h, f in pairs.values()])
        if delta and y >= y_split:
            dv = np.mean([v.read(y, win) - x.read(y, win) for v, x in delta], axis=0)
            stack = stack + np.nan_to_num(dv)
        if fac is not None:
            stack = np.maximum(stack * fac + add, 0.0)
        mean, std = ens(stack)
        for mo in range(12):
            put_month(o, n, y, mo + 1, mean[mo], std[mo], len(pairs))
            n += 1
        if y % 50 == 0:
            log(f"    {ssp} {soc} {y}")
    finish(o, path)
    return path


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("root", help="directory with the ISIMIP files (any layout)")
    ap.add_argument("outdir")
    ap.add_argument("--products", default="hindcast,scenario,socio")
    ap.add_argument("--ssp", default="ssp126,ssp370,ssp585")
    ap.add_argument("--calibration", nargs=2, type=int, default=(1991, 2014),
                    metavar=("FIRST", "LAST"))
    ap.add_argument("--no-calibration", action="store_true")
    ap.add_argument("--bbox", nargs=4, type=float,
                    metavar=("WEST", "EAST", "SOUTH", "NORTH"))
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    products = set(a.products.split(","))
    ssps = a.ssp.split(",")
    os.makedirs(a.outdir, exist_ok=True)
    history = " ".join(sys.argv)

    a3, b3 = find(a.root)
    log(f"found {len(a3)} ISIMIP3a members, {len(b3)} ISIMIP3b runs")
    anyfile = next(iter(a3.values() or b3.values())).parts[0][2]
    lat, lon, win = grid(anyfile, a.bbox)

    hpath = None
    if not a.no_calibration and ("hindcast" in products or
                                 products & {"scenario", "socio"}):
        done = glob.glob(os.path.join(a.outdir, f"{VAR}_isimip3a_obsclim_histsoc_"
                                                "ensemble_monthly_*.nc"))
        if "hindcast" in products or not done:
            hpath = hindcast(a3, a.outdir, win, lat, lon, history)
        else:
            hpath = done[0]
            log(f"calibration on the existing {hpath}")
    elif "hindcast" in products:
        hindcast(a3, a.outdir, win, lat, lon, history)

    jobs = []
    for ssp in ssps:
        if "scenario" in products:
            jobs.append((ssp, "2015soc"))
        if "socio" in products:
            socs = sorted({k[3] for k in b3 if k[2] == ssp and k[3].startswith(ssp + "soc")})
            jobs += [(ssp, s) for s in socs]
    args = [(ssp, soc, b3, a.outdir, win, lat, lon, history,
             a.calibration, hpath) for ssp, soc in jobs]
    if args:
        with Pool(min(a.workers, len(args))) as p:
            for path in p.imap_unordered(scenario, args):
                pass
    log("done")


if __name__ == "__main__":
    main()
