#!/usr/bin/env python3
"""
Build the CHyM reservoir table (reservoirs.txt) from the Global Dam Watch
barrier database (GDW_barriers_v1_0, CSV text export).

For every GDW dam with at least MIN_CAP_MCM of storage:
  * the dam is placed on a CHyM cell: the routed land cell within 25 km
    minimising |log(CHyM upstream area / GDW catchment area)| + DIST_W * km,
    i.e. the best area match, nearer cells preferred on near-ties. The
    upa_km2 column then holds that cell's CHyM upstream area (the GDW value
    is kept in the comment), so mod_reservoir picks exactly the same cell;
  * the cell is followed downstream; only dams draining to the coupled seas
    (msk = 1 of the static file) are kept;
  * if two dams fall on the same CHyM cell, the larger one is kept;
  * dams in the basins of reservoirs: exclude of the configuration are
    written commented out (unless named in --keep), and so
    are dams for which no cell within 25 km has an upstream area within 30 %
    of the GDW catchment (to be placed by hand) and dams that cannot be
    dated.

Dams without a construction year in GDW (YEAR_DAM; mostly satellite-detected
GOODD/GROD entries):
  * YEAR_TXT "Built before 1985" (from the satellite water record of GDW):
    year0 = --before1985 (default 1900: active over the whole run);
  * YEAR_TXT "Under construction" or "Planned": commented out;
  * otherwise, with --gsw, the reservoir polygon of GDW is compared with the
    transitions layer of the JRC Global Surface Water 1984-2021 (Pekel et
    al., 2016; read over the network, only the windows of the reservoirs):
    mostly water already in 1984 -> built before 1985, year0 = --before1985;
    mostly new water -> filled after 1984, commented out to be dated by hand
    (the yearly history that would give the year is only on Google Earth
    Engine); without --gsw these dams are commented out.

Columns written (see mod_reservoir.F90):
  name lon lat upa_km2 cap_km3 surf_km2 evap_mm_yr use_m3s year0 opmon qmean_m3s
from GDW:  lon/lat = LONG_RIV/LAT_RIV (position on the river network,
           LONG_DAM/LAT_DAM if missing), upa = CATCH_SKM, cap = CAP_MCM/1000,
           surf = AREA_SKM, year0 = YEAR_DAM, qmean = DIS_AVG_LS/1000
           (long-term naturalized mean discharge, HydroRIVERS; where GDW
           gives none, the CHyM 'dis' of the cell if the static file has
           it, otherwise the dam is commented out: qmean_m3s by hand).
not in GDW: evap_mm_yr (net open-water evaporation) and opmon (first month
           of the operational year: before the snowmelt or the wet season),
           per region of the outlet (reservoirs: evap_mm_yr, opmon and
           regions of the configuration), use_m3s (consumptive withdrawal, 0).

Experiment configuration (--config, e.g. ../experiments/med.yaml; see
chym_config.py): regions, reservoirs (evap_mm_yr, opmon, exclude) and, for
the basin check, the hydro2chym.py keys. Without it: one region, evap_mm_yr
800, opmon 10, no excluded basin, no basin check.

Basin check (with a --config holding the hydro2chym.py keys of the static
file, or --basins FILE): near a divide the
best cell of the CHyM grid can drain to the coupled seas while the dam does
not. Each dam is followed downstream from its position on the river network
(LONG_RIV/LAT_RIV, which is on the HydroSHEDS 15 arc-second network) with
the 15" flow directions of the configuration of the static file, and the seas
are found as hydro2chym.py does (same seeds and barriers). Dams ending in
another sea, an inland sink or out of the grid are written commented out
(CHECK BASIN). --no-basin-check skips it.

Usage:
  python3 gdw_to_reservoirs.py GDW_barriers_v1_0.txt chym_stk.nc reservoirs.txt
          [--min-cap 1000] [--only NAME1,NAME2,...] [--gsw]
          [--before1985 1900] [--polygons GDW_reservoirs_v1_0.shp]
          [--config ../experiments/med.yaml] [--keep Danube]
          [--basins FILE | --no-basin-check]
"""

import argparse
import os
import re
import sys
from collections import defaultdict

import numpy as np
import pandas as pd
from netCDF4 import Dataset

import chym_config

OCEAN = 15
SEARCH_KM = 25.0
DIST_W = 0.02                      # area-mismatch units per km (= dist_w of mod_reservoir)

# JRC Global Surface Water v1.4: transitions between 1984 and 2021, 10x10
# degree tiles named after their north-west corner
GSW_URL = ("/vsicurl/https://storage.googleapis.com/global-surface-water/"
           "downloads2021/transitions/transitions_{lon}_{lat}v1_4_2021.tif")
GSW_1984 = (1, 3, 4, 6, 7, 8)      # water in 1984: permanent, lost, seasonal...
GSW_NEW = (2, 5)                   # new permanent, new seasonal

IR = np.array([-1, 0, 1, 1, 1, 0, -1, -1, 0])
JR = np.array([1, 1, 1, 0, -1, -1, -1, 0, 0])


def gc_km(la1, lo1, la2, lo2):
    p1, p2 = np.radians(la1), np.radians(la2)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(np.radians(lo2 - lo1) / 2) ** 2
    return 2 * 6371.0 * np.arcsin(np.sqrt(np.minimum(a, 1.0)))


def basin_check(cfgfile, lons, lats):
    """For each point: True if it drains to the seas of the hydro2chym.py
    configuration at 15 arc-seconds, False if it drains elsewhere, None if
    it is not on the network; and the end point of the path."""
    import yaml
    base = os.path.dirname(os.path.abspath(cfgfile))
    # hydro2chym.py: in grid/ of CHyM-roff, next to the configuration or in
    # its ../grid (CHyM_cpl has no copy: give a CHyM-roff configuration)
    here = os.path.dirname(os.path.abspath(__file__))
    for p in (os.path.join(here, "..", "grid"), base, os.path.join(base, "..", "grid")):
        if os.path.isfile(os.path.join(p, "hydro2chym.py")):
            sys.path.insert(0, p)
            break
    else:
        print("hydro2chym.py not found: basin check skipped")
        return [None] * len(lons), [None] * len(lons)
    import hydro2chym as h
    cfg = yaml.safe_load(open(cfgfile))
    g = cfg["grid"]
    west, east, south, north = (float(g[k]) for k in ("west", "east", "south", "north"))
    nx, ny = round((east - west) * h.PPD), round((north - south) * h.PPD)
    full = lambda p: os.path.join(base, p)
    d8, _ = h.read_window(full(cfg["hydrosheds"]["dir"]), west, north, nx, ny)
    cls, _ = h.read_window(full(cfg["hydrosheds"]["msk"]), west, north, nx, ny)
    _, wet = h.find_seas(d8, cls, cfg["seas"], cfg.get("barriers"), west, north)
    del cls
    nxt = h.pixel_downstream(d8)
    del d8
    wet = wet.ravel()
    res, ends = [], []
    for lo, la in zip(lons, lats):
        j, i = int((north - la) * h.PPD), int((lo - west) * h.PPD)
        if not (0 <= j < ny and 0 <= i < nx):
            res.append(False)
            ends.append((lo, la))
            continue
        k = j * nx + i
        if nxt[k] == -1:                       # not on the network
            res.append(None)
            ends.append((lo, la))
            continue
        for _ in range(nx * ny):
            n = nxt[k]
            if n < 0:
                break
            k = n
        jj, ii = divmod(int(k), nx)
        ends.append((west + (ii + 0.5) / h.PPD, north - (jj + 0.5) / h.PPD))
        res.append(bool(nxt[k] == -2 and wet[k]))
    return res, ends


def gsw_new_fraction(geom):
    """Fraction of the water of the polygon that is new since 1984 (JRC GSW
    transitions), and the water pixels counted; (None, 0) without water."""
    import rasterio
    from rasterio.features import geometry_mask
    from rasterio.windows import from_bounds
    x0, y0, x1, y1 = geom.bounds
    new = old = 0
    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR"):
        for tlon in range(int(np.floor(x0 / 10)) * 10, int(np.ceil(x1 / 10)) * 10, 10):
            for tlat in range(int(np.ceil(y1 / 10)) * 10, int(np.floor(y0 / 10)) * 10, -10):
                url = GSW_URL.format(lon=f"{abs(tlon)}{'E' if tlon >= 0 else 'W'}",
                                     lat=f"{abs(tlat)}{'N' if tlat >= 0 else 'S'}")
                with rasterio.open(url) as r:
                    w = from_bounds(max(x0, tlon), max(y0, tlat - 10),
                                    min(x1, tlon + 10), min(y1, tlat), r.transform)
                    w = w.round_offsets(op="floor").round_lengths(op="ceil")
                    if w.width < 1 or w.height < 1:
                        continue
                    z = r.read(1, window=w)
                    inside = ~geometry_mask([geom], out_shape=z.shape,
                                            transform=r.window_transform(w),
                                            all_touched=True)
                    new += int(np.isin(z[inside], GSW_NEW).sum())
                    old += int(np.isin(z[inside], GSW_1984).sum())
    if new + old == 0:
        return None, 0
    return new / (new + old), new + old


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("gdw")
    ap.add_argument("stk")
    ap.add_argument("out")
    ap.add_argument("--min-cap", type=float, default=1000.0, help="minimum capacity, MCM")
    ap.add_argument("--only", default="", help="comma-separated GDW DAM_NAMEs to keep")
    ap.add_argument("--gsw", action="store_true",
                    help="date the dams without a year with the JRC Global Surface Water")
    ap.add_argument("--before1985", type=int, default=1900,
                    help="year0 of the dams built before 1985 with no year (default 1900)")
    ap.add_argument("--polygons", default="GDW/GDW_v1_0_shp/GDW_reservoirs_v1_0.shp",
                    help="GDW reservoir polygons, for --gsw")
    chym_config.add_argument(ap)
    ap.add_argument("--basins", default=None,
                    help="hydro2chym.py configuration of the static file, for the "
                         "15 arc-second basin check (default: --config)")
    ap.add_argument("--no-basin-check", action="store_true")
    ap.add_argument("--keep", default="",
                    help="comma-separated excluded basins to keep (e.g. Danube)")
    a = ap.parse_args()
    exp = chym_config.Experiment(a.config)
    keep = {k.strip().lower() for k in a.keep.split(",") if k.strip()}
    exclude = [(name, float(lo), float(la))
               for name, (lo, la) in exp["reservoirs"]["exclude"].items()
               if name.lower() not in keep]
    if a.no_basin_check:
        a.basins = ""
    elif a.basins is None:
        a.basins = a.config if a.config and "hydrosheds" in exp.raw else ""

    d = pd.read_csv(a.gdw, low_memory=False, encoding="latin-1").replace(-99, np.nan)
    d["lon"] = d["LONG_RIV"].fillna(d["LONG_DAM"])
    d["lat"] = d["LAT_RIV"].fillna(d["LAT_DAM"])
    d = d[(d["CAP_MCM"] >= a.min_cap) & d["lon"].notna()]
    if a.only:
        names = [n.strip().lower() for n in a.only.split(",")]
        d = d[d["DAM_NAME"].fillna("").str.lower().isin(names)]
    d = d.reset_index(drop=True)
    if a.basins and os.path.exists(a.basins):
        print(f"basin check at 15 arc-seconds with {a.basins}")
        d["b15"], d["end15"] = basin_check(a.basins, d["lon"].to_numpy(), d["lat"].to_numpy())
    else:
        print(f"no {a.basins}: basin check skipped" if a.basins else
              "no basin check (no --config with the hydro2chym.py keys)")
        d["b15"], d["end15"] = None, None
    n15 = 0

    with Dataset(a.stk) as s:
        lon = np.asarray(s["lon"][:], float)
        lat = np.asarray(s["lat"][:], float)
        lus = np.asarray(s["lus"][:])
        msk = np.asarray(s["msk"][:])
        fdm = np.asarray(s["fdm"][:])
        up = np.asarray(s["dra"][:], float) + np.asarray(s["aer"][:], float)
        dis = (np.asarray(s["dis"][:], float) if "dis" in s.variables
               else None)                      # CHyM mean discharge (m3/s)
    ny, nx = fdm.shape
    routed = (lus != OCEAN) & (fdm >= 1) & (fdm <= 8)
    inner = np.zeros_like(routed)
    inner[1:-1, 1:-1] = True
    routed &= inner
    d = d[(d["lon"] >= lon.min()) & (d["lon"] <= lon.max()) &
          (d["lat"] >= lat.min()) & (d["lat"] <= lat.max())]

    def outlet(j, i):
        """Follow the flow to the last land cell; return it and the sea mask."""
        for _ in range(ny * nx):
            f = fdm[j, i]
            if lus[j, i] == OCEAN or not (1 <= f <= 8):
                return (j, i), None           # sink
            jj, ii = j + JR[f - 1], i + IR[f - 1]
            if lus[jj, ii] == OCEAN:
                return (j, i), msk[jj, ii]
            j, i = jj, ii
        return (j, i), None

    excl = []
    for label, elo, ela in exclude:
        dd = gc_km(ela, elo, lat, lon)
        dd = np.where(routed, dd, np.inf)
        cand = dd <= 50
        j, i = np.unravel_index(np.argmax(np.where(cand, up, -1)), up.shape)
        excl.append((label, outlet(j, i)[0]))

    rows, seen = [], {}
    for _, r in d.iterrows():
        dist = gc_km(r["lat"], r["lon"], lat, lon)
        cand = (dist <= SEARCH_KM) & routed
        if not cand.any():
            continue
        if np.isfinite(r["CATCH_SKM"]) and r["CATCH_SKM"] > 0:
            score = np.where(cand, np.abs(np.log(up / r["CATCH_SKM"])) + DIST_W * dist, np.inf)
        else:
            score = np.where(cand, -up + 1e3 * dist, np.inf)
        j, i = np.unravel_index(np.argmin(score), score.shape)
        (oj, oi), sea = outlet(j, i)
        if sea != 1:
            if r["b15"]:
                n15 += 1                       # drains there at 15", not from this cell
            continue                           # not draining to the coupled sea
        region = exp.region(lon[oj, oi], lat[oj, oi])
        basin = next((lab for lab, o in excl if o == (oj, oi)), "")
        label = next((str(x) for x in (r["DAM_NAME"], r["RES_NAME"], r["RIVER"])
                      if isinstance(x, str) and x.strip()),
                     f"unnamed_{r['COUNTRY']}" if isinstance(r["COUNTRY"], str) else "unnamed")
        name = re.sub(r"[^A-Za-z0-9_]+", "_", label).strip("_")
        row = dict(
            name=f"{name}_{int(r['GDW_ID'])}", lon=r["lon"], lat=r["lat"],
            upa=up[j, i], gupa=r["CATCH_SKM"],
            cap=r["CAP_MCM"] / 1000.0,
            surf=r["AREA_SKM"] if np.isfinite(r["AREA_SKM"]) else 0.0,
            evap=float(exp.by_region("reservoirs", "evap_mm_yr", region)), use=0.0,
            year=int(r["YEAR_DAM"]) if np.isfinite(r["YEAR_DAM"]) else 1900,
            opmon=int(exp.by_region("reservoirs", "opmon", region)),
            qmean=r["DIS_AVG_LS"] / 1000.0 if np.isfinite(r["DIS_AVG_LS"]) else 0.0,
            qsrc="",
            river=str(r["RIVER"]) if isinstance(r["RIVER"], str) else "",
            use_main=str(r["MAIN_USE"]) if isinstance(r["MAIN_USE"], str) else "",
            dor=r["DOR_PC"], sea=region,
            cell=(j, i), cupa=up[j, i], excluded=basin, noyear=not np.isfinite(r["YEAR_DAM"]),
            gdw_id=int(r["GDW_ID"]), yearsrc="",
            year_txt=str(r["YEAR_TXT"]) if isinstance(r["YEAR_TXT"], str) else "")
        row["dist"] = dist[j, i]
        if r["b15"] is False and not row["excluded"]:
            elo, ela = r["end15"]
            row["excluded"] = (f"CHECK BASIN: at 15 arc-seconds it drains to "
                               f"{elo:.2f} {ela:.2f}, not to the coupled seas")
            print(f"commented out {row['name']}: drains to {elo:.2f} {ela:.2f} at 15 arc-seconds")
            rows.append(row)                   # listed, but takes no cell
            continue
        if (j, i) in seen:
            k = seen[(j, i)]
            if row["cap"] > rows[k]["cap"]:
                rows[k] = row
            continue
        seen[(j, i)] = len(rows)
        rows.append(row)

    if n15:
        print(f"{n15} dams drain to the coupled seas at 15 arc-seconds but their "
              "best CHyM cell does not: not in the table")
    rows.sort(key=lambda r: (r["sea"], r["river"], -r["upa"]))
    polys = {}
    undated = [r["gdw_id"] for r in rows if r["noyear"] and not r["excluded"]]
    if a.gsw and undated:
        import geopandas as gpd
        ids = ",".join(str(k) for k in undated)
        g = gpd.read_file(a.polygons, columns=["GDW_ID"], where=f"GDW_ID IN ({ids})")
        g = g.to_crs("EPSG:4326")
        polys = dict(zip(g["GDW_ID"].astype(int), g.geometry))
    for r in rows:
        if r["qmean"] <= 0.0 and not r["excluded"]:
            # no mean discharge in GDW: the model needs one (0 makes it use
            # the 'dis' of the static file, and stop if there is none)
            q = dis[r["cell"]] if dis is not None else np.nan
            if np.isfinite(q) and 0.0 < q < 1e10:
                r["qmean"] = float(q)
                r["qsrc"] = "qmean: CHyM dis (none in GDW)"
                print(f"{r['name']}: no mean discharge in GDW, CHyM dis {q:.3f} m3/s")
            else:
                r["excluded"] = "CHECK: NO MEAN DISCHARGE IN GDW, set qmean_m3s by hand"
                print(f"commented out {r['name']}: no mean discharge in GDW")
        if np.isfinite(r["gupa"]) and abs(r["upa"] / r["gupa"] - 1) > 0.3 and not r["excluded"]:
            # no CHyM cell within 25 km has a comparable upstream area:
            # written commented out, to be placed by hand
            r["excluded"] = (f"CHECK CELL: CHyM upa {r['upa']:.0f} vs GDW {r['gupa']:.0f}")
            print(f"commented out {r['name']}: CHyM upa {r['upa']:.0f} vs GDW {r['gupa']:.0f}")
        elif r["noyear"] and not r["excluded"]:
            txt = r["year_txt"].lower()
            if "construction" in txt or "planned" in txt:
                r["excluded"] = f"CHECK: {r['year_txt']} in GDW"
            elif "before 1985" in txt:
                r["year"] = a.before1985
                r["yearsrc"] = "built before 1985 (GDW YEAR_TXT)"
            elif a.gsw and r["gdw_id"] in polys:
                f, npix = gsw_new_fraction(polys[r["gdw_id"]])
                if f is None:
                    r["excluded"] = "CHECK: NO YEAR IN GDW, no water in JRC GSW"
                elif f < 0.5:
                    r["year"] = a.before1985
                    r["yearsrc"] = (f"built before 1985 (JRC GSW: {100 * (1 - f):.0f}% "
                                    "of the water already in 1984)")
                else:
                    r["excluded"] = (f"CHECK: NO YEAR IN GDW, filled after 1984 (JRC GSW: "
                                     f"{100 * f:.0f}% new water), set year0 by hand")
            else:
                r["excluded"] = "CHECK: NO YEAR IN GDW, set year0 by hand"
            if r["excluded"]:
                print(f"commented out {r['name']}: {r['excluded']}")
            else:
                print(f"dated {r['name']}: year0 {r['year']}, {r['yearsrc']}")
    with open(a.out, "w") as f:
        per = lambda key: ", ".join(
            f"{exp.by_region('reservoirs', key, g)} {g}" for g in exp.regions())
        f.write("# CHyM reservoir table generated from Global Dam Watch GDW_barriers_v1_0\n"
                f"# experiment {exp.name}: dams with capacity >= {a.min_cap:.0f} MCM "
                "draining to the coupled seas\n"
                "# from GDW: lon lat (on the river network) cap_km3 surf_km2 year0 qmean_m3s\n"
                "# upa_km2: CHyM upstream area of the chosen cell (GDW catchment in the comment)\n"
                f"# defaults, NOT from GDW: evap_mm_yr ({per('evap_mm_yr')}),\n"
                f"#   use_m3s 0, opmon ({per('opmon')})\n"
                f"# year0 = {a.before1985} for the dams built before 1985 without a year "
                "(source in the comment); lines starting with '#' are ignored\n"
                "#\n# name lon lat upa_km2 cap_km3 surf_km2 evap_mm_yr use_m3s year0 opmon qmean_m3s\n")
        for r in rows:
            note = (f"   # {r['river']}, {r['sea']}, main use {r['use_main'] or '?'}, "
                    f"DOR {r['dor']:.0f}%, GDW catchment {r['gupa']:.0f} km2, "
                    f"cell {r['dist']:.1f} km away")
            if r["yearsrc"]:
                note += f", year0: {r['yearsrc']}"
            if r["qsrc"]:
                note += f", {r['qsrc']}"
            line = (f"{r['name']:32s} {r['lon']:8.3f} {r['lat']:7.3f} {r['upa']:10.2f} "
                    f"{r['cap']:7.3f} {r['surf']:8.1f} {r['evap']:5.0f} {r['use']:4.0f} "
                    f"{r['year']:5d} {r['opmon']:3d} {r['qmean']:10.3f}")
            if r["excluded"]:
                tag = r["excluded"] if r["excluded"].startswith("CHECK") else f"{r['excluded']} basin, left out"
                line = "# " + line + f"   [{tag}]"
            f.write(line + note + "\n")
    n_act = sum(1 for r in rows if not r["excluded"])
    print(f"{len(rows)} dams written to {a.out} ({n_act} active, "
          f"{len(rows) - n_act} commented out)")


if __name__ == "__main__":
    main()
