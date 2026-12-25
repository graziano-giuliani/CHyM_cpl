#!/usr/bin/env python3
"""
Build the CHyM natural lake table (lakes.txt, namelist tdnlak) from the
HydroLAKES pour points (Messager et al., 2016; HydroLAKES_points_v10).

The model routes a lake as a storage on the CHyM cell of its outlet, with
the outflow of WaterGAP (Doll et al., 2003; see mod_reservoir.F90):

    Q = k S (S/Smax)^1.5        Smax = area * active depth

For every HydroLAKES lake of type 1 (lake) or 3 (lake control, a natural
lake with a regulation structure) of at least lakes: min_area_km2:
  * the lake is placed on the routed land cell within 25 km of its pour
    point minimising |log(CHyM upstream area / Wshd_area)| + DIST_W * km,
    as the dams of gdw_to_reservoirs.py; upa_km2 holds the CHyM upstream
    area of that cell, so mod_reservoir picks exactly the same cell;
  * the cell is followed downstream; only lakes draining to the coupled
    seas (msk = 1 of the static file) are kept;
  * written commented out (to be checked by hand): lakes regulated by an
    active dam of the reservoir table (on the same cell, or within
    DAM_KM of the pour point with an upstream area within 10 %: the dam is
    the regulation of the lake), lakes for which no cell has an
    upstream area within 30 % of Wshd_area, lakes in the basins of
    lakes: exclude and in the areas of the prescribed rivers;
  * left out: the reservoirs (type 2, in the dam table), the lagoons,
    limans and delta lakes (outlet on the mouth cell or the cell above it,
    or not higher than lakes: coastal_m above the sea in HydroLAKES, unless
    named in lakes: keep, for real lakes with a wrong elevation), and the
    smaller of two lakes on
    the same cell;
  * left out as flow-through (river widenings, ponds): lakes too small for
    their discharge, whose storage of equilibrium with the mean inflow,
    Smax (q / (k Smax))^0.4, is more than lakes: max_fill times Smax (a
    stage of more than max_fill * depth_m above the outlet).

Columns written (see mod_reservoir.F90):
  name lon lat upa_km2 area_km2 depth_m k_day evap_mm_yr qmean_m3s
from HydroLAKES: lon/lat = Pour_long/Pour_lat, area = Lake_area,
  qmean = Dis_avg (long-term mean discharge of HydroSHEDS at the pour point;
  where missing, the CHyM 'dis' of the cell); the other columns from the
  lakes section of the configuration (depth_m, k_day, evap_mm_yr per region).

Usage:
  python3 hydrolakes_to_lakes.py HydroLAKES_points_v10.shp chym_stk.nc lakes.txt
          [--config ../experiments/med.yaml] [--reservoirs reservoirs.txt]
          [--min-area 20]
"""

import argparse
import re

import numpy as np
import pyogrio
from netCDF4 import Dataset

import chym_config

OCEAN = 15
SEARCH_KM = 25.0
DIST_W = 0.02                      # = dist_w of mod_reservoir
DAM_KM = 15.0                      # a dam this near the pour point regulates the lake
IR = np.array([-1, 0, 1, 1, 1, 0, -1, -1, 0])
JR = np.array([1, 1, 1, 0, -1, -1, -1, 0, 0])


def gc_km(la1, lo1, la2, lo2):
    p1, p2 = np.radians(la1), np.radians(la2)
    a = (np.sin((p2 - p1) / 2) ** 2 +
         np.cos(p1) * np.cos(p2) * np.sin(np.radians(lo2 - lo1) / 2) ** 2)
    return 2 * 6371.0 * np.arcsin(np.sqrt(np.minimum(a, 1.0)))


def read_dams(fname):
    """Active dams of a reservoir table: (name, lon, lat, upa_km2)."""
    dams = []
    for line in open(fname):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        f = line.split()
        dams.append((f[0], float(f[1]), float(f[2]), float(f[3])))
    return dams


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("lakes", help="HydroLAKES_points_v10.shp")
    ap.add_argument("stk", help="CHyM static file")
    ap.add_argument("out", help="lake table to write")
    chym_config.add_argument(ap)
    ap.add_argument("--reservoirs", default=None,
                    help="reservoir table of the run: lakes on a dam cell are "
                         "commented out")
    ap.add_argument("--min-area", type=float, default=None,
                    help="minimum lake area, km2 (default: lakes: min_area_km2)")
    a = ap.parse_args()
    exp = chym_config.Experiment(a.config)
    cfg = exp["lakes"]
    min_area = a.min_area if a.min_area is not None else float(cfg["min_area_km2"])

    with Dataset(a.stk) as s:
        lon = np.asarray(s["lon"][:], float)
        lat = np.asarray(s["lat"][:], float)
        lus = np.asarray(s["lus"][:])
        msk = np.asarray(s["msk"][:])
        fdm = np.asarray(s["fdm"][:])
        up = np.asarray(s["dra"][:], float) + np.asarray(s["aer"][:], float)
        dis = np.asarray(s["dis"][:], float) if "dis" in s.variables else None
    ny, nx = fdm.shape
    routed = (lus != OCEAN) & (fdm >= 1) & (fdm <= 8)
    inner = np.zeros_like(routed)
    inner[1:-1, 1:-1] = True
    routed &= inner

    def downstream(j, i):
        f = fdm[j, i]
        return j + JR[f - 1], i + IR[f - 1]

    def outlet(j, i):
        """Follow the flow to the last land cell; return it, the sea mask
        and the number of cells to it."""
        for n in range(ny * nx):
            if lus[j, i] == OCEAN or not (1 <= fdm[j, i] <= 8):
                return (j, i), None, n         # inland sink
            jj, ii = downstream(j, i)
            if lus[jj, ii] == OCEAN:
                return (j, i), msk[jj, ii], n
            j, i = jj, ii
        return (j, i), None, n

    def best_cell(lo, la, area):
        dist = gc_km(la, lo, lat, lon)
        cand = (dist <= SEARCH_KM) & routed
        if not cand.any():
            return None, None
        if area > 0:
            score = np.where(cand, np.abs(np.log(up / area)) + DIST_W * dist, np.inf)
        else:
            score = np.where(cand, -up + 1e3 * dist, np.inf)
        j, i = np.unravel_index(np.argmin(score), score.shape)
        return (j, i), dist[j, i]

    # outlets of the excluded basins and of the prescribed rivers
    def basin_outlet(lo, la, radius):
        dd = np.where(routed, gc_km(la, lo, lat, lon), np.inf)
        cand = dd <= radius
        if not cand.any():
            return None
        j, i = np.unravel_index(np.argmax(np.where(cand, up, -1)), up.shape)
        return outlet(j, i)[0]

    excl = [(name, basin_outlet(float(lo), float(la), 50.0))
            for name, (lo, la) in cfg["exclude"].items()]
    excl += [(label, basin_outlet(lo, la, r))
             for label, lo, la, r in exp.prescribed_outlets()]
    boxes = exp.prescribed_boxes()

    dam_cells, dams = {}, []
    if a.reservoirs:
        dams = read_dams(a.reservoirs)
        for name, dlo, dla, dupa in dams:
            c, _ = best_cell(dlo, dla, dupa)
            if c is not None:
                dam_cells[c] = name

    def regulating_dam(cell, plo, pla, wshd):
        if cell in dam_cells:
            return dam_cells[cell]
        for name, dlo, dla, dupa in dams:
            if (gc_km(pla, plo, dla, dlo) <= DAM_KM and wshd > 0 and
                    abs(np.log(dupa / wshd)) < 0.1):
                return name
        return None

    w, e = lon.min(), lon.max()
    s_, n_ = lat.min(), lat.max()
    d = pyogrio.read_dataframe(a.lakes, read_geometry=False, bbox=(w, s_, e, n_))
    d = d[(d["Lake_area"] >= min_area) & d["Lake_type"].isin([1, 3])]
    d = d.sort_values("Lake_area", ascending=False)
    print(f"{len(d)} HydroLAKES lakes of type 1 or 3 with at least "
          f"{min_area:g} km2 in the grid")

    rows, seen = [], {}
    nsea = nlagoon = nflow = 0
    max_fill = float(cfg["max_fill"])
    keep = {str(k) for k in cfg["keep"]}
    for _, r in d.iterrows():
        plo, pla = float(r["Pour_long"]), float(r["Pour_lat"])
        wshd = float(r["Wshd_area"])
        cell, dist = best_cell(plo, pla, wshd)
        if cell is None:
            continue
        (oj, oi), sea, nmouth = outlet(*cell)
        if sea != 1:
            nsea += 1
            continue                           # not draining to the coupled seas
        label = r["Lake_name"] if isinstance(r["Lake_name"], str) and r["Lake_name"].strip() \
            else f"unnamed_{r['Country']}"
        name = re.sub(r"[^A-Za-z0-9_]+", "_", label).strip("_")
        name = f"{name}_{int(r['Hylak_id'])}"
        low = (float(r["Elevation"]) <= float(cfg["coastal_m"]) and
               str(r["Lake_name"]) not in keep)
        if nmouth <= 1 or low:
            nlagoon += 1
            print(f"left out {name}: lagoon, {nmouth} cells from the mouth, "
                  f"{r['Elevation']:.0f} m above the sea")
            continue
        region = exp.region(lon[oj, oi], lat[oj, oi])
        qmean, qsrc = float(r["Dis_avg"]), ""
        smax = float(r["Lake_area"]) * 1e6 * float(cfg["depth_m"])
        ks = float(cfg["k_day"]) / 86400.0 * smax
        if qmean > 0 and (qmean / ks) ** 0.4 > max_fill:
            nflow += 1
            print(f"left out {name}: flow-through, storage at the mean inflow "
                  f"{(qmean / ks) ** 0.4:.1f} times Smax")
            continue
        if not qmean > 0:
            q = dis[cell] if dis is not None else np.nan
            qmean, qsrc = (float(q), "qmean: CHyM dis") if np.isfinite(q) and q > 0 \
                else (0.0, "")
        row = dict(name=name, lon=plo, lat=pla, upa=up[cell], wshd=wshd,
                   area=float(r["Lake_area"]), depth=float(cfg["depth_m"]),
                   k=float(cfg["k_day"]),
                   evap=float(exp.by_region("lakes", "evap_mm_yr", region)),
                   qmean=qmean, qsrc=qsrc, region=region, dist=dist,
                   ltype=int(r["Lake_type"]), vol=float(r["Vol_total"]),
                   elev=float(r["Elevation"]), country=str(r["Country"]),
                   excluded="")
        basin = next((lab for lab, o in excl if o == (oj, oi)), "")
        if basin:
            row["excluded"] = f"{basin} basin, left out"
        elif any(bw <= plo <= be and bs <= pla <= bn for _, bw, be, bs, bn in boxes):
            row["excluded"] = "area of a prescribed river, left out"
        elif regulating_dam(cell, plo, pla, wshd):
            row["excluded"] = (f"regulated by the dam {regulating_dam(cell, plo, pla, wshd)}"
                               ", left out")
        elif wshd > 0 and abs(up[cell] / wshd - 1) > 0.3:
            row["excluded"] = f"CHECK CELL: CHyM upa {up[cell]:.0f} vs HydroLAKES {wshd:.0f}"
        elif qmean <= 0:
            row["excluded"] = "CHECK: no mean discharge, set qmean_m3s by hand"
        if row["excluded"]:
            print(f"commented out {name}: {row['excluded']}")
        elif cell in seen:
            print(f"left out {name}: same cell as the larger {rows[seen[cell]]['name']}")
            continue
        else:
            seen[cell] = len(rows)
        rows.append(row)

    rows.sort(key=lambda r: (r["region"], -r["upa"]))
    with open(a.out, "w") as f:
        per = ", ".join(f"{exp.by_region('lakes', 'evap_mm_yr', g)} {g}"
                        for g in exp.regions())
        f.write("# CHyM natural lake table generated from HydroLAKES_points_v10 "
                "(Messager et al., 2016)\n"
                f"# experiment {exp.name}: lakes (types 1 and 3) of at least "
                f"{min_area:g} km2 draining to the coupled seas\n"
                "# from HydroLAKES: lon lat (pour point) area_km2 qmean_m3s (Dis_avg)\n"
                "# upa_km2: CHyM upstream area of the chosen cell (HydroLAKES "
                "Wshd_area in the comment)\n"
                f"# WaterGAP outflow Q = k S (S/Smax)^1.5, Smax = area * depth: "
                f"depth_m {cfg['depth_m']}, k_day {cfg['k_day']} (Doll et al., 2003)\n"
                f"# evap_mm_yr: {per}\n"
                "# lines starting with '#' are ignored\n#\n"
                "# name lon lat upa_km2 area_km2 depth_m k_day evap_mm_yr qmean_m3s\n")
        for r in rows:
            note = (f"   # {r['country']}, {r['region']}, type "
                    f"{'lake' if r['ltype'] == 1 else 'lake control'}, volume "
                    f"{r['vol'] / 1000:.2f} km3, {r['elev']:.0f} m, Wshd_area "
                    f"{r['wshd']:.0f} km2, cell {r['dist']:.1f} km away")
            if r["qsrc"]:
                note += f", {r['qsrc']}"
            line = (f"{r['name']:36s} {r['lon']:8.3f} {r['lat']:7.3f} {r['upa']:10.2f} "
                    f"{r['area']:8.1f} {r['depth']:5.1f} {r['k']:6.3f} {r['evap']:5.0f} "
                    f"{r['qmean']:10.3f}")
            if r["excluded"]:
                line = "# " + line + f"   [{r['excluded']}]"
            f.write(line + note + "\n")
    n_act = sum(1 for r in rows if not r["excluded"])
    print(f"{nsea} lakes not draining to the coupled seas, {nlagoon} lagoons and "
          f"{nflow} flow-through lakes left out")
    print(f"{len(rows)} lakes written to {a.out} ({n_act} active, "
          f"{len(rows) - n_act} commented out)")


if __name__ == "__main__":
    main()
