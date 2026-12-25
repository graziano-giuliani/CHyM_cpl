"""
Experiment configuration of the CHyM-roff Python tools.

One YAML file describes an experiment (e.g. experiments/med.yaml): the river
grid made by grid/hydro2chym.py and the settings of the other tools, each in
its own section. Every section is optional: without it (or without --config)
a tool uses the generic defaults below, with no region-specific rule.

Sections read here:
  regions            regions of the river outlets, by boxes
  prescribed_rivers  rivers whose discharge to the sea is given, not routed
  reservoirs         gdw_to_reservoirs.py
  lakes              hydrolakes_to_lakes.py
  irrigation         isimip_irrigation.py
  validation         grdc_plot.py
The other keys (output, hydrosheds, grid, seas, barriers, ...) belong to
hydro2chym.py. Relative paths are relative to the YAML file.
"""

import copy
import os
import sys

import numpy as np

DEFAULTS = {
    # An outlet belongs to the first box [name, west, east, south, north]
    # containing it, otherwise to the default region.
    "regions": {"default": "all", "boxes": []},
    # name: {outlets: [[lon, lat], ...], radius_km: r, boxes: [[w, e, s, n]]}
    "prescribed_rivers": {},
    "reservoirs": {
        "evap_mm_yr": {"default": 800.0},   # net open-water evaporation
        "opmon": {"default": 10},           # first month of the operational year
        "exclude": {},                      # name: [lon, lat] of the outlet
    },
    "lakes": {
        "min_area_km2": 20.0,               # smaller lakes are left out
        "depth_m": 5.0,                     # active depth (WaterGAP)
        "k_day": 0.03,                      # outflow coefficient (WaterGAP 0.01)
        "evap_mm_yr": {"default": 0.0},     # net evaporation from the surface
        "coastal_m": 2.0,                   # lakes this low are lagoons: left out
        "max_fill": 2.0,                    # flow-through above this S_eq/Smax
        "keep": [],                         # HydroLAKES names kept below coastal_m
        "exclude": {},                      # name: [lon, lat] of the outlet
    },
    "irrigation": {
        "supply_km": 25.0,
        "exclude_basins": {},               # name: [lon, lat] of the outlet
        "exclude_boxes": {},                # name: [west, east, south, north]
    },
    "validation": {
        "prefix": "CHyM",
        "stations": [],
        "regulated": [],
        "min_area": 5000.0,
        "cell_override": {},
        "literature": {},                   # region: [km3/yr, reference]
    },
}


def _merge(base, extra):
    out = copy.deepcopy(base)
    for k, v in (extra or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict) and k not in (
                "exclude", "exclude_basins", "exclude_boxes", "cell_override",
                "literature"):
            out[k] = _merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


class Experiment:
    """The configuration of an experiment, with the defaults filled in."""

    def __init__(self, path=None):
        raw = {}
        self.path = path
        self.base = os.getcwd()
        if path:
            import yaml
            if not os.path.isfile(path):
                sys.exit(f"configuration file {path} not found")
            with open(path) as f:
                raw = yaml.safe_load(f) or {}
            self.base = os.path.dirname(os.path.abspath(path))
        self.raw = raw
        self.cfg = _merge(DEFAULTS, {k: raw[k] for k in DEFAULTS if k in raw})
        self.name = raw.get("experiment", os.path.splitext(
            os.path.basename(path))[0] if path else "generic")

    def __getitem__(self, key):
        return self.cfg[key]

    def full(self, p):
        """A path of the configuration, relative to its file."""
        return p if os.path.isabs(p) else os.path.join(self.base, p)

    # ---------------------------------------------------------- regions
    def region(self, lon, lat):
        """Region name of the outlets at lon, lat (scalars or arrays)."""
        r = self.cfg["regions"]
        lon = np.asarray(lon, float)
        lat = np.asarray(lat, float)
        out = np.full(lon.shape, str(r.get("default", "all")), dtype=object)
        done = np.zeros(lon.shape, bool)
        for name, w, e, s, n in r.get("boxes") or []:
            m = ~done & (lon >= w) & (lon <= e) & (lat >= s) & (lat <= n)
            out[m] = name
            done |= m
        return out.item() if out.ndim == 0 else out

    def regions(self):
        """All region names, in order."""
        r = self.cfg["regions"]
        names = []
        for b in r.get("boxes") or []:
            if b[0] not in names:
                names.append(b[0])
        d = str(r.get("default", "all"))
        if d not in names:
            names.append(d)
        return names

    def by_region(self, section, key, region):
        """A per-region value: {region: value, default: value}."""
        v = self.cfg[section][key]
        if not isinstance(v, dict):
            return v
        return v.get(region, v.get("default"))

    # ---------------------------------------------------------- prescribed
    def prescribed_outlets(self):
        """(label, lon, lat, radius_km) of the outlets of prescribed rivers."""
        out = []
        for name, p in self.cfg["prescribed_rivers"].items():
            for k, (lo, la) in enumerate(p.get("outlets") or []):
                out.append((f"{name} (outlet {k + 1})" if len(p["outlets"]) > 1 else name,
                            float(lo), float(la), float(p.get("radius_km", 30.0))))
        return out

    def prescribed_boxes(self):
        """(label, west, east, south, north) of the areas of prescribed rivers
        outside their basins (e.g. a delta drained by canals)."""
        out = []
        for name, p in self.cfg["prescribed_rivers"].items():
            for w, e, s, n in p.get("boxes") or []:
                out.append((name, float(w), float(e), float(s), float(n)))
        return out


def add_argument(parser):
    parser.add_argument("--config", metavar="YAML", default=None,
                        help="experiment configuration (e.g. "
                             "../experiments/med.yaml); default: generic settings")
