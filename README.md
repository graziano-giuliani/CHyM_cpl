# CHyM_cpl

CHyM code for RegESM coupling. The code in this directory contains the code
to be used in the RegCM-ES1-1 coupled model. The model description is
identical to the model available in stand-alone version in [CHyM-roff](https://github.com/graziano-giuliani/CHyM-roff).

The difference is the removal of the MPI parallelization code, the absence
of any pre processing program, the lack of input data part (coming in from the
[RegESM](https://github.com/graziano-giuliani/RegESM) coupling) and the
simpler output (no maximum discharge file, monthly restart files).

The eventually binary created program is just a placeholder to verify in debug
all is correctly working. The model can actually work ONLY in the coupled
settings.

Refer to the "parent" code CHyM-roff on how to prepare the static dataset
needed for the model use. Assuming the model setting are the same, the model
result is expected to be the same as the parent CHyM-roff.

The model needs a similar namelist as the one used for the CHyM-roff at runtime.

## Mean discharge of the static file

The static file must hold the long-term mean river discharge `dis`
(m³ s⁻¹). CHyM_cpl merges the river mouths closer than `mouthsep` km into
outlets, keeping the largest mouths, and gives the ocean the mean discharge
of each outlet: RegESM spreads the river water on the ocean surface over a
radius which grows with it (about 2 km for 1 m³/s, 30 km for the Po, 43 km
for the Danube). The same field is the mean inflow of the dams and lakes of
the tables without one.

`hydro2chym.py` does not write `dis`: it comes from a simulation of
CHyM-roff. Once for each static file (and again whenever the static file is
made anew):

1. Run CHyM-roff on the same static file with the configuration of the
   coupled runs (the same reservoir and lake tables, irrigation and
   `irrfrac`), forced with a runoff of several decades, for instance the
   ERA5 runoff (`run/chymroff_era5.namelist` and `run/era5_runoff.py` of
   CHyM-roff). Leave out the first two years, the spin-up of the
   reservoirs.
2. Compute the mean and add it to the static file with `mean_discharge.py`
   (in this directory, a copy of the one of CHyM-roff; it needs only
   netCDF4 and numpy):

       python3 mean_discharge.py chym_stk.nc 'output/med_??????????.nc' \
           chym_stk_dis.nc --first 1972 --last 2024

   It writes a copy of the static file with `dis` (give the same name
   twice to change it in place).
3. Set `dnstt` in the namelist to the new file. At the start CHyM_cpl
   prints the number of outlets, and RegESM the number of rivers and the
   smallest and largest radius (`RIVERS - ... active, radius ... km`).

Without `dis` CHyM_cpl prints a warning and estimates the mean discharge of
each mouth as `qspec` (namelist, default 0.005 m³ s⁻¹ km⁻², about 160
mm/yr, the mean of the Mediterranean and Black Sea basins) times its drained
area. The outlets are still ranked and sized by the basin, but the radius of
the rivers of wet or dry basins is wrong. The old `riverrad` of the namelist
is ignored.

## Output

The output has the same format as in CHyM-roff: monthly netCDF files
`PREFIX_YYYYMMDDHH.nc`, where PREFIX is `dnout` in the namelist without the
`.nc` suffix, following the CF conventions with CORDEX-like metadata
(optional namelist `&metadata`, see `chym.namelist`). Each record is the
daily mean of the day, stamped at 12:00 with its bounds in `time_bnds`:

| Variable | Units | Content |
|---|---|---|
| `dis` | m³ s⁻¹ | daily mean discharge leaving each cell; missing outside the river network |
| `dis_sea` | m³ s⁻¹ | daily mean discharge into the sea on the outlet cells, prescribed discharges included |
| `ro` | m s⁻¹ | runoff received from the coupled land surface |
| `outlet` | m³ s⁻¹ | weight of each outlet (mean discharge of the aggregated mouths) |
| `areacella` | m² | cell area |
| `upstream_area` | km² | area drained at the cell outlet, the cell included |

The runoff of each cell passes through the hillslope store of residence time
`hillslope_k` (days, namelist `&iniparam`; 0 = no store) before entering the
river, as in CHyM-roff; its content is saved in the restart file (`hsl`),
together with the state of the release rule of the dams (`res_imean`,
`res_iprev`, `res_kfac`, `res_release`), so that a restarted run gives the
same results as a continuous one.

The irrigation withdrawal is the same as in CHyM-roff: the monthly
consumption of the file `dnirr` (made by `isimip_irrigation.py` from the
ISIMIP irrigation ensemble, doi:10.5281/zenodo.25573177), of which the share
`irrfrac` is taken from the rivers, within the water available in each cell.
`dnirr = ' '` turns it off. The natural lakes of the table `dnlake` (made by
`hydrolakes_to_lakes.py` from HydroLAKES) are routed as in CHyM-roff, on the
cell of their outlet with the outflow of WaterGAP; `dnlake = ' '` turns them
off. The python tools in this directory (`chym_config.py`,
`gdw_to_reservoirs.py`, `hydrolakes_to_lakes.py`, `isimip_irrigation.py`,
`isimip_ensemble.py`, `mean_discharge.py`) are copies of those of CHyM-roff, and read the
experiment files of its `experiments` directory.

`iswrit` is the output interval in days. The date of the records comes from
the RegESM clock (the year is passed to `chym_run`); stand-alone, the year
starts from `sdate` and the calendar is the one of `&timeparam`.

Restarts are written, whatever `iswrit`, at the start of each month and at
the end of the run, each in its own file `<dnres>_YYYYMMDDHH.nc`, named after
the date of the state it holds (00 UTC, as the RegCM `SAV` files): with
`dnres = 'chym_med_output/chym_rst'` the run from 1979-08-01 writes
`chym_rst_1979090100.nc`, `chym_rst_1979100100.nc`, ... To continue a run,
set `isread = 1` and `dnini` to the file of the restart date.

The Makefile in this directory is the same used on the ICTP MED-cordex target
platform, the CINECA leonardo pre-exascale system.
