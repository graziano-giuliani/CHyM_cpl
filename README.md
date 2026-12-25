# CHyM_cpl

CHyM code for RegESM coupling. The code in this directory contains the code
to be used in the RegCM-ES1-1 coupled model. The model description is
identical to the model available in stand-alone version in [CHyM-roff](https://github.com/graziano-giuliani/CHyM-roff).

The difference is the removal of the MPI parallelization code, the absence
of any pre processing program, the lack of input data part (coming in from the
[RegESM](https://github.com/graziano-giuliani/RegESM) coupling) and the
simpler output (no maximum discharge file, restart appended to one file).

The eventually binary created program is just a placeholder to verify in debug
all is correctly working. The model can actually work ONLY in the coupled
settings.

Refer to the "parent" code CHyM-roff on how to prepare the static dataset
needed for the model use. Assuming the model setting are the same, the model
result is expected to be the same as the parent CHyM-roff.

The model needs a similar namelist as the one used for the CHyM-roff at runtime.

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
`isimip_ensemble.py`) are copies of those of CHyM-roff, and read the
experiment files of its `experiments` directory.

`iswrit` is the output interval in days. The date of the records comes from
the RegESM clock (the year is passed to `chym_run`); stand-alone, the year
starts from `sdate` and the calendar is the one of `&timeparam`. The restart
records are still appended to the single file `dnres`.

The Makefile in this directory is the same used on the ICTP MED-cordex target
platform, the CINECA leonardo pre-exascale system.
