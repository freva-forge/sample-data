# 🧪 freva-forge sample data

Tiny, made-up climate data for testing [freva-forge](https://github.com/freva-forge)
tools: small enough for every CI run, shaped like the real thing.
**Synthetic, not real data:** a temperature with cold poles and a seasonal
cycle, a precipitation with wet tropics, plus some noise.

| File | Variable | Grid | Time |
|---|---|---|---|
| `lonlat/tas_mon_2000.nc` | tas (K) | lon/lat, 5° (36 × 72) | 12 months of 2000 |
| `lonlat/pr_day_2000-01.nc` | pr (kg m-2 s-1) | lon/lat, 5° | 31 days, January 2000 |
| `healpix/tas_mon_2000_nside8.nc` | tas | HEALPix nside 8 (768 cells) | 12 months |
| `healpix/tas_mon_2000_nside32.nc` | tas | HEALPix nside 32 (12288 cells) | 12 months |
| `healpix/pr_day_2000-01_nside16.nc` | pr | HEALPix nside 16 (3072 cells) | 31 days |

HEALPix files use nested ordering, with a CF-style grid mapping
(`crs`: `grid_mapping_name = "healpix"`, `healpix_nside`,
`healpix_order = "nest"`) and the cells' `lat`/`lon` as coordinates.

## Using it in a tool's tests

```console
git clone --depth 1 https://github.com/freva-forge/sample-data
freva-tool try --files input_files='sample-data/healpix/tas_*nside8.nc'
```

Tools made from the [template](https://github.com/freva-forge/tool-template)
fetch it with `pixi run sample-data`.

## Adding data

Need another grid, a variable or more time steps? Change `generate.py`
(keep files small: well under a megabyte) and open a pull request:

```console
pip install numpy pandas xarray netCDF4 healpy
python generate.py
```

Released under [CC0](LICENSE): use it for anything.
