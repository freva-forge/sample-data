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
| `unstructured/tas_mon_2000_icon-style.nc` | tas | unstructured, 768 cells, ICON's names | 12 months |

HEALPix files use nested ordering, with CF's HEALPix grid mapping as
[grid-doctor](https://github.com/freva-org/grid-doctor) writes it (`crs`:
`grid_mapping_name = "healpix"`, `refinement_level`, `indexing_scheme =
"nested"`; also the older `healpix_nside`, `healpix_order`) and the
cells' `lat`/`lon` as coordinates.

The unstructured file has no grid mapping, like ICON output: cells on a
`ncells` dimension in a shuffled order, `clon`/`clat` in radians with
their corners in `clon_vertices`/`clat_vertices` (each cell is one of a
HEALPix grid's quadrilaterals, but nothing says so).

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
