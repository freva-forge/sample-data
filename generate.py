"""Make the sample data: small, synthetic, the same every time.

    pip install numpy pandas xarray netCDF4 healpy
    python generate.py

Every file is a made-up near-surface temperature (tas) or precipitation
(pr) with a seasonal cycle, on a lon/lat grid or a HEALPix grid (nested
ordering, CF-style grid mapping), a few kilobytes to a few hundred.
"""

from pathlib import Path
from typing import Dict, Tuple

import healpy
import numpy as np
import pandas as pd
import xarray as xr

HERE = Path(__file__).parent
SEED = 42
ENCODING = {"zlib": True, "complevel": 5, "dtype": "float32"}
ATTRS = {
    "title": "freva-forge sample data (synthetic, not real data)",
    "institution": "freva-forge",
    "source": "generate.py in github.com/freva-forge/sample-data",
    "license": "CC0-1.0",
    "Conventions": "CF-1.11",
}


def temperature(lat: np.ndarray, lon: np.ndarray, times: pd.DatetimeIndex) -> np.ndarray:
    """A temperature field (K): cold poles, a seasonal cycle, some noise."""
    rng = np.random.default_rng(SEED)
    phase = 2 * np.pi * (times.day_of_year.to_numpy() - 15) / 365.25
    lat_r = np.deg2rad(lat)[None, ...]
    lon_r = np.deg2rad(lon)[None, ...]
    season = -np.cos(phase)[(...,) + (None,) * lat.ndim]
    field = (
        300.0
        - 45.0 * np.sin(lat_r) ** 2
        + 12.0 * season * np.sin(lat_r)
        + 3.0 * np.sin(2 * lon_r) * np.cos(lat_r)
    )
    return field + rng.normal(0.0, 0.7, size=field.shape)


def precipitation(lat: np.ndarray, lon: np.ndarray, times: pd.DatetimeIndex) -> np.ndarray:
    """A precipitation field (kg m-2 s-1): wet tropics, dry subtropics."""
    rng = np.random.default_rng(SEED + 1)
    lat_r = np.deg2rad(lat)[None, ...]
    lon_r = np.deg2rad(lon)[None, ...]
    shape = (len(times),) + lat.shape
    mean = 4e-5 * np.exp(-((np.rad2deg(lat_r) / 12.0) ** 2)) + 1e-5 * np.cos(lat_r) ** 2
    wave = 1.0 + 0.5 * np.sin(lon_r * 3)
    return np.clip(mean * wave * rng.gamma(0.6, 1.6, size=shape), 0.0, None)


VARIABLES: Dict[str, Tuple[str, str, str]] = {
    "tas": ("air_temperature", "K", "Near-surface air temperature"),
    "pr": ("precipitation_flux", "kg m-2 s-1", "Precipitation"),
}


def variable(name: str, data: np.ndarray, dims: Tuple[str, ...]) -> xr.DataArray:
    standard_name, units, long_name = VARIABLES[name]
    return xr.DataArray(
        data.astype("float32"),
        dims=dims,
        attrs={"standard_name": standard_name, "units": units, "long_name": long_name},
    )


def lonlat(name: str, times: pd.DatetimeIndex, frequency: str, step: float = 5.0) -> xr.Dataset:
    lat = np.arange(-90 + step / 2, 90, step)
    lon = np.arange(0, 360, step)
    lat2, lon2 = np.meshgrid(lat, lon, indexing="ij")
    make = temperature if name == "tas" else precipitation
    ds = xr.Dataset(
        {name: variable(name, make(lat2, lon2, times), ("time", "lat", "lon"))},
        coords={
            "time": times,
            "lat": ("lat", lat, {"standard_name": "latitude", "units": "degrees_north"}),
            "lon": ("lon", lon, {"standard_name": "longitude", "units": "degrees_east"}),
        },
        attrs={**ATTRS, "frequency": frequency, "grid": f"lon/lat {step} degrees"},
    )
    return ds


def healpix(name: str, times: pd.DatetimeIndex, frequency: str, nside: int) -> xr.Dataset:
    cells = np.arange(healpy.nside2npix(nside))
    lon, lat = healpy.pix2ang(nside, cells, nest=True, lonlat=True)
    make = temperature if name == "tas" else precipitation
    data = variable(name, make(lat, lon, times), ("time", "cell"))
    data.attrs["grid_mapping"] = "crs"
    ds = xr.Dataset(
        {name: data},
        coords={
            "time": times,
            "cell": ("cell", cells, {"long_name": "HEALPix cell index (nested)"}),
            "lat": ("cell", lat, {"standard_name": "latitude", "units": "degrees_north"}),
            "lon": ("cell", lon, {"standard_name": "longitude", "units": "degrees_east"}),
            "crs": (
                (),
                0,
                {
                    "grid_mapping_name": "healpix",
                    "healpix_nside": nside,
                    "healpix_order": "nest",
                    "refinement_level": int(np.log2(nside)),
                },
            ),
        },
        attrs={**ATTRS, "frequency": frequency, "grid": f"HEALPix nside {nside} nested"},
    )
    return ds


def write(ds: xr.Dataset, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    encoding = {name: ENCODING for name in ds.data_vars}
    encoding["time"] = {"units": "hours since 2000-01-01", "calendar": "standard"}
    ds.to_netcdf(path, encoding=encoding)
    print(f"{path.relative_to(HERE)}: {path.stat().st_size // 1024} kB")


def main() -> None:
    monthly = pd.date_range("2000-01-01", periods=12, freq="MS") + pd.Timedelta(days=15)
    daily = pd.date_range("2000-01-01", periods=31, freq="D") + pd.Timedelta(hours=12)
    write(lonlat("tas", monthly, "mon"), HERE / "lonlat" / "tas_mon_2000.nc")
    write(lonlat("pr", daily, "day"), HERE / "lonlat" / "pr_day_2000-01.nc")
    write(healpix("tas", monthly, "mon", 8), HERE / "healpix" / "tas_mon_2000_nside8.nc")
    write(healpix("tas", monthly, "mon", 32), HERE / "healpix" / "tas_mon_2000_nside32.nc")
    write(healpix("pr", daily, "day", 16), HERE / "healpix" / "pr_day_2000-01_nside16.nc")


if __name__ == "__main__":
    main()
