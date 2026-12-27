############################################################
# Program is part of PyAPS                                 #
# ARCO-ERA5 (Google Cloud Public Dataset) Backend          #
# Author: Mohammad Mohseni Aref                            #
############################################################
"""Google Research ARCO-ERA5 (GCS Zarr) downloader and reader for PyAPS3.

Provides direct, anonymous, credential-free access to 0.25 deg, 1-hourly,
37-pressure-level ERA5 / ERA5T data hosted on Google Cloud Storage:
    gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3

No ECMWF CDS API account, ~/.cdsapirc file, or queue wait is required.
Optional dependencies: ``xarray``, ``zarr<3``, ``gcsfs``, ``netCDF4``.
"""
from __future__ import annotations

import math
import os
import numpy as np
import pyaps3 as pa


ARCO_ERA5_URI = "gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"


def _subset_lat_lon(ds, snwe):
    """Slice ARCO-ERA5 (lat 90..-90, lon 0..360) cleanly to ``(south, north, west, east)``."""
    import xarray as xr

    if snwe is None:
        return ds
    s, n, w, e = snwe
    lat_vals = ds["latitude"].values
    if lat_vals[0] > lat_vals[-1]:
        ds = ds.sel(latitude=slice(n, s))
    else:
        ds = ds.sel(latitude=slice(s, n))

    w360 = w % 360.0
    e360 = e % 360.0
    if w360 <= e360:
        ds = ds.sel(longitude=slice(w360, e360))
    else:
        part1 = ds.sel(longitude=slice(w360, 360.0))
        part2 = ds.sel(longitude=slice(0.0, e360))
        ds = xr.concat([part1, part2], dim="longitude")
    return ds


def ARCOdload(bdate, hr, filedir, snwe=None, flist=None, uri=ARCO_ERA5_URI):
    """Download regional ERA5 pressure-level NetCDF slices from Google Research ARCO-ERA5.

    Drop-in credential-free replacement for ``ECMWFdload(..., model='ERA5')``.

    Args:
        bdate (list[str]): list of dates in ``YYYYMMDD`` format.
        hr (str): UTC hour in ``HH`` format (e.g. ``'14'`` or ``'18'``).
        filedir (str): output directory for cached regional NetCDF files.
        snwe (tuple[float, float, float, float], optional): ``(S, N, W, E)`` bounding box in deg.
        flist (list[str], optional): explicit list of output filenames.
        uri (str): GCS Zarr store URI.

    Returns:
        list[str]: paths to downloaded/cached regional NetCDF files.
    """
    import xarray as xr

    os.makedirs(filedir, exist_ok=True)
    if snwe is not None:
        s, n, w, e = snwe
        snwe = (int(math.floor(s)), int(math.ceil(n)), int(math.floor(w)), int(math.ceil(e)))

    hr_str = f"{int(str(hr)[:2]):02d}"
    if not flist:
        fbase = os.path.join(filedir, "ERA5_ARCO")
        flist = []
        for day in bdate:
            fname = fbase + (pa.utils.snwe2str(snwe) if snwe is not None else "") + f"_{day}_{hr_str}.nc"
            flist.append(fname)

    missing = [(i, day, flist[i]) for i, day in enumerate(bdate) if not os.path.isfile(flist[i])]
    if not missing:
        return flist

    vars_req = ["geopotential", "temperature", "specific_humidity"]
    print(f"INFO: Opening Google Research ARCO-ERA5 Zarr store (anonymous GCS, no credentials): {uri}")
    ds = xr.open_zarr(uri, chunks=None, storage_options={"token": "anon"})
    ds_sub = _subset_lat_lon(ds[vars_req], snwe)

    for i, day, fname in missing:
        t_iso = f"{day[0:4]}-{day[4:6]}-{day[6:8]}T{hr_str}:00:00"
        print(f"Downloading {i+1} of {len(bdate)} from ARCO-ERA5: {fname} ({t_iso} UTC)")
        sub_t = ds_sub.sel(time=np.datetime64(t_iso)).load()
        tmp_nc = fname + ".part"
        sub_t.to_netcdf(tmp_nc)
        os.replace(tmp_nc, fname)

    return flist


def get_arco_era5(fname, minlat, maxlat, minlon, maxlon, cdic, humidity="Q", verbose=False):
    """Read an ARCO-ERA5 regional NetCDF file into PyAPS3's 3D ``(nlvls, nlat, nlon)`` format."""
    import xarray as xr

    if verbose:
        print(f"PROGRESS: READING ARCO-ERA5 NETCDF FILE {fname}")

    with xr.open_dataset(fname) as ds:
        lats = np.asarray(ds["latitude"].values, dtype=np.float64)
        lons = np.asarray(ds["longitude"].values, dtype=np.float64)
        lons_180 = ((lons + 180.0) % 360.0) - 180.0

        lev_name = "level" if "level" in ds.coords else "pressure_level"
        lvls_hpa = np.asarray(ds[lev_name].values, dtype=np.float64)
        lev_ord = np.argsort(lvls_hpa)
        lvls_pa = lvls_hpa[lev_ord] * 100.0

        lat_idx = np.where((lats >= minlat) & (lats <= maxlat))[0]
        lon_idx = np.where((lons_180 >= minlon) & (lons_180 <= maxlon))[0]
        if len(lat_idx) < 2:
            lat_idx = np.arange(len(lats))
        if len(lon_idx) < 2:
            lon_idx = np.arange(len(lons_180))

        lats_sub = lats[lat_idx]
        lons_sub = lons_180[lon_idx]
        if len(lats_sub) > 1 and lats_sub[0] < lats_sub[-1]:
            lat_idx = lat_idx[::-1]
            lats_sub = lats_sub[::-1]
        lon_ord = np.argsort(lons_sub)
        lon_idx = lon_idx[lon_ord]
        lons_sub = lons_sub[lon_ord]

        lon2d, lat2d = np.meshgrid(lons_sub, lats_sub)

        def _extract_3d(var_name: str) -> np.ndarray:
            arr = np.asarray(ds[var_name].values, dtype=np.float64)
            if arr.ndim == 4:
                arr = arr[0]
            return arr[np.ix_(lev_ord, lat_idx, lon_idx)]

        gph = _extract_3d("geopotential") / cdic["g"]
        tmp = _extract_3d("temperature")
        q = _extract_3d("specific_humidity")

        alpha = cdic["Rv"] / cdic["Rd"]
        vpr = q * lvls_pa[:, None, None] * alpha / (1.0 + (alpha - 1.0) * q)

        if verbose:
            print(f"Grid size: ({len(lvls_pa)}, {lat2d.shape[0]}, {lat2d.shape[1]})")

        return lvls_pa, lat2d, lon2d, gph, tmp, vpr
