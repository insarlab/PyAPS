############################################################
# Program is part of PyAPS                                 #
# ARCO-ERA5 (Google Cloud Public Dataset) Backend          #
# Author: Mohammad Mohseni Aref                            #
############################################################
"""
Google Research ARCO-ERA5 (GCS Zarr) downloader and reader for PyAPS3.

Provides direct, anonymous, credential-free access to 0.25 deg, 1-hourly,
37-pressure-level ERA5 / ERA5T data hosted on Google Cloud Storage:
    gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3

Note: the ``-v3`` suffix in the bucket path is Google's ARCO-ERA5 dataset
revision 3 (stored in Zarr v2 format).

No ECMWF CDS API account, ``~/.cdsapirc`` file, or queue wait is required.
Install optional dependencies via ``pip install "pyaps3[arco]"``
(``xarray``, ``zarr>=2.16``, ``gcsfs``, ``netCDF4``).
"""
from __future__ import annotations

import hashlib
import math
import os
import tempfile
from urllib.parse import urlparse
import numpy as np
import pyaps3 as pa


ARCO_ERA5_URI = "gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
_ALLOWED_URI_SCHEMES = ("gs",)
_ALLOWED_URI_BUCKETS = ("gcp-public-data-arco-era5",)
_GCS_ANON_STORAGE_OPTS = {"token": "anon"}  # nosec B105 (public anonymous GCS access)


def _validate_arco_uri(uri: str) -> str:
    """Restrict remote Zarr URI to the trusted public ARCO-ERA5 GCS bucket."""
    parsed = urlparse(uri)
    if (
        parsed.scheme not in _ALLOWED_URI_SCHEMES
        or parsed.netloc not in _ALLOWED_URI_BUCKETS
        or parsed.username
        or parsed.password
        or parsed.query
        or parsed.fragment
    ):
        raise ValueError(
            "ARCO-ERA5 URI must be an anonymous 'gs://gcp-public-data-arco-era5/...' path "
            "without credentials or query parameters."
        )
    return uri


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

    # Preserve full global longitude grid when span covers >= 360 degrees
    if (e - w) >= 360.0:
        return ds

    w360 = w % 360.0
    e360 = e % 360.0
    if w360 <= e360:
        ds = ds.sel(longitude=slice(w360, e360))
    else:
        part1 = ds.sel(longitude=slice(w360, 360.0))
        part2 = ds.sel(longitude=slice(0.0, e360))
        ds = xr.concat([part1, part2], dim="longitude")
    return ds


def _is_valid_cache_hit(fname: str, expected_uri: str, expected_humid_var: str) -> bool:
    """Return True if ``fname`` exists and matches the requested ARCO URI and humidity variable."""
    import xarray as xr

    if not os.path.isfile(fname):
        return False
    try:
        with xr.open_dataset(fname) as ds:
            cached_uri = ds.attrs.get("arco_era5_uri")
            if cached_uri is not None and cached_uri != expected_uri:
                return False
            return expected_humid_var in ds.data_vars
    except Exception:
        return False


def ARCOdload(bdate, hr, filedir, snwe=None, flist=None, humidity="Q", uri=ARCO_ERA5_URI):
    """
    Download regional ERA5 pressure-level NetCDF slices from Google Research ARCO-ERA5.

    Drop-in credential-free replacement for ``ECMWFdload(..., model='ERA5')``.

    Parameters
    ----------
    bdate : list of str
        List of dates in ``YYYYMMDD`` format.
    hr : str
        UTC hour in ``HH`` format (e.g. ``'14'`` or ``'18'``).
    filedir : str
        Output directory for cached regional NetCDF files.
    snwe : tuple of float, optional
        ``(S, N, W, E)`` bounding box in degrees.
    flist : list of str, optional
        Explicit list of unique output filenames.
    humidity : str, optional
        Humidity variable mode, ``'Q'`` (specific humidity, default) or ``'R'``
        (relative humidity, if present in the store).
    uri : str, optional
        Trusted GCS Zarr store URI under ``gs://gcp-public-data-arco-era5/``.

    Returns
    -------
    flist : list of str
        Paths to downloaded/cached regional NetCDF files.

    """
    import xarray as xr

    humidity = humidity.upper()
    if humidity not in ("Q", "R"):
        raise ValueError(f"Unknown humidity field for ARCO-ERA5: {humidity!r}; expected 'Q' or 'R'.")

    safe_uri = _validate_arco_uri(uri)
    os.makedirs(filedir, exist_ok=True)
    if snwe is not None:
        s, n, w, e = snwe
        snwe = (int(math.floor(s)), int(math.ceil(n)), int(math.floor(w)), int(math.ceil(e)))

    hr_str = f"{int(str(hr)[:2]):02d}"
    uri_suffix = ""
    if safe_uri != ARCO_ERA5_URI:
        uri_suffix = "_" + hashlib.sha256(safe_uri.encode("utf-8")).hexdigest()[:8]

    if not flist:
        fbase = os.path.join(filedir, f"ERA5_ARCO{uri_suffix}")
        flist = []
        for day in bdate:
            fname = fbase + (pa.utils.snwe2str(snwe) if snwe is not None else "") + f"_{day}_{hr_str}.nc"
            flist.append(fname)
    else:
        if len(flist) != len(bdate):
            raise ValueError(f"Length of flist ({len(flist)}) must match bdate ({len(bdate)}).")
        norm_paths = [os.path.abspath(p) for p in flist]
        if len(set(norm_paths)) != len(norm_paths):
            raise ValueError("Duplicate output paths detected in flist; each date requires a distinct file.")

    humid_var = "specific_humidity" if humidity == "Q" else "relative_humidity"
    missing = [
        (i, day, flist[i])
        for i, day in enumerate(bdate)
        if not _is_valid_cache_hit(flist[i], safe_uri, humid_var)
    ]
    if not missing:
        return flist

    vars_req = ["geopotential", "temperature", humid_var]
    print("INFO: Opening Google Research ARCO-ERA5 Zarr store (anonymous GCS, no credentials).")

    with xr.open_zarr(safe_uri, chunks=None, storage_options=_GCS_ANON_STORAGE_OPTS) as ds:
        if humid_var not in ds.data_vars:
            raise ValueError(
                f"Variable {humid_var!r} is not present in the ARCO-ERA5 store; use humidity='Q'."
            )
        ds_sub = _subset_lat_lon(ds[vars_req], snwe)

        for i, day, fname in missing:
            t_iso = f"{day[0:4]}-{day[4:6]}-{day[6:8]}T{hr_str}:00:00"
            print(f"Downloading {i+1} of {len(bdate)} from ARCO-ERA5: {fname} ({t_iso} UTC)")
            sub_t = ds_sub.sel(time=np.datetime64(t_iso)).load()
            sub_t.attrs["arco_era5_uri"] = safe_uri

            out_dir = os.path.dirname(os.path.abspath(fname))
            os.makedirs(out_dir, exist_ok=True)
            fd, tmp_nc = tempfile.mkstemp(prefix=".arco_", suffix=".nc.part", dir=out_dir)
            os.close(fd)
            try:
                sub_t.to_netcdf(tmp_nc)
                os.replace(tmp_nc, fname)
            except Exception:
                if os.path.exists(tmp_nc):
                    os.unlink(tmp_nc)
                raise

    return flist


def get_arco_era5(fname, minlat, maxlat, minlon, maxlon, cdic, humidity="Q", verbose=False):
    """Read an ARCO-ERA5 regional NetCDF file into PyAPS3's 3D ``(nlvls, nlat, nlon)`` format."""
    import xarray as xr
    from pyaps3 import era

    humidity = humidity.upper()
    if humidity not in ("Q", "R"):
        raise ValueError(f"Unknown humidity field in get_arco_era5: {humidity!r}; expected 'Q' or 'R'.")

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

        # Add periodic +180 deg wrap column when -180 deg is present so +180 deg pixels interpolate cleanly
        wrap_180 = bool(len(lons_sub) > 0 and np.isclose(lons_sub[0], -180.0) and not np.isclose(lons_sub[-1], 180.0))
        if wrap_180:
            lons_sub = np.append(lons_sub, 180.0)

        lon2d, lat2d = np.meshgrid(lons_sub, lats_sub)

        def _extract_3d(var_name: str) -> np.ndarray:
            arr = np.asarray(ds[var_name].values, dtype=np.float64)
            if arr.ndim == 4:
                arr = arr[0]
            out = arr[np.ix_(lev_ord, lat_idx, lon_idx)]
            if wrap_180:
                out = np.concatenate([out, out[:, :, :1]], axis=2)
            return out

        gph = _extract_3d("geopotential") / cdic["g"]
        tmp = _extract_3d("temperature")

        if humidity == "Q":
            if "specific_humidity" not in ds:
                raise KeyError("Dataset does not contain 'specific_humidity' for humidity='Q'.")
            q = _extract_3d("specific_humidity")
            alpha = cdic["Rv"] / cdic["Rd"]
            vpr = q * lvls_pa[:, None, None] * alpha / (1.0 + (alpha - 1.0) * q)
        else:
            if "relative_humidity" not in ds:
                raise KeyError(
                    "Dataset does not contain 'relative_humidity' for humidity='R'. "
                    "Re-download with humidity='R' or pass humidity='Q'."
                )
            rh = _extract_3d("relative_humidity") / 100.0
            esat = era.cc_era(tmp.ravel(), cdic).reshape(tmp.shape)
            vpr = rh * esat

        if verbose:
            print(f"Grid size: ({len(lvls_pa)}, {lat2d.shape[0]}, {lat2d.shape[1]})")

        return lvls_pa, lat2d, lon2d, gph, tmp, vpr
