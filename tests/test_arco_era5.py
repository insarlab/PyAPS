#!/usr/bin/env python3
"""End-to-end credential-free ARCO-ERA5 download and tropospheric delay test."""
import os
import tempfile
import numpy as np
import pyaps3 as pa


def main():
    print("------------------------------------------------")
    print(f"import pyaps3 from {pa.__file__}")
    print("------------------------------------------------")
    with tempfile.TemporaryDirectory(prefix="pyaps_arco_test_") as tmpdir:
        snwe = (30, 40, 120, 140)
        flist = pa.ECMWFdload(["20200601"], hr="14", filedir=tmpdir, model="ERA5_ARCO", snwe=snwe)
        f_nc = flist[0]
        assert os.path.isfile(f_nc), f"Missing downloaded file: {f_nc}"
        print(f"Downloaded ARCO-ERA5 regional NetCDF: {os.path.basename(f_nc)} ({os.path.getsize(f_nc)/1024:.1f} KB)")

        lat, lon = np.meshgrid(np.linspace(33.0, 37.0, 10), np.linspace(126.0, 134.0, 10), indexing="ij")
        dem = np.linspace(50.0, 1500.0, 10)[None, :] * np.ones((10, 1))
        inc = np.full_like(dem, 35.0)

        for del_type in ("comb", "dry", "wet"):
            aps = pa.PyAPS(f_nc, dem=dem, lat=lat, lon=lon, inc=inc, grib="ERA5_ARCO", humidity="Q", Del=del_type, verb=False)
            d = np.zeros_like(dem)
            aps.getdelay(d)
            assert np.all(np.isfinite(d)) and float(np.mean(d)) > 0.0, f"Unexpected {del_type} delay: {d}"
            print(f"  Del={del_type:<4s}: mean={d.mean():.4f} m, range=[{d.min():.4f}, {d.max():.4f}] m")

    print("------------------------------------------------")
    print("ARCO-ERA5 download & delay calculation OK!")
    print("------------------------------------------------")


if __name__ == "__main__":
    main()
