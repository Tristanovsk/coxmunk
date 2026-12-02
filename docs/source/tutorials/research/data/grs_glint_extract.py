"""Extract the sunglint retrieved by GRSprocessor at AERONET-OC sites, one row per Sentinel-2 scene.

Produces ``grs_glint_aeronet_oc.csv``, read by the ``heavy_tailed_slopes`` notebook. The GRS products
themselves are not part of this package; this script documents how the table was made.

Input: GRS 3.2.0.dev0+3fa9d33 L2A subsets (15 x 15 pixels at 20 m) around the sites, one netCDF file per
scene, ``<root>/<site>/<version>/*.nc``, with ``BRDFg`` (glint reflectance at 2190 nm retrieved from the
SWIR, no wind used), ``wind`` (CAMS), ``sza``, ``vza``, ``raa`` (180 deg = specular direction), ``aot550``
and the bit-field ``flags``.

Pixels kept: water index set (bit 3 or 4), none of nodata, cirrus, OmniCloudMask cloud or shadow, snow,
ice (bits 0, 5, 6, 11, 12, 13, 21, 22); ``high_swir`` (bit 7) is kept, since bright glint sets it.
Scenes with fewer than 20 such pixels are dropped. Columns are medians over the kept pixels
(``brdfg_p16``/``brdfg_p84``: 16th/84th percentiles of BRDFg).

Usage: python grs_glint_extract.py [root] [version]
"""
import glob
import os
import sys

import numpy as np
import pandas as pd
import xarray as xr

ROOT = sys.argv[1] if len(sys.argv) > 1 else '/data/grs/validation/aeronet_oc'
VERSION = sys.argv[2] if len(sys.argv) > 2 else '3.2.0.dev0+3fa9d33'
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'grs_glint_aeronet_oc.csv')
MIN_PIX = 20
BAD_BITS = (0, 5, 6, 11, 12, 13, 21, 22)
WATER_BITS = (3, 4)


def any_bit(flags, bits):
    out = np.zeros(flags.shape, bool)
    for b in bits:
        out |= (flags >> b) & 1 == 1
    return out


def scene_row(path, site):
    ds = xr.open_dataset(path)
    flags = ds.flags.values.astype(np.uint32)
    g = ds.BRDFg.values
    ok = any_bit(flags, WATER_BITS) & ~any_bit(flags, BAD_BITS) & np.isfinite(g) & np.isfinite(ds.wind.values)
    if ok.sum() < MIN_PIX:
        return None
    med = {v: float(np.nanmedian(ds[v].values[ok])) for v in ('BRDFg', 'wind', 'sza', 'vza', 'raa', 'aot550')}
    p16, p84 = np.nanpercentile(g[ok], [16, 84])
    return dict(site=site, date=os.path.basename(path).split('_')[2][:8], npix=int(ok.sum()),
                brdfg=float(f"{med['BRDFg']:.4g}"), brdfg_p16=float(f'{p16:.4g}'), brdfg_p84=float(f'{p84:.4g}'),
                wind=round(med['wind'], 3), sza=round(med['sza'], 3), vza=round(med['vza'], 3),
                raa=round(med['raa'], 3), aot550=round(med['aot550'], 4))


def main():
    rows = []
    for d in sorted(glob.glob(f'{ROOT}/*/{VERSION}')):
        site = d.split('/')[-2]
        for f in sorted(glob.glob(f'{d}/*.nc')):  # *.nc.nowater files are skipped
            r = scene_row(f, site)
            if r is not None:
                rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(OUT, index=False)
    print(f'{len(df)} scenes, {df.site.nunique()} sites -> {OUT}')


if __name__ == '__main__':
    main()
