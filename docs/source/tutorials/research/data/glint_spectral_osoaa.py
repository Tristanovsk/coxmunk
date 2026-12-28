"""Extract of the OSOAA runs for the glint_spectral_uncertainty notebook: ``glint_spectral_osoaa.csv``.

OSOAA (Chami et al., 2015), vector successive orders of scattering, plane-parallel atmosphere over a black ocean
with a Cox-Munk rough surface (isotropic Gaussian slopes, wind 5 m/s, Smith shadowing), aerosol optical depth 0.1 at
550 nm (lognormal Mie model, real index 1.45, imaginary 0.001, median radius 0.8 um, sigma 0.6), the refractive
index of sea water at each wavelength (15 degC, 33 PSU, composite of Harmel et al., 2018). Each wavelength is run
with two builds of OSOAA: the diffuse field only, and with the direct reflection of the sun beam by the waves; their
difference is the direct glint of OSOAA, the term that coxmunk models.

Columns: wavelength (nm), sza, vza, azi (deg; OSOAA azimuth: 0 toward the specular point, so the coxmunk azimuth
is 180 - azi), I_direct, Q_direct, U_direct (direct glint at the top of the atmosphere, reflectance pi L / (mu_s E0),
Stokes parameters in the meridian plane of OSOAA), R_diffuse (diffuse field at the top of the atmosphere, same
units), tau (total optical depth of the atmosphere), n_sea (refractive index of the run).

The look-up tables are on the workstation where they were computed (paths below); this script documents the
extract and is not run by the docs build.

Usage::

    python glint_spectral_osoaa.py
"""
import glob
import os

import netCDF4
import numpy as np
import pandas as pd

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'glint_spectral_osoaa.csv')
R = '/data/vrtc/lut/research'
DIRS = {'normal': [f'{R}/glint_spectral/normal', f'{R}/glint_tail/normal', f'{R}/glint_forward_peak/sea'],
        'direct': [f'{R}/glint_spectral/direct', f'{R}/glint_tail/direct']}
WLS = [0.443, 0.49, 0.56, 0.665, 0.865, 1.61, 2.2]
TAG = '_aot0.1_aero_rg0.80_sig0.60_nr1.45_ni-0.0010_HR8.0_ws5_wl{wl:.3f}_pressure1015.2_slopecm_iso_sh_V.nc'
SZA = [10., 30., 50., 70.]
AZI = [0., 30., 60., 90., 135., 180.]
VZA_MAX = 75.


def lut(build, wl):
    files = [f for d in DIRS[build] for f in glob.glob(f'{d}/osoaa_nosea{TAG.format(wl=wl)}')]
    if len(files) != 1:
        raise FileNotFoundError(f'{build} {wl}: {files}')
    return files[0]


def read(path):
    with netCDF4.Dataset(path) as d:
        up = d['stokes/up']
        k = int(np.argmax(up['z'][:]))                    # top of the atmosphere
        st = {s: np.asarray(up[s][k]) for s in 'IQU'}     # (sza, vza, azi)
        atm = d['profile/atmosphere']
        z, ext = np.asarray(atm['z'][:]), np.asarray(atm['TOT_ext'][:])
        return (np.asarray(d['sza'][:]), np.asarray(up['vza'][:]), np.asarray(up['azi'][:]), st,
                float(np.interp(0., np.sort(z), ext[np.argsort(z)])), float(d.getncattr('SEA.Ind')))


rows = []
for wl in WLS:
    try:
        normal, direct = lut('normal', wl), lut('direct', wl)
    except FileNotFoundError as e:
        print('skipped (not computed yet):', e)
        continue
    sza, vza, azi, sn, tau, n = read(normal)
    sza_d, vza_d, azi_d, sd, tau_d, n_d = read(direct)
    assert np.allclose(sza, sza_d) and np.allclose(vza, vza_d) and np.allclose(azi, azi_d) and n == n_d
    mu0 = np.cos(np.radians(sza))[:, None, None]
    for i, s in enumerate(sza):
        if s not in SZA:
            continue
        for k, a in enumerate(azi):
            if not np.any(np.isclose(a, AZI)):
                continue
            for j, v in enumerate(vza):
                if v > VZA_MAX:
                    continue
                d = {c: (sd[c] - sn[c])[i, j, k] / mu0[i, 0, 0] for c in 'IQU'}
                rows.append(dict(wavelength=round(1e3 * wl), sza=s, vza=v, azi=a, I_direct=d['I'], Q_direct=d['Q'],
                                 U_direct=d['U'], R_diffuse=sn['I'][i, j, k] / mu0[i, 0, 0], tau=tau, n_sea=n))
pd.DataFrame(rows).to_csv(OUT, index=False, float_format='%.6e')
print(len(rows), 'rows ->', OUT)
