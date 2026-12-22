"""Multiple scattering check of the glint_adjacency notebook with SMART-G (Ramon et al., 2019), on a GPU.

Produces ``glint_adjacency_smartg.csv``, read by the ``glint_adjacency`` notebook; SMART-G itself is not a
dependency of coxmunk, and this script documents how the table was made.

The atmosphere is the one of the single-scattering kernel of the notebook: Rayleigh optical depth of Hansen and
Travis (1974) in an exponential profile of scale height 8 km, no depolarization; aerosol optical depth 0.1 at
550 nm (Angstrom exponent 1), Henyey-Greenstein phase function of asymmetry 0.7 (F11 = F33, F21 = F34 = 0: it does
not polarize), scale height 2 km, no absorption. Every run is made twice: scalar (``polarization='scalar'``) and
vector (``'vector'``, Stokes I, Q, U, V; the Rayleigh matrix and the Fresnel matrix of the facets polarize). The sea is the isotropic Cox-Munk BRDF (5 m/s, refractive index
1.334, with shadowing), reflection only. Backward mode, plane parallel; the Sun directions are local estimates.

Two surfaces, with the same random seed, so that the photon paths are the same until they reach the sea outside
the target pixel:

* ``A``: the rough sea everywhere;
* ``B``: the rough sea only in a disk of radius 10 m around the target pixel, black outside (SMART-G environment
  ``env=1``, albedo 0).

``A - B`` is the light reflected at least once by the sea outside the pixel. With ``s_max=2`` (one scattering and
one reflection) it is the single-scattering adjacency glint of the notebook's kernel; without limit it has all the
orders of scattering. Two quantities:

* ``toa``: reflectance at the top of the atmosphere for a sensor at a zenith angle of 5 deg that sees the target
  pixel, the Sun at 90 deg (across) or 180 deg (specular side) of relative azimuth;
* ``flux``: downwelling planar irradiance at the surface, divided by mu_s (SMART-G normalization): ``A - B`` is the
  light of the glint of the surroundings scattered back down, ``B`` the skylight (direct beam excluded).

Columns ``uniform_sea``, ``pixel_only`` and ``outside`` are the Stokes I of A, B and A - B; in the vector runs at the
top of the atmosphere, ``uniform_q``, ``uniform_u``, ``outside_q`` and ``outside_u`` are the Q and U of A and A - B
(SMART-G frame; the degree of linear polarization sqrt(Q^2 + U^2) / I does not depend on it).

Usage (GPU; about 12 min for 1e9 photons per run)::

    E=~/anaconda3/envs/smartg
    PATH=$E/bin:$PATH CUDA_HOME=$E SMARTG_DIR_AUXDATA=~/.cache/smartg_auxdata $E/bin/python glint_adjacency_smartg.py [n_photons]
"""
import os
import sys
import time

import numpy as np
import pandas as pd
from smartg.albedo import AlbedoCst
from smartg.atmosphere import Atm1D, AerUser
from smartg.sensor import Sensor
from smartg.smartg import LocalEstimate, Smartg
from smartg.surface import Environment, RoughSurface

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'glint_adjacency_smartg.csv')
N_PHOTONS = float(sys.argv[1]) if len(sys.argv) > 1 else 1e9
SEED = 20261221
WLS = [490., 865., 1610., 2190.]
SZAS = [30., 50., 70.]
VZA, VAZI, WIND, AOT550 = 5., 90., 5., 0.1
RAA = {90.: 0., 180.: 270.}        # relative azimuth (coxmunk convention) -> Sun azimuth (SMART-G LE) for VAZI = 90
PIXEL_RADIUS = 0.01                # km
H_TOA = 100.
GRID = np.concatenate([np.arange(100., 20., -5.), np.arange(20., 4., -1.), np.arange(4., 0., -0.25), [0.]])
H_R, H_A, G = 8., 2., 0.7


def optical_depths(wl, aot550=AOT550, angstrom=1.0):
    l = wl / 1e3
    return 0.008569 * l ** -4 * (1 + 0.0113 * l ** -2 + 0.00013 * l ** -4), aot550 * (wl / 550.) ** -angstrom


def atmosphere(wls):
    wls = np.asarray(wls, dtype=float)
    tr = np.array([optical_depths(w)[0] for w in wls])
    ta = np.array([optical_depths(w)[1] for w in wls])
    cum = tr[:, None] * (np.exp(-GRID[None, :] / H_R) - np.exp(-GRID[0] / H_R))
    dtau = np.diff(np.concatenate([np.zeros((len(wls), 1)), cum], axis=1), axis=1)
    theta = np.linspace(0., 180., 3601)
    c = np.cos(np.radians(theta))
    hg = (1 - G ** 2) / (1 + G ** 2 - 2 * G * c) ** 1.5
    hg *= 2 / np.trapezoid(hg * np.sin(np.radians(theta)), np.radians(theta))
    phase = np.zeros((1, len(wls), 4, theta.size))
    phase[:, :, 0] = hg
    phase[:, :, 2] = hg
    aer = AerUser(aod=ta[None, :], ssa=np.ones((1, len(wls))), phase=phase, hum=np.array([0.]),
                  wavelength=wls, theta=theta, h_mix_min=0., h_mix_max=GRID[0], z_mix=H_A)
    return Atm1D('afglus', comp=[aer], grid=GRID, prof_ray=dtau, prof_abs=np.zeros((len(wls), GRID.size)))


def run(kind, surface_case, s_max, polarization):
    if kind == 'toa':
        dh = H_TOA * np.tan(np.radians(VZA))
        sensor = Sensor(pos_x=dh * np.cos(np.radians(VAZI)), pos_y=dh * np.sin(np.radians(VAZI)), pos_z=H_TOA,
                        th_deg=180. - VZA, ph_deg=VAZI + 180., loc='ATMOS')
        le = LocalEstimate(th_deg=SZAS, phi_deg=list(RAA.values()))
    else:
        sensor = Sensor(pos_z=0., loc='ATMOS', th_deg=0., ph_deg=0., fov=90., sensor_type=1)
        le = LocalEstimate(th_deg=SZAS, phi_deg=[0.])
    env = (Environment(env=1, env_size=PIXEL_RADIUS, x0=0., y0=0., alb=AlbedoCst(0.))
           if surface_case == 'B' else None)
    m = Smartg(back=True, double=True).run(
        wavelength=WLS, atmosphere=atmosphere(WLS),
        surface=RoughSurface(wind=WIND, brdf=True, nh2o=1.334, wave_shadow=True), environment=env,
        sensor=sensor, le=le, n_photons=N_PHOTONS, seed=SEED, depol=0., polarization=polarization, progress=False,
        **({} if s_max is None else dict(s_max=s_max)))
    return {s: m[f'{s}_up (TOA)'].values.reshape(len(WLS), -1, len(SZAS)) for s in 'IQU'}


rows = []
for polarization in (False, True):
    for kind in ('toa', 'flux'):
        for s_max, order in ((2, 'single'), (None, 'all')):
            t = time.time()
            a, b = run(kind, 'A', s_max, polarization), run(kind, 'B', s_max, polarization)
            print('vector' if polarization else 'scalar', kind, order, f'{time.time() - t:.0f} s', flush=True)
            raas = list(RAA) if kind == 'toa' else [np.nan]
            stokes = polarization and kind == 'toa'
            for i, wl in enumerate(WLS):
                for j, raa in enumerate(raas):
                    for k, sza in enumerate(SZAS):
                        ijk = i, j, k
                        rows.append(dict(
                            polarization='vector' if polarization else 'scalar', quantity=kind, order=order,
                            wavelength=wl, sza=sza, raa=raa, uniform_sea=a['I'][ijk], pixel_only=b['I'][ijk],
                            outside=a['I'][ijk] - b['I'][ijk],
                            uniform_q=a['Q'][ijk] if stokes else np.nan, uniform_u=a['U'][ijk] if stokes else np.nan,
                            outside_q=a['Q'][ijk] - b['Q'][ijk] if stokes else np.nan,
                            outside_u=a['U'][ijk] - b['U'][ijk] if stokes else np.nan))
df = pd.DataFrame(rows)
df.attrs['n_photons'] = N_PHOTONS
df.to_csv(OUT, index=False, float_format='%.6e')
with open(OUT, 'a') as f:
    f.write(f'# SMART-G backward, {N_PHOTONS:.0e} photons per run, seed {SEED}; see glint_adjacency_smartg.py\n')
print('written', OUT)
