import os
import time

import numpy as np
import pytest

from coxmunk import sunglint

DATA = os.path.join(os.path.dirname(__file__), 'data')
REF = np.load(os.path.join(DATA, 'reference_1.3.1.npz'))
GEOMS = REF['geometry']
TILTS = REF['tilts']

import sys  # noqa: E402
sys.path.insert(0, DATA)
from make_reference import CASES  # noqa: E402

# The tilted-plane geometry is now computed with explicit rotations instead of 3x3 matrix products: the
# results differ by round-off, below 1e-12 of the glint. Components that vanish (U, V, Q near the principal
# plane) are therefore compared with the size of the Stokes vector, I (or R_11 for the Fresnel column).
RTOL = 1e-10  # one ulp of input moves I and P by up to ~2e-12: margin for other math libraries
# U (column 2: U or R_31) in the principal plane is 0 in theory, but computed through arccos(cos sigma) with
# cos sigma = +-1, which turns a one-ulp difference of the math library into ~sqrt(eps) ~ 1.5e-8 rad: U is
# then a platform-dependent noise of order 1e-8 of I, in 1.3.1 as in 1.4.0. Bound it at 1e-6 of I.
RTOL_U = 1e-6


def assert_matches(new, ref, n_scaled=None):
    """Compare outputs (..., k). The first `n_scaled` columns are compared relative to column 0 (I or R_11),
    the other ones relative to themselves. NaN must be at the same places."""
    new, ref = np.atleast_2d(np.asarray(new, float)), np.atleast_2d(np.asarray(ref, float))
    same_nan = np.isnan(ref) == np.isnan(new)
    assert same_nan.all(), f'{(~same_nan).sum()} NaN mismatches'
    n_scaled = ref.shape[-1] if n_scaled is None else n_scaled
    ok = ~np.isnan(ref)
    col = np.arange(ref.shape[-1])
    scale = np.where(col < n_scaled, np.abs(ref[..., :1]), np.abs(ref))
    rtol = np.where((col == 2) & (n_scaled > 2), RTOL_U, RTOL)
    err = np.abs(new - ref)
    bad = ok & (err > rtol * scale)
    assert not bad.any(), f'{bad.sum()} values differ, worst {np.max(np.where(bad, err / np.maximum(scale, 1e-300), 0)):.1e}'


PARAMS = [(ic, it, shadow) for ic in range(len(CASES)) for it in range(len(TILTS)) for shadow in (False, True)]


@pytest.mark.parametrize('ic,it,shadow', PARAMS)
def test_vectorized_equals_scalar_reference(ic, it, shadow):
    stats, ws, wazi, kw = CASES[ic]
    tilt, tilt_azi = TILTS[it]
    sza, vza, azi = GEOMS.T
    out = sunglint(sza, vza, azi, tilt=tilt, tilt_azi=tilt_azi).sunglint(ws, wazi, stats=stats, shadow=shadow, **kw)
    assert_matches(np.stack(out, -1), REF[f'iquv_{ic}_{it}_{int(shadow)}'])


@pytest.mark.parametrize('ic,it', [(ic, it) for ic in range(len(CASES)) for it in range(len(TILTS))])
def test_vectorized_check_output(ic, it):
    stats, ws, wazi, kw = CASES[ic]
    tilt, tilt_azi = TILTS[it]
    sza, vza, azi = GEOMS.T
    out = sunglint(sza, vza, azi, tilt=tilt, tilt_azi=tilt_azi).sunglint(ws, wazi, stats=stats, slope='check', **kw)
    assert_matches(np.stack(out, -1), REF[f'check_{ic}_{it}'], n_scaled=4)


@pytest.mark.parametrize('ic', range(0, len(CASES), 4))
def test_scalar_calls_unchanged(ic):
    stats, ws, wazi, kw = CASES[ic]
    for it, (tilt, tilt_azi) in enumerate(TILTS):
        ref = REF[f'iquv_{ic}_{it}_1']
        for k in range(0, len(GEOMS), 7):
            out = sunglint(*GEOMS[k], tilt=tilt, tilt_azi=tilt_azi).sunglint(ws, wazi, stats=stats, **kw)
            assert all(np.ndim(x) == 0 for x in out)
            assert_matches(out, ref[k])


def test_wind_speed_and_direction_arrays():
    sza, vza, azi = GEOMS.T
    ws = np.linspace(0.5, 14, len(GEOMS))
    wazi = np.linspace(0, 350, len(GEOMS))
    out = np.stack(sunglint(sza, vza, azi, tilt=15, tilt_azi=30).sunglint(ws, wazi, stats='bh2006'), -1)
    for k in range(0, len(GEOMS), 11):
        ref = sunglint(*GEOMS[k], tilt=15, tilt_azi=30).sunglint(ws[k], wazi[k], stats='bh2006')
        assert_matches(out[k], ref)


def test_broadcasting_shapes():
    sza = np.array([20., 40.])[:, None, None]
    vza = np.linspace(0, 60, 7)[None, :, None]
    azi = np.linspace(0, 360, 13)[None, None, :]
    I, Q, U, V = sunglint(sza, vza, azi).sunglint(np.array([3., 8.])[:, None, None], stats='cm_dir')
    assert I.shape == Q.shape == U.shape == V.shape == (2, 7, 13)
    tilt = np.array([0., 10., 20.])[:, None]
    I = sunglint(30., np.linspace(0, 60, 5), 180., tilt=tilt).sunglint(5.)[0]
    assert I.shape == (3, 5)


def test_hidden_geometries_in_arrays():
    # the plane sloping by 40 deg away from the Sun hides it when sza > 50
    I, Q, U, V = sunglint(np.array([30., 60.]), 10., 180., tilt=40, tilt_azi=180).sunglint(5.)
    assert I[0] > 0 and I[1] == 0 and Q[1] == 0
    z_up = sunglint(np.array([30., 60.]), 10., 180., tilt=40, tilt_azi=180).sunglint(5., slope=True)[0]
    assert np.isfinite(z_up[0]) and np.isnan(z_up[1])


def test_large_map_in_one_call():
    n = 1000
    rng = np.random.default_rng(0)
    sza = 35. + rng.uniform(-2, 2, (n, n))
    vza = rng.uniform(0, 12, (n, n))
    azi = rng.uniform(0, 360, (n, n))
    ws = rng.uniform(1, 10, (n, n))
    t0 = time.perf_counter()
    I = sunglint(sza, vza, azi).sunglint(ws, 30., stats='bh2006')[0]
    assert I.shape == (n, n) and np.isfinite(I).all()
    assert time.perf_counter() - t0 < 60


@pytest.mark.parametrize('wazi', [0., 45., 120., 270.])
def test_wind_ref(wazi):
    # horizontal plane: both frames are the same
    a = sunglint(40, 30, 150).sunglint(7, wazi, stats='bh2006', wind_ref='global')
    b = sunglint(40, 30, 150).sunglint(7, wazi, stats='bh2006', wind_ref='local')
    np.testing.assert_allclose(a, b, rtol=0, atol=0)
    # tilted plane: 'global' is 'local' with the wind azimuth projected into the plane
    g = sunglint(40, 30, 150, tilt=20, tilt_azi=90)
    w = np.radians(wazi)
    wx, wy, _ = g._to_plane(np.cos(w), np.sin(w), 0., g.tilt, g.tilt_azi)
    sx, sy, _ = g._to_plane(np.sin(g.sza_h), 0., np.cos(g.sza_h), g.tilt, g.tilt_azi)
    w_local = np.degrees(np.arctan2(wy, wx) - np.arctan2(sy, sx))
    np.testing.assert_allclose(g.sunglint(7, wazi, stats='bh2006', wind_ref='global'),
                               g.sunglint(7, w_local, stats='bh2006', wind_ref='local'), rtol=1e-12)


def test_wind_ref_matches_tilted_plane_notebook():
    # local_wind_azimuth of the tilted_reference_plane notebook: 20 deg tilt across the principal plane
    g = sunglint(40, 30, 90, tilt=20, tilt_azi=90)
    w_l = np.degrees(g._local_wind_azimuth(np.radians(0.))) % 360
    s = np.array([np.sin(np.radians(40)), 0, np.cos(np.radians(40))])
    n = np.array([0, np.sin(np.radians(20)), np.cos(np.radians(20))])
    # wind toward the Sun, projected on the plane, compared with the Sun direction projected on the plane
    w_p = np.array([1., 0, 0]) - n[0] * n
    s_p = s - (s @ n) * n
    ang = np.degrees(np.arccos(w_p @ s_p / np.linalg.norm(w_p) / np.linalg.norm(s_p)))
    assert min(w_l, 360 - w_l) == pytest.approx(ang, abs=1e-9)


def test_invalid_options():
    with pytest.raises(ValueError):
        sunglint(30, 30, 180).sunglint(5, stats='gauss')
    with pytest.raises(ValueError):
        sunglint(30, 30, 180).sunglint(5, wind_ref='north')
    with pytest.raises(ValueError):
        sunglint(30, 30, 180, pol_ref='sun')
