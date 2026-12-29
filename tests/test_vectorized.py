import os
import time

import numpy as np
import pytest

from coxmunk import sunglint, slopes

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
ATOL = 1e-300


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
    # ATOL: the 1.10.0 densities of cm_dir and bh2006 can underflow to a subnormal number where 1.3.1 gave 0
    bad = ok & (err > rtol * scale) & (err > ATOL)
    assert not bad.any(), f'{bad.sum()} values differ, worst {np.max(np.where(bad, err / np.maximum(scale, 1e-300), 0)):.1e}'


# coxmunk 1.10.0 fixed the Gram-Charlier density of cm_dir and bh2006 (sign of the c30 skewness term and
# axes of the c40 / c04 peakedness, Munk 2009 Eqs. 2 and 9): only the slope density changes. The 1.3.1
# reference is kept and rescaled by the ratio of the new density to the 1.3.1 one at the same slopes.
def _bracket(z_up, z_cr, ws, stats, version):
    """Gram-Charlier polynomial of 1.3.1 (version 0) or 1.10.0 (version 1): the Gaussian factor is the same"""
    p = slopes.GRAM_CHARLIER[stats]
    xi, eta = z_up / np.sqrt(p['s_up2'](ws)), z_cr / np.sqrt(p['s_cr2'](ws))
    c12, c30 = -p['c21'](ws), -p['c03'](ws)
    k_xi, k_eta = (p['c40'], p['c04']) if version == 0 else (p['c04'], p['c40'])
    sign30 = -1 if version == 0 else 1
    return (1 + c12 * xi * (1 - eta ** 2) / 2 + sign30 * c30 * xi * (3 - xi ** 2) / 6
            + k_xi * (3 - 6 * xi ** 2 + xi ** 4) / 24 + p['c22'] * (1 - xi ** 2) * (1 - eta ** 2) / 4
            + k_eta * (3 - 6 * eta ** 2 + eta ** 4) / 24)


def density_ratio(ic, it, geoms=None):
    """new / 1.3.1 slope density of case ic, tilt it (1 for the isotropic statistics)"""
    stats, ws, wazi, kw = CASES[ic]
    geoms = GEOMS if geoms is None else geoms
    if stats not in ('cm_dir', 'bh2006'):
        return np.ones(len(np.atleast_2d(geoms)))
    tilt, tilt_azi = TILTS[it]
    sza, vza, azi = np.atleast_2d(geoms).T
    g = sunglint(sza, vza, azi, tilt=tilt, tilt_azi=tilt_azi)
    z_up, z_cr = g.sunglint(ws, wazi, stats=stats, slope=True)[:2]
    ratio = _bracket(z_up, z_cr, ws, stats, 1) / _bracket(z_up, z_cr, ws, stats, 0)
    return np.where(np.isfinite(ratio), ratio, 1.)


PARAMS = [(ic, it, shadow) for ic in range(len(CASES)) for it in range(len(TILTS)) for shadow in (False, True)]


@pytest.mark.parametrize('ic,it,shadow', PARAMS)
def test_vectorized_equals_scalar_reference(ic, it, shadow):
    stats, ws, wazi, kw = CASES[ic]
    tilt, tilt_azi = TILTS[it]
    sza, vza, azi = GEOMS.T
    out = sunglint(sza, vza, azi, tilt=tilt, tilt_azi=tilt_azi).sunglint(ws, wazi, stats=stats, shadow=shadow, **kw)
    assert_matches(np.stack(out, -1), REF[f'iquv_{ic}_{it}_{int(shadow)}'] * density_ratio(ic, it)[:, None])


@pytest.mark.parametrize('ic,it', [(ic, it) for ic in range(len(CASES)) for it in range(len(TILTS))])
def test_vectorized_check_output(ic, it):
    stats, ws, wazi, kw = CASES[ic]
    tilt, tilt_azi = TILTS[it]
    sza, vza, azi = GEOMS.T
    out = sunglint(sza, vza, azi, tilt=tilt, tilt_azi=tilt_azi).sunglint(ws, wazi, stats=stats, slope='check', **kw)
    ref = REF[f'check_{ic}_{it}'].copy()
    ref[:, 4] *= density_ratio(ic, it)  # column 4: slope density
    assert_matches(np.stack(out, -1), ref, n_scaled=4)


@pytest.mark.parametrize('ic', range(0, len(CASES), 4))
def test_scalar_calls_unchanged(ic):
    stats, ws, wazi, kw = CASES[ic]
    for it, (tilt, tilt_azi) in enumerate(TILTS):
        ref = REF[f'iquv_{ic}_{it}_1']
        for k in range(0, len(GEOMS), 7):
            out = sunglint(*GEOMS[k], tilt=tilt, tilt_azi=tilt_azi).sunglint(ws, wazi, stats=stats, **kw)
            assert all(np.ndim(x) == 0 for x in out)
            assert_matches(out, ref[k] * density_ratio(ic, it, GEOMS[k])[0])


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
    with pytest.raises(ValueError):
        sunglint(30, 30, 180).intensity(5, stats='gauss')
    with pytest.raises(ValueError):
        sunglint(30, 30, 180).intensity(5, wind_ref='north')


@pytest.mark.parametrize('tilt', [0., 8.])
@pytest.mark.parametrize('member', [dict(stats='cm_iso'), dict(stats='cm_dir'), dict(stats='bh2006'),
                                    dict(stats='cm_iso_t', nu=5.), dict(stats='cm_iso_mix'),
                                    dict(preset='s2_aeronet_2026'), dict(stats=slopes.Compound(0.2))])
def test_intensity_equals_sunglint(member, tilt):
    rng = np.random.default_rng(3)
    n = 300
    # zenith angles up to 89 deg: the tilted plane hides part of them (glint 0)
    sza, vza, azi = rng.uniform(0, 89, n), rng.uniform(0, 89, n), rng.uniform(0, 360, n)
    ws, wazi = rng.uniform(0.5, 14, n), rng.uniform(0, 360, n)
    g = sunglint(sza, vza, azi, tilt=tilt, tilt_azi=30.)
    for shadow in (True, False):
        for wind_ref in ('local', 'global'):
            kw = dict(wazi=wazi, shadow=shadow, wind_ref=wind_ref, **member)
            ref = g.sunglint(ws, **kw)[0]
            I = g.intensity(ws, **kw)
            assert I.shape == ref.shape
            np.testing.assert_array_equal(I == 0, ref == 0)
            np.testing.assert_allclose(I, ref, rtol=1e-13, atol=ATOL)  # ATOL: subnormal glint
    # one geometry, and a geometry hidden below the plane
    assert isinstance(sunglint(30., 20., 160.).intensity(5., **member), np.float64)
    np.testing.assert_allclose(sunglint(30., 20., 160.).intensity(5., **member),
                               sunglint(30., 20., 160.).sunglint(5., **member)[0], rtol=1e-13)
    hidden = sunglint(30., 85., 180., tilt=20., tilt_azi=0.)
    assert not hidden.visible and hidden.intensity(5., **member) == 0.


@pytest.mark.parametrize('pol_ref', ['global', 'local'])
@pytest.mark.parametrize('tilt', [0., 8.])
def test_kept_polarized_glint_equals_sunglint(tilt, pol_ref):
    # I, Q, U from the kept geometry terms (wind retrieval) against sunglint, Q and U relative to I
    rng = np.random.default_rng(4)
    n = 300
    sza, vza, azi = rng.uniform(0, 89, n), rng.uniform(0, 89, n), rng.uniform(0, 360, n)
    g = sunglint(sza, vza, azi, tilt=np.where(azi < 180, 0., tilt), tilt_azi=30., pol_ref=pol_ref)
    for member in (dict(stats='bh2006'), dict(stats='cm_iso_mix')):
        for ws in (2., 9.):
            ref = np.array(g.sunglint(ws, wazi=40., **member)[:3])
            K = np.array(g._kept_glint(ws, wazi=40., polarized=True, **member))
            assert K.shape == ref.shape
            np.testing.assert_array_equal(K == 0, ref == 0)
            np.testing.assert_allclose(K, ref, rtol=0, atol=1e-13 * ref[0].max())
            np.testing.assert_allclose(K[0], ref[0], rtol=1e-13, atol=ATOL)
    g.pol_ref = 'local' if pol_ref == 'global' else 'global'  # kept ratios follow the polarization frame
    np.testing.assert_allclose(g._kept_glint(5., polarized=True)[1], g.sunglint(5.)[1], rtol=0,
                               atol=1e-13 * g.sunglint(5.)[0].max())


def test_intensity_terms_follow_the_refractive_index():
    g = sunglint(np.array([20., 40.]), np.array([10., 30.]), np.array([170., 150.]))
    I1 = g.intensity(5.)
    assert g.intensity(5.) is not I1 and np.array_equal(g.intensity(5.), I1)
    g.m = 1.40  # the kept Fresnel terms must be recomputed
    np.testing.assert_allclose(g.intensity(5.), g.sunglint(5.)[0], rtol=1e-13)
    assert not np.allclose(g.intensity(5.), I1)
