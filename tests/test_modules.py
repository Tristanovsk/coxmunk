'''Tests of coxmunk.surface, coxmunk.sun, coxmunk.kumatage and coxmunk.sentinel2.'''
import numpy as np
import pytest

from coxmunk import sunglint, surface, sun, kumatage, sentinel2


# --------------------------------------------------------------------------- surface
def swell(n=128, dx=10., Hs=1.5, seed=0, current=(0., 0.)):
    k1 = 2 * np.pi * np.fft.fftfreq(n, dx)
    KX, KY = np.meshgrid(k1, k1)
    F = surface.gaussian_spectrum(KX, KY, 2 * np.pi / 150., np.radians(30.))
    return surface.SwellField(F, k1, Hs, np.random.default_rng(seed), current), dx


def test_swell_field_height_and_slopes():
    sw, dx = swell()
    zeta, zx, zy = sw.fields()
    assert 4 * zeta.std() == pytest.approx(1.5, rel=1e-10)                 # exact by construction
    # spectral slopes = finite differences of the elevation, up to the error of the centred difference,
    # (k dx)^2 / 6 = 3 % at the peak (15 points per wavelength)
    for g, z in ((np.gradient(zeta, dx, axis=1), zx), (np.gradient(zeta, dx, axis=0), zy)):
        assert np.std(g[2:-2, 2:-2] - z[2:-2, 2:-2]) < 0.04 * z.std()


def test_swell_field_dispersion():
    # without current, a single component returns to itself after one period
    sw, _ = swell()
    i, j = np.unravel_index(np.argmax(sw.F), sw.F.shape)
    T = 2 * np.pi / np.sqrt(surface.G * sw.K[i, j])
    A0 = np.fft.fft2(sw.fields(0., which=('elevation',))[0])[i, j]
    A1 = np.fft.fft2(sw.fields(T, which=('elevation',))[0])[i, j]
    assert A1 == pytest.approx(A0, rel=1e-8)


def test_jonswap_peak():
    n, dx = 256, 5.
    k1 = 2 * np.pi * np.fft.fftfreq(n, dx)
    KE, KN = np.meshgrid(k1, k1)
    F = surface.jonswap_spectrum(KE, KN, 12., 250.)
    i, j = np.unravel_index(np.argmax(F), F.shape)
    kp = (2 * np.pi / 12.) ** 2 / surface.G
    assert np.hypot(KE[i, j], KN[i, j]) == pytest.approx(kp, rel=0.15)
    assert np.degrees(np.arctan2(KE[i, j], KN[i, j])) % 360 == pytest.approx(250., abs=10.)


def test_glint_tilt_table_and_reflectance():
    tab = surface.glint_tilt_table(30., 10., 180., np.linspace(4, 6, 5))
    # scipy's cubic RegularGridInterpolator is not exact at its nodes: ~1e-5, the accuracy of the table
    for a, b in ((0., 0.), (0.032, -0.016), (0.03, -0.02)):
        direct = sunglint(30., 10., 180., tilt=np.degrees(np.arctan(np.hypot(a, b))),
                          tilt_azi=np.degrees(np.arctan2(-b, -a))).sunglint(5., stats='bh2006')[0]
        assert np.exp(tab([[a, b, 5.]])[0]) == pytest.approx(direct, rel=1e-4)
    # geographic conventions: flat sea = sunglint with the relative azimuth
    rho = surface.glint_reflectance(30., 110., 20., 300., 5., 45.)
    assert rho == pytest.approx(sunglint(30., 20., 190.).sunglint(5., -65., stats='bh2006')[0], rel=1e-12)
    g = surface.glint_tilt_gradient(30., 110., 20., 300., 5., 45.)
    assert g.shape == (2,) and np.isfinite(g).all()


def test_slope_shift_converges_to_exact():
    rng = np.random.default_rng(3)
    geo = rng.uniform([10, 5, 0], [60, 50, 360], (400, 3)).T
    exact = sunglint(*geo, tilt=1., tilt_azi=60.)
    I = exact.sunglint(7., 0., stats='bh2006', shadow=False)[0] * exact.mu0 / np.cos(np.radians(geo[0]))
    approx = surface.glint_slope_shift(*geo, 1., 60., 7.)
    ok = I > 1e-2
    assert np.median(np.abs(approx[ok] / I[ok] - 1)) < 0.03          # about 1 % per degree of tilt
    flat = surface.glint_slope_shift(*geo, 0., 0., 7.)
    I0 = sunglint(*geo).sunglint(7., 0., stats='bh2006', shadow=False)[0]
    np.testing.assert_allclose(flat, I0, rtol=1e-10)


def test_rays_and_jet():
    # no current: straight rays at the group velocity
    k = 2 * np.pi / 250.
    R = surface.trace_rays([0.], [0.], [k], [0.], lambda y: (0 * y, 0 * y), 3600., nt=100)
    assert R[-1, 0, 0] == pytest.approx(0.5 * np.sqrt(surface.G / k) * 3600., rel=1e-10)
    # narrow spectrum: energy at the core of the jet, Longuet-Higgins & Stewart (1961)
    U0, W, th0 = 1.5, 30e3, np.radians(20.)
    E = surface.jet_energy_profile(np.array([-100e3, 0.]), U0, W, k, th0, np.radians(1.5))
    kx0 = k * np.cos(th0)
    k_core = (np.sqrt(surface.G * k) + kx0 * U0) ** 2 / surface.G
    assert E[1] == pytest.approx(np.sin(2 * th0) / np.sin(2 * np.arccos(kx0 / k_core)), rel=0.02)


# --------------------------------------------------------------------------- sun and kumatage
def test_disk_samples_and_point_limit():
    off, w = sun.disk_samples(2)
    assert len(off) == 19 and w.sum() == pytest.approx(1)
    assert np.all(np.hypot(*off.T) < sun.R_SUN)
    S0 = sun.glint_disk(60., 40., 170., 5., n_rings=0, stats='bh2006')
    np.testing.assert_allclose(S0, sunglint(60., 40., 170.).sunglint(5., stats='bh2006'), rtol=1e-12)


def test_sun_angles_of_an_array_of_elevations():
    off, _ = sun.disk_samples(2)
    e = np.array([[0.5, 10.], [45., 89.9]])
    za, az = sun.sun_angles(e, off)
    assert za.shape == az.shape == (2, 2, 19)
    for idx in np.ndindex(e.shape):
        za1, az1 = sun.sun_angles(e[idx], off)
        np.testing.assert_array_equal(za[idx], za1)
        np.testing.assert_array_equal(az[idx], az1)


def test_glint_disk_of_an_array_of_sun_zenith_angles():
    # one call for a map of disk centers, the Sun near and below the horizon included, against one call each
    rng = np.random.default_rng(6)
    sza = np.concatenate([rng.uniform(0, 89, 20), [89.8, 90.1, 95.]])
    vza, azi, ws = rng.uniform(0, 70, 23), rng.uniform(0, 360, 23), rng.uniform(1, 12, 23)
    tilt = np.where(np.arange(23) % 2, 0., 6.)
    S = sun.glint_disk(sza, vza, azi, ws, wazi=30., tilt=tilt, tilt_azi=40.)
    one = [sun.glint_disk(*a, wazi=30., tilt=t, tilt_azi=40.) for *a, t in zip(sza, vza, azi, ws, tilt)]
    np.testing.assert_array_equal(np.array(S), np.array(one).T)
    assert np.all(np.array(S)[:, -1] == 0)   # Sun below the horizon
    assert np.shape(sun.glint_disk(sza.reshape(1, -1) * np.ones((3, 1)), vza, azi, ws)[0]) == (3, 23)


def test_disk_close_to_point_for_a_high_sun():
    vza = np.linspace(20, 50, 7)
    disk = sun.glint_disk(40., vza, 180., 5., stats='bh2006')[0]
    point = sunglint(40., vza, 180.).sunglint(5., stats='bh2006')[0]
    np.testing.assert_allclose(disk, point, rtol=0.01)


def test_sea_point_and_deck_view():
    h = 20.
    dip = kumatage.horizon_dip(h)
    d, gamma = kumatage.sea_point(np.array([dip * 0.9, 1., 10.]), h)
    assert np.isnan(d[0]) and d[2] < d[1]
    assert d[2] == pytest.approx(h / np.tan(np.radians(10.)), rel=1e-3)        # nearly flat close by
    delta, alpha = np.array([1., 5., 20.]), np.array([-5., 0., 5.])
    flat = kumatage.deck_view(10., delta, alpha, 5., stats='bh2006')
    ref = sunglint(80., 90. - delta[:, None], 180. + alpha[None, :]).sunglint(5., stats='bh2006')
    np.testing.assert_allclose(np.array(flat), np.array(ref), rtol=1e-12)
    curved = kumatage.deck_view(10., np.array([dip * 0.9, 5.]), alpha, 5., h=h, stats='bh2006')
    assert np.isnan(curved[0][0]).all() and np.isfinite(curved[0][1]).all()
    assert kumatage.path_width(np.array([[0., 2., 2., 0.]]), np.array([-3., -1., 1., 3.]))[0] == 2.


# --------------------------------------------------------------------------- sentinel-2
def test_msi_geometry():
    msi = sentinel2.MSIGeometry()
    assert msi.detector(-145e3) == 1 and msi.detector(145e3 - 1) == 12
    X = 1e3                                           # inside detector 7 (odd: looking forward)
    assert msi.detector(X) == 7
    vza2, _, t2 = msi.view(X, 'B02')
    vza12, _, t12 = msi.view(X, 'B12')
    assert t12 - t2 == pytest.approx(-sentinel2.BANDS['B12']['tau'], rel=1e-12)   # odd/even sign convention
    # odd/even parallax of B09-like offsets: about 46-50 km
    assert 2 * msi.V * (msi.T0_DET + 2.59) == pytest.approx(48e3, rel=0.05)
    assert 0 < vza2 < 12


def test_atmosphere_and_scene():
    atm = sentinel2.Atmosphere(22., 110.)
    c = atm.components('B02', 5., 280.)
    assert 0 < c['rho_path'] < 0.2 and 0 < c['T_dir'] < 1 and c['t_diff'] > c['T_dir']
    assert atm.toa('B12', 5., 280., 0.) < atm.toa('B02', 5., 280., 0.)
    n, dx = 64, 5.
    k1 = 2 * np.pi * np.fft.fftfreq(n, dx)
    KE, KN = np.meshgrid(k1, k1)
    sw = surface.SwellField(surface.jonswap_spectrum(KE, KN, 12., 250.), k1, 2., np.random.default_rng(1))
    X = np.full((n, n), -10e3)
    scene = sentinel2.Scene(sw, X, dx, 22., 110., 5., 45., atm, rng=np.random.default_rng(2))
    rho, dn, sig = scene.simulate_band('B04')
    assert rho.shape == (n // 2, n // 2) and dn.dtype == np.uint16
    assert sentinel2.dn_to_reflectance(dn).mean() == pytest.approx(rho.mean(), abs=5 * sig.mean())


def test_sentinel2_band_index():
    from coxmunk.water import refractive_index
    assert sentinel2.band_index('B12') == pytest.approx(refractive_index(2202))
    assert sentinel2.band_index('B12') < sentinel2.band_index('B08') < sentinel2.band_index('B02')
    bands = {b: dict(v, m=1.334) for b, v in sentinel2.BANDS.items()}
    assert sentinel2.band_index('B12', bands) == 1.334
    # the B12 glint and Fresnel-reflected path follow the band index: lower than with m = 1.334
    atm, atm0 = sentinel2.Atmosphere(22., 110.), sentinel2.Atmosphere(22., 110., bands=bands)
    assert atm.components('B12', 5., 280.)['rho_path'] < atm0.components('B12', 5., 280.)['rho_path']
    X, dx = np.full((4, 4), 1e3), 10.
    g = sentinel2.Scene(None, X, dx, 22., 110., 5., 45., atm).glint('B12')
    g0 = sentinel2.Scene(None, X, dx, 22., 110., 5., 45., atm0, bands=bands).glint('B12')
    assert np.all(g < 0.9 * g0)


def test_cross_spectrum_direction():
    # a plane wave moving toward 90 deg (East), seen twice dt apart
    n, res, k = 128, 10., 2 * np.pi / 200.
    x = np.arange(n) * res
    E, N = np.meshgrid(x, x)
    om, dt = np.sqrt(surface.G * k), 1.
    a, b = np.cos(k * E), np.cos(k * E - om * dt)
    out = sentinel2.cross_spectrum_analysis(a, b, dt, res, k, wave_to=90.)
    assert out['direction'] == pytest.approx(90., abs=5.)
    assert out['c_ratio'] == pytest.approx(1., rel=0.05)
    assert out['ambiguity_removed'] == pytest.approx(1.)


def test_sentinel2_time_offsets():
    T = sentinel2.TIME_OFFSETS
    assert len(T) == 13
    # focal-plane order of the bands (ESA table, Binet et al. 2022, Table 2)
    order = ['B02', 'B08', 'B03', 'B10', 'B04', 'B05', 'B11', 'B06', 'B07', 'B8A', 'B12', 'B01', 'B09']
    assert sorted(T, key=T.get) == order
    # pairwise delays of the table
    for (a, b), dt in {('B06', 'B11'): 0.057, ('B07', 'B06'): 0.265, ('B8A', 'B07'): 0.265,
                       ('B12', 'B8A'): 0.030, ('B01', 'B12'): 0.229, ('B09', 'B01'): 0.272}.items():
        assert T[a] - T[b] == pytest.approx(dt, abs=1.5e-3)
    assert {b: v['tau'] for b, v in sentinel2.BANDS.items()} == {b: T[b] for b in sentinel2.BANDS}
    assert set(sentinel2.BANDS) == set(T) - {'B09', 'B10'}


def test_sentinel2_all_bands():
    '''Every band of BANDS has its ozone and runs through the atmosphere and the scene.'''
    atm = sentinel2.Atmosphere(22., 110.)
    toa = {b: float(atm.toa(b, 5., 280., 0.)) for b in sentinel2.BANDS}
    assert all(0 < v < 0.3 for v in toa.values())
    assert toa['B01'] > toa['B02'] > toa['B8A'] > toa['B12']          # Rayleigh + aerosol path
    n, dx = 120, 5.
    k1 = 2 * np.pi * np.fft.fftfreq(n, dx)
    KE, KN = np.meshgrid(k1, k1)
    sw = surface.SwellField(surface.jonswap_spectrum(KE, KN, 12., 250.), k1, 2., np.random.default_rng(1))
    scene = sentinel2.Scene(sw, np.full((n, n), -10e3), dx, 22., 110., 5., 45., atm, rng=np.random.default_rng(2))
    for b, shape in (('B01', 10), ('B05', 30), ('B8A', 30)):
        rho, dn, sig = scene.simulate_band(b)
        assert rho.shape == (shape, shape) and np.isfinite(rho).all() and (sig > 0).all()
    # the glint of B8A is seen 2.055 s after B02, B12 only 0.03 s after B8A
    msi = sentinel2.MSIGeometry()
    t = {b: msi.view(1e3, b)[2] for b in ('B02', 'B8A', 'B12')}
    assert t['B02'] - t['B8A'] == pytest.approx(2.055) and t['B8A'] - t['B12'] == pytest.approx(0.03)
