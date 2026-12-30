import numpy as np
import pytest

from coxmunk import sunglint, slopes
from coxmunk.transmission import (underwater_sunglint, refracted_sun, snell_window, fresnel_transmission,
                                  slope_pdf, transmitted_fraction, transmitted_fraction_slopes,
                                  underwater_glint_disk)

M = 1.334


def test_fresnel_transmission_is_one_minus_reflection():
    c = np.linspace(0.01, 1, 60)
    T11, T21, T33 = fresnel_transmission(c, M)
    rl, rr = sunglint(0, 0, 0, m=M)._fresnel_amplitudes(np.arccos(c))
    np.testing.assert_allclose(T11, 1 - 0.5 * (rl ** 2 + rr ** 2), atol=1e-14)
    assert (T21 >= 0).all()
    assert (T11 ** 2 + 1e-12 >= T21 ** 2 + T33 ** 2).all()


def test_flat_geometry():
    assert snell_window(M) == pytest.approx(48.558, abs=0.001)
    h, cos_i, cos_t, valid = underwater_sunglint(30, refracted_sun(30, M), 0, m=M).facet()
    np.testing.assert_allclose(h, [0, 0, 1], atol=1e-12)
    assert valid


def test_snell_law_on_the_facets():
    g = underwater_sunglint(40, [5, 20, 35, 30], [0, 30, 170, 90], m=M)
    h, cos_i, cos_t, valid = g.facet()
    np.testing.assert_allclose(np.sqrt(1 - cos_i ** 2), M * np.sqrt(1 - cos_t ** 2), atol=1e-12)
    # no facet can deviate a ray by more than arccos(1/m)
    s_u = np.sum(g.s * g.u, axis=-1)
    assert (valid == (s_u > 1 / M)).all()


@pytest.mark.parametrize('sza', [0., 30., 60., 75.])
@pytest.mark.parametrize('ws', [2., 10.])
def test_energy_direction_space_equals_slope_space(sza, ws):
    """the integral of the transmission function over the directions equals the slope-space integral"""
    assert transmitted_fraction(sza, ws) == pytest.approx(transmitted_fraction_slopes(sza, ws), rel=3e-4)


def test_flat_limit_of_the_transmitted_fraction():
    for sza in (0., 30., 60.):
        rl, rr = sunglint(0, 0, 0, m=M)._fresnel_amplitudes(np.radians(max(sza, 1e-9)))
        assert transmitted_fraction(sza, 0.01) == pytest.approx(1 - 0.5 * (rl ** 2 + rr ** 2), rel=2e-3)


@pytest.mark.parametrize('stats,kw', [('cm_iso', {}), ('cm_iso_t', {'nu': 5.}),
                                      ('cm_iso_mix', {'f_tail': 0.1, 'sigma2_tail': 0.08}),
                                      ('cm_dir', {}), ('bh2006', {}), (slopes.Compound(0.2), {})])
def test_slope_pdf_matches_the_reflection(stats, kw):
    sza, vza, azi = np.meshgrid([20, 50], [10, 30, 60], [0, 60, 150], indexing='ij')
    z_up, z_cr, _, P = sunglint(sza, vza, azi).sunglint(7, 40, stats=stats, slope=True, **kw)
    np.testing.assert_allclose(slope_pdf(z_up, z_cr, 7, stats, **kw)[0], P, rtol=1e-12)


def test_preset():
    a = underwater_sunglint(30, 25, 10).sunglint(5, preset='s2_aeronet_2026')[0]
    b = underwater_sunglint(30, 25, 10).sunglint(5, stats='cm_iso_mix', f_tail=0.10, sigma2_tail=0.08,
                                                 sigma2_coef=(3e-3, 3.5e-3))[0]
    assert a == pytest.approx(b, rel=1e-12)


def test_symmetry_and_polarization():
    I, Q, U, V = underwater_sunglint(50, 30, [25, -25]).sunglint(5, 0, stats='bh2006')
    assert I[0] == pytest.approx(I[1], rel=1e-12)
    assert Q[0] == pytest.approx(Q[1], rel=1e-12)
    assert U[0] == pytest.approx(-U[1], rel=1e-12)
    # the refracted Sun is polarized in its vertical plane (parallel to the plane of incidence)
    I, Q, U, V = underwater_sunglint(60, refracted_sun(60), 0).sunglint(5)
    assert Q > 0 and abs(U) < 1e-12 * I


def test_outside_of_the_refraction_cone_is_zero():
    # looking more than arccos(1/m) away from the Sun, or down
    assert underwater_sunglint(30, 80, 180).sunglint(10)[0] == 0.
    assert underwater_sunglint(30, 95, 0).sunglint(10)[0] == 0.


def test_vectorized_matches_scalar():
    uza, azi, ws = np.array([10., 20., 30.]), np.array([0., 40., 90.]), np.array([3., 6., 9.])
    vec = underwater_sunglint(40, uza, azi).sunglint(ws, 30, stats='bh2006', shadow=True)
    for k in range(3):
        sca = underwater_sunglint(40, uza[k], azi[k]).sunglint(ws[k], 30, stats='bh2006', shadow=True)
        np.testing.assert_allclose([v[k] for v in vec], sca, rtol=1e-12)


def test_basic_radiance_and_mean_slope():
    g = underwater_sunglint(30, 22, 5)
    assert g.sunglint(5, basic=True)[0] == pytest.approx(g.sunglint(5)[0] / M ** 2, rel=1e-12)
    # a mean slope moves the glitter: the peak follows the refraction through the tilted plane
    tilt = 0.05
    uz = np.linspace(5, 40, 701)
    I0 = underwater_sunglint(30, uz, 0).sunglint(2)[0]
    I1 = underwater_sunglint(30, uz, 0).sunglint(2, mean_slope=(tilt, 0.))[0]
    assert uz[np.argmax(I1)] != uz[np.argmax(I0)]


def test_disk_reduces_to_point_sun():
    a = underwater_glint_disk(40, refracted_sun(40) + 1, 0, 5, n_rings=0)[0]
    b = underwater_sunglint(40, refracted_sun(40) + 1, 0).sunglint(5)[0]
    assert a == pytest.approx(b, rel=1e-12)


def test_disk_of_an_array_of_sun_zenith_angles():
    # sza as an array (it had to be a number): one call against one call per geometry
    rng = np.random.default_rng(7)
    sza, uza, azi, ws = rng.uniform(5, 85, 30), rng.uniform(0, 45, 30), rng.uniform(0, 360, 30), rng.uniform(1, 12, 30)
    S = underwater_glint_disk(sza, uza, azi, ws, wazi=20.)
    one = [underwater_glint_disk(*a, wazi=20.) for a in zip(sza, uza, azi, ws)]
    np.testing.assert_array_equal(np.array(S), np.array(one).T)
    assert np.shape(underwater_glint_disk(sza.reshape(5, 6), 20., 0., 5.)[0]) == (5, 6)


@pytest.mark.parametrize('vza', [0., 30., 60., 75.])
def test_looking_down_reciprocity(vza):
    """isotropic upwelling radiance: L = T(vza) / m^2, T the air-to-water transmittance of a beam from vza"""
    from coxmunk.transmission import transmitted_upwelling
    I, Q, U = transmitted_upwelling(vza, 5.)
    assert I * M ** 2 == pytest.approx(transmitted_fraction(vza, 5.), rel=2e-4)
    assert abs(U) < 1e-12 and Q >= 0.


def test_looking_down_flat_limit_and_polarization():
    from coxmunk.transmission import transmitted_upwelling
    for vza in (20., 50.):
        rl, rr = sunglint(0, 0, 0, m=M)._fresnel_amplitudes(np.radians(vza))
        I, Q, U = transmitted_upwelling(vza, 0.01)
        assert I == pytest.approx((1 - 0.5 * (rl ** 2 + rr ** 2)) / M ** 2, rel=2e-3)
        # flat surface: DoLP of the transmitted light = T21/T11 at the refraction angles
        T11, T21, _ = fresnel_transmission(np.cos(np.radians(vza)), M)
        assert Q / I == pytest.approx(T21 / T11, rel=2e-2)


def test_wave_focusing_energy_and_focal_depth():
    from coxmunk.transmission import refracted_irradiance_1d
    x = np.arange(2 ** 14) * 2e-4
    eta = 0.003 * np.cos(2 * np.pi * x / 0.2048) + 0.01 * np.cos(2 * np.pi * 3 * x / x.size / 2e-4 + 1)
    for sza in (0., 40.):
        _, E = refracted_irradiance_1d(x, eta, sza, [0.3, 3.])
        mean = transmitted_fraction_slopes(0., 0.01) if sza == 0 else None
        np.testing.assert_allclose(E[0].mean(), E[1].mean(), rtol=1e-12)      # energy conserved with depth
        if mean is not None:
            assert E[0].mean() == pytest.approx(mean, rel=2e-3)
    # a sinusoid focuses at the thin-lens depth m / ((m - 1) a k^2)
    lam, a = 0.2, 0.002
    k = 2 * np.pi / lam
    x = np.arange(2 ** 14) * 4 * lam / 2 ** 14
    f = M / ((M - 1) * a * k * k)
    D = np.linspace(0.3 * f, 2 * f, 200)
    _, E = refracted_irradiance_1d(x, a * np.cos(k * x), 0., D, nbins=1024)
    assert D[np.argmax(E.max(axis=1))] == pytest.approx(f, rel=0.1)


def test_wave_focusing_2d():
    from coxmunk.transmission import refracted_irradiance_1d, refracted_irradiance_2d, ShortWaveSea
    # flat surface: uniform, the flat transmittance, for any sun azimuth
    _, E = refracted_irradiance_2d(np.zeros((64, 64)), 0.01, 30., [1.], saa=37.)
    T = fresnel_transmission(np.cos(np.radians(30.)), M)[0]
    np.testing.assert_allclose(E, T, rtol=1e-12)
    # a long-crested wave traced in 2-D is the 1-D result
    lam, a = 0.2, 0.002
    k = 2 * np.pi / lam
    n = 256
    dx = 4 * lam / n
    x = np.arange(n) * dx
    _, E2 = refracted_irradiance_2d(np.tile(a * np.cos(k * x), (n, 1)), dx, 40., [0.5, 1.2], nbins=64)
    _, E1 = refracted_irradiance_1d(x, a * np.cos(k * x), 40., [0.5, 1.2], nbins=64)
    np.testing.assert_allclose(E2.mean(axis=1), E1, atol=1e-12)
    # crossed sinusoids focus at the thin-lens depth
    n = 512
    dx = 4 * lam / n
    x = np.arange(n) * dx
    f = M / ((M - 1) * a * k * k)
    D = np.linspace(0.5 * f, 1.6 * f, 23)
    _, E = refracted_irradiance_2d(a * np.cos(k * x)[None, :] + a * np.cos(k * x)[:, None], dx, 0., D, nbins=128)
    assert D[np.argmax(E.max(axis=(1, 2)))] == pytest.approx(f, rel=0.1)
    # random sea: Cox-Munk slope variances, energy conserved with depth, Fourier interpolation exact
    sea = ShortWaveSea(1., 256, 8., seed=3)
    eta, sx, sy = sea.fields()
    assert sx.var() == pytest.approx(sea.s2_up, rel=0.15)
    assert sy.var() == pytest.approx(sea.s2_cr, rel=0.15)
    eta2, _, _ = sea.fields(n_out=512)
    np.testing.assert_allclose(eta2[::2, ::2], eta, atol=1e-12)
    _, E, nv = refracted_irradiance_2d(eta, sea.dx, 30., [0.1, 2.], slope_x=sx, slope_y=sy, nbins=32,
                                       ray_noise=True)
    np.testing.assert_allclose(E[0].mean(), E[1].mean(), rtol=1e-12)
    assert np.all(nv > 0) and nv[1] < E[1].var()


def test_wave_focusing_water_attenuation():
    from coxmunk.transmission import refracted_irradiance_2d, ShortWaveSea, water_mtf
    sza, a, b = 40., 0.1, 0.5
    cos_t = np.sqrt(1 - np.sin(np.radians(sza)) ** 2 / M ** 2)
    T = fresnel_transmission(np.cos(np.radians(sza)), M)[0]
    D = np.array([1., 5.])
    _, E = refracted_irradiance_2d(np.zeros((64, 64)), 0.01, sza, D, absorption=a, scattering=b)
    np.testing.assert_allclose(E[:, 3, 5], T * np.exp(-(a + 0.0183 * b) * D / cos_t), rtol=1e-12)
    # MTF: 1 at zero frequency, the unscattered fraction at high frequency, decreasing in between
    kk = np.array([0., 1., 10., 100., 1e6])
    Mk = water_mtf(kk, 0., 4., 0.5)
    assert Mk[0] == 1. and np.all(np.diff(Mk) < 0)
    assert Mk[-1] == pytest.approx(np.exp(-0.5 * 4.), rel=1e-4)
    # absorption leaves the contrast, scattering keeps the mean (no backscattering) and damps the contrast
    sea = ShortWaveSea(1., 256, 5., seed=1)
    eta, sx, sy = sea.fields()
    kw = dict(slope_x=sx, slope_y=sy, nbins=64)
    _, E0 = refracted_irradiance_2d(eta, sea.dx, 30., [1.], **kw)
    _, Ea = refracted_irradiance_2d(eta, sea.dx, 30., [1.], absorption=0.3, **kw)
    _, Eb = refracted_irradiance_2d(eta, sea.dx, 30., [1.], scattering=1., bb_ratio=0., **kw)
    cv = lambda E: E.std() / E.mean()      # noqa: E731
    assert cv(Ea) == pytest.approx(cv(E0), rel=0.02)
    assert Ea.mean() < 0.8 * E0.mean()
    assert Eb.mean() == pytest.approx(E0.mean(), rel=1e-12)
    assert cv(Eb) < 0.8 * cv(E0)
