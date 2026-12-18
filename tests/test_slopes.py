import numpy as np
import pytest
from scipy import integrate

from coxmunk import sunglint, slopes, geometry
from coxmunk.wind import equivalent_wind

ISOTROPIC = {
    'gaussian': lambda t2, m: slopes.pdf_gaussian(t2, m),
    'student': lambda t2, m: slopes.pdf_student(t2, m, nu=7.),
    'mixture': lambda t2, m: slopes.pdf_mixture(t2, m, 0.05, 0.12),
    'compound': lambda t2, m: slopes.pdf_compound_isotropic(t2, m, 0.2),
    'mosaic': lambda t2, m: slopes.pdf_lognormal_mosaic(t2, m, 0.8),
}


def radial_moment(pdf, mss, k):
    '''integral of t^k P(t^2) over the slope plane'''
    return integrate.quad(lambda t: 2 * np.pi * t * t ** k * pdf(t * t, mss), 0, np.inf, limit=400)[0]


@pytest.mark.parametrize('name', ISOTROPIC)
@pytest.mark.parametrize('mss', [0.01, 0.04])
def test_isotropic_normalized_with_given_mss(name, mss):
    pdf = ISOTROPIC[name]
    assert radial_moment(pdf, mss, 0) == pytest.approx(1, rel=1e-6)
    expected = (0.95 * mss + 0.05 * 0.12) if name == 'mixture' else mss
    assert radial_moment(pdf, mss, 2) == pytest.approx(expected, rel=1e-5)


@pytest.mark.parametrize('name,kurt', [
    ('student', slopes.kurtosis_student(7.)),
    ('compound', slopes.kurtosis_compound(0.2)),
    ('mixture', slopes.kurtosis_mixture(0.02, 0.05, 0.12)),
])
def test_kurtosis_formulas(name, kurt):
    # excess kurtosis of one component of an isotropic law: 1.5 <s^4> / <s^2>^2 - 3
    pdf, mss = ISOTROPIC[name], 0.02
    m2, m4 = radial_moment(pdf, mss, 2), radial_moment(pdf, mss, 4)
    assert 1.5 * m4 / m2 ** 2 - 3 == pytest.approx(kurt, rel=1e-4)


@pytest.mark.parametrize('stats', ['bh2006', 'cm_dir'])
def test_gram_charlier_normalized_and_mss(stats):
    U = 7.
    f = lambda y, x: slopes.pdf_gram_charlier(x, y, U, stats)  # noqa: E731
    assert integrate.dblquad(f, -1.5, 1.5, -1.5, 1.5)[0] == pytest.approx(1, abs=1e-6)
    m2 = integrate.dblquad(lambda y, x: (x * x + y * y) * f(y, x), -1.5, 1.5, -1.5, 1.5)[0]
    assert m2 == pytest.approx(slopes.mss_gram_charlier(U, stats), rel=1e-5)
    # azimuthal mean = isotropic density with the same normalization
    t_int = integrate.quad(lambda t: 2 * np.pi * t * slopes.pdf_gram_charlier_azimuth_mean(t * t, U, stats),
                           0, 1.5, limit=200)[0]
    assert t_int == pytest.approx(1, abs=1e-4)


@pytest.mark.parametrize('D', [0., 0.1, 0.23])
def test_compound_same_mss(D):
    U = 7.
    f = lambda y, x: slopes.pdf_compound(x, y, U, D)  # noqa: E731
    assert integrate.dblquad(f, -3, 3, -3, 3)[0] == pytest.approx(1, abs=2e-4)
    m2 = integrate.dblquad(lambda y, x: (x * x + y * y) * f(y, x), -3, 3, -3, 3)[0]
    assert m2 == pytest.approx(slopes.mss_gram_charlier(U), rel=2e-2)


@pytest.mark.parametrize('stats,pdf', [
    ('cm_iso_t', lambda t2, m: slopes.pdf_student(t2, m)),
    ('cm_iso_mix', lambda t2, m: slopes.pdf_mixture(t2, m)),
    ('cm_iso', lambda t2, m: slopes.pdf_gaussian(t2, m)),
])
def test_package_statistics_use_the_same_densities(stats, pdf):
    g = sunglint(np.array([50., 30.]), np.array([10., 40.]), np.array([90., 160.]))
    cos_tn = g.sunglint(4., stats=stats, slope='check')[5]
    P = g.sunglint(4., stats=stats, slope=True)[3]
    np.testing.assert_allclose(P, pdf(1 / cos_tn ** 2 - 1, slopes.mss_isotropic(4.)), rtol=1e-12)


@pytest.mark.parametrize('name', ['bh2006', 'cm_dir'])
def test_statistics_object_equals_name(name):
    args = (np.array([30., 40., 20.]), np.array([20., 10., 45.]), np.array([150., 200., 170.]))
    for shadow in (False, True):
        a = np.array(sunglint(*args).sunglint(7., 30., stats=name, shadow=shadow))
        b = np.array(sunglint(*args).sunglint(7., 30., stats=slopes.GramCharlier(name), shadow=shadow))
        np.testing.assert_allclose(b, a, rtol=1e-12, atol=1e-15)


def test_custom_and_mosaic_objects():
    g = sunglint(30., 25., 160.)
    gauss = slopes.Custom(lambda zu, zc, U: slopes.pdf_gaussian(zu ** 2 + zc ** 2, slopes.mss_isotropic(U)),
                          lambda U: (slopes.mss_isotropic(U) / 2, slopes.mss_isotropic(U) / 2))
    assert g.sunglint(5., stats=gauss)[0] == pytest.approx(g.sunglint(5., stats='cm_iso')[0], rel=1e-12)
    # a mosaic with no spread is the Gaussian
    I = g.sunglint(5., stats=slopes.LognormalMosaic(1e-6))[0]
    assert I == pytest.approx(g.sunglint(5., stats='cm_iso')[0], rel=1e-9)
    with pytest.raises(ValueError):
        g.sunglint(5., stats=object())


def test_transfer_function_gaussian():
    # Gaussian: T = 1 - Z^2 / s^2 for the brightness of slope Z along one axis
    U, Z = 7., np.linspace(0, 0.3, 7)
    T = slopes.mss_transfer_function(lambda lam: slopes.pdf_compound(Z, 0 * Z, U, 0., scale=lam))
    s_up2 = slopes.GRAM_CHARLIER['bh2006']['s_up2'](U)
    np.testing.assert_allclose(T, 1 - Z ** 2 / (2 * s_up2), atol=1e-3)


def test_geometry():
    assert geometry.glint_angle(30, 30, 180) == pytest.approx(0, abs=1e-6)
    assert geometry.facet_tilt(30, 30, 180) == pytest.approx(0, abs=1e-6)
    sza, vza, azi = np.array([30., 50., 20.]), np.array([10., 40., 60.]), np.array([120., 200., 30.])
    cos_tn = sunglint(sza, vza, azi).sunglint(5., stats='cm_iso', slope='check')[5]
    np.testing.assert_allclose(np.cos(np.radians(geometry.facet_tilt(sza, vza, azi))), cos_tn, rtol=1e-12)
    zu, zc = geometry.specular_slopes(sza, vza, azi, 40.)
    z = sunglint(sza, vza, azi).sunglint(5., 40., stats='bh2006', slope=True)
    np.testing.assert_allclose(zu, z[0], rtol=1e-12)
    np.testing.assert_allclose(zc, z[1], rtol=1e-12)
    v, a = geometry.principal_plane(30., [-20., 0., 20.])
    np.testing.assert_array_equal(v, [20., 0., 20.])
    np.testing.assert_array_equal(a, [0., 180., 180.])


def test_equivalent_wind():
    sza, vza, azi = 40., np.array([5., 20., 35.]), 180.
    I = sunglint(sza, vza, azi).sunglint(6., stats='cm_iso')[0]
    np.testing.assert_allclose(equivalent_wind(I, sza, vza, azi, near=6.), 6., rtol=1e-8)
    assert np.isnan(equivalent_wind(10., 40., 20., 180.))      # unreachable glint


# --------------------------------------------------------------------------------------------
# Gram-Charlier convention against the papers (coxmunk 1.10.0: kurtosis and skewness fixed)
# --------------------------------------------------------------------------------------------
_X = np.linspace(-4, 4, 81)
_XI, _ETA = np.meshgrid(_X, _X, indexing='ij')


@pytest.mark.parametrize('U', [3., 7., 12.])
def test_gram_charlier_munk2009_eq2(U):
    '''bh2006 is Munk (2009) Eq. 2 with his Eq. 9 values, xi along the downwind direction:
    c12 = 0.9e-3 U^2, c30 = 0.45 / (1 + exp(7 - U)), c40 = 0.4, c22 = 0.12, c04 = 0.3.'''
    su, sc = np.sqrt(1e-3 + 3.16e-3 * U), np.sqrt(3e-3 + 1.85e-3 * U)
    c12, c30, c40, c22, c04 = 0.9e-3 * U ** 2, 0.45 / (1 + np.exp(7 - U)), 0.4, 0.12, 0.3
    xi, eta = _XI, _ETA
    munk = np.exp(-(xi ** 2 + eta ** 2) / 2) / (2 * np.pi * su * sc) * (
        1 + c12 / 2 * xi * (1 - eta ** 2) + c30 / 6 * xi * (3 - xi ** 2) + c40 / 24 * (3 - 6 * xi ** 2 + xi ** 4)
        + c22 / 4 * (1 - xi ** 2) * (1 - eta ** 2) + c04 / 24 * (3 - 6 * eta ** 2 + eta ** 4))
    np.testing.assert_allclose(slopes.pdf_gram_charlier(xi * su, eta * sc, U, 'bh2006'), munk, rtol=1e-12, atol=1e-14)


@pytest.mark.parametrize('stats', ['cm_dir', 'bh2006'])
def test_gram_charlier_cox_munk_1956(stats):
    '''Cox and Munk (1956) Eq. 6.2-8 with their coefficients, xi crosswind, eta upwind (against z_up,
    which points downwind)'''
    U = 8.
    p = slopes.GRAM_CHARLIER[stats]
    su, sc = np.sqrt(p['s_up2'](U)), np.sqrt(p['s_cr2'](U))
    c21, c03, c40, c22, c04 = p['c21'](U), p['c03'](U), p['c40'], p['c22'], p['c04']
    xi, eta = _ETA, -_XI
    cm = np.exp(-(xi ** 2 + eta ** 2) / 2) / (2 * np.pi * su * sc) * (
        1 - c21 / 2 * (xi ** 2 - 1) * eta - c03 / 6 * (eta ** 3 - 3 * eta) + c40 / 24 * (xi ** 4 - 6 * xi ** 2 + 3)
        + c22 / 4 * (xi ** 2 - 1) * (eta ** 2 - 1) + c04 / 24 * (eta ** 4 - 6 * eta ** 2 + 3))
    np.testing.assert_allclose(slopes.pdf_gram_charlier(_XI * su, _ETA * sc, U, stats), cm, rtol=1e-12, atol=1e-14)


@pytest.mark.parametrize('stats', ['cm_dir', 'bh2006'])
def test_gram_charlier_moments(stats):
    '''Munk (2009) Eq. 3: <xi^3> = -c30 = c03, <xi^4> - 3 = upwind peakedness c04, <eta^4> - 3 = crosswind c40'''
    U = 7.
    p = slopes.GRAM_CHARLIER[stats]
    su, sc = np.sqrt(p['s_up2'](U)), np.sqrt(p['s_cr2'](U))
    x = np.linspace(-9, 9, 721)
    xi, eta = np.meshgrid(x, x, indexing='ij')
    P = slopes.pdf_gram_charlier(xi * su, eta * sc, U, stats) * su * sc * (x[1] - x[0]) ** 2
    assert P.sum() == pytest.approx(1, abs=1e-9)
    assert (P * xi ** 3).sum() == pytest.approx(p['c03'](U), abs=1e-9)
    assert (P * xi ** 4).sum() - 3 == pytest.approx(p['c04'], abs=1e-9)
    assert (P * eta ** 4).sum() - 3 == pytest.approx(p['c40'], abs=1e-9)
    assert (P * xi * eta ** 2).sum() == pytest.approx(p['c21'](U), abs=1e-9)


@pytest.mark.parametrize('stats', ['cm_dir', 'bh2006'])
def test_sunglint_gram_charlier_same_pdf(stats):
    '''the density of sunglint is pdf_gram_charlier'''
    sza, vza, azi = np.meshgrid([20., 45.], np.arange(0., 61., 10.), np.arange(0., 181., 30.), indexing='ij')
    z_up, z_cr, _, P = sunglint(sza, vza, azi).sunglint(7., wazi=40., stats=stats, slope=True)
    np.testing.assert_allclose(P, slopes.pdf_gram_charlier(z_up, z_cr, 7., stats), rtol=1e-12)


@pytest.mark.parametrize('stats', ['cm_dir', 'bh2006'])
def test_glitter_shifts_downwind(stats):
    '''the skewness shifts the glitter pattern downwind (Munk 2009): with the wind blowing toward the
    Sun, the brightest point of the principal plane is farther toward the Sun (larger VZA at azimuth 180)
    than with the wind blowing away from it'''
    vza = np.linspace(0., 70., 7001)
    toward = sunglint(30., vza, 180.).sunglint(7., wazi=0., stats=stats, shadow=False)[0]
    away = sunglint(30., vza, 180.).sunglint(7., wazi=180., stats=stats, shadow=False)[0]
    assert vza[np.argmax(toward)] > vza[np.argmax(away)] + 2.
