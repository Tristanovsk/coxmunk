import numpy as np
import pytest

from coxmunk import sunglint


def _fresnel_unpolarized(theta, m=1.334):
    ct = np.cos(theta)
    st = np.sqrt(1 - (np.sin(theta) / m) ** 2)
    rs = (ct - m * st) / (ct + m * st)
    rp = (st - m * ct) / (st + m * ct)
    return (rs ** 2 + rp ** 2) / 2


def _pdf(stats, t, sigma2, nu=7., f_tail=0.05, sigma2_tail=0.12):
    if stats == 'cm_iso_t':
        s2 = sigma2 * (nu - 2) / (2 * nu)
        return 1. / (2 * np.pi * s2) * (1 + t ** 2 / (nu * s2)) ** (-(nu + 2) / 2)
    return ((1 - f_tail) / (np.pi * sigma2) * np.exp(-t ** 2 / sigma2) +
            f_tail / (np.pi * sigma2_tail) * np.exp(-t ** 2 / sigma2_tail))


@pytest.mark.parametrize('sza, vza, azi', [(30, 30, 180), (35, 20, 140), (50, 10, 90)])
def test_limits_reduce_to_cm_iso(sza, vza, azi):
    g = sunglint(sza, vza, azi)
    iso = g.sunglint(5., stats='cm_iso')
    np.testing.assert_allclose(g.sunglint(5., stats='cm_iso_t', nu=1e8), iso, rtol=1e-5)
    np.testing.assert_allclose(g.sunglint(5., stats='cm_iso_mix', f_tail=0.), iso, rtol=1e-12)


@pytest.mark.parametrize('kwargs', [{'stats': 'cm_iso_t', 'nu': 4.},
                                    {'stats': 'cm_iso_mix', 'f_tail': 0.05, 'sigma2_tail': 0.1}])
def test_pdf_normalized_and_heavy_tailed(kwargs):
    ws = 3.
    sigma2 = 3e-3 + 512e-5 * ws
    t = np.linspace(0., 20., 200001)
    p = _pdf(t=t, sigma2=sigma2, **kwargs)
    assert np.trapezoid(2 * np.pi * t * p, t) == pytest.approx(1., abs=2e-3)
    if kwargs['stats'] == 'cm_iso_mix':
        msq = np.trapezoid(2 * np.pi * t ** 3 * p, t)
        assert msq == pytest.approx(0.95 * sigma2 + 0.05 * 0.1, rel=1e-3)
    # slope density returned by sunglint at the specular point
    params = {k: v for k, v in kwargs.items() if k != 'stats'}
    peak = sunglint(30, 30, 180).sunglint(ws, stats=kwargs['stats'], shadow=False, slope=True, **params)[3]
    assert peak == pytest.approx(p[0], rel=1e-6)
    # facet tilt of about 26 deg: far heavier than the Gaussian
    far = sunglint(50, 10, 90)
    assert far.sunglint(ws, shadow=False, **kwargs)[0] > 100 * far.sunglint(ws, stats='cm_iso', shadow=False)[0]


def test_student_t_mean_square_slope():
    sigma2, nu = 0.02, 7.
    t = np.linspace(0., 50., 500001)
    p = _pdf('cm_iso_t', t, sigma2, nu=nu)
    assert np.trapezoid(2 * np.pi * t ** 3 * p, t) == pytest.approx(sigma2, rel=1e-3)


@pytest.mark.parametrize('kwargs', [{'stats': 'cm_iso_t', 'nu': 4.}, {'stats': 'cm_iso_mix', 'f_tail': 0.05}])
def test_hemispherical_albedo(kwargs):
    """Energy conservation without shadowing, as for cm_iso (facets beyond the horizon are lost)."""
    sza, ws = 30., 2.
    dv, da = 0.5, 1.
    vza = np.arange(dv / 2, 90., dv)
    azi = np.arange(da / 2, 360., da)
    R = np.array([[sunglint(sza, v, a).sunglint(ws, shadow=False, **kwargs)[0] for a in azi] for v in vza])
    w = np.cos(np.radians(vza)) * np.sin(np.radians(vza))
    albedo = (R * w[:, None]).sum() * np.radians(dv) * np.radians(da) / np.pi
    assert albedo == pytest.approx(_fresnel_unpolarized(np.radians(sza)), rel=0.05)


@pytest.mark.parametrize('stats', ['cm_iso', 'cm_iso_t', 'cm_iso_mix'])
def test_core_wind_coefficient(stats):
    """sigma2_coef: Cox-Munk by default; (s0, s1) equals Cox-Munk at the effective wind, shadowing included."""
    g = sunglint(35, 20, 140)
    ws = 4.
    default = g.sunglint(ws, stats=stats)
    np.testing.assert_allclose(g.sunglint(ws, stats=stats, sigma2_coef=(3e-3, 512e-5)), default, rtol=1e-12)
    s0, s1 = 0.003, 0.0035
    w_eff = (s0 + s1 * ws - 3e-3) / 512e-5
    np.testing.assert_allclose(g.sunglint(ws, stats=stats, sigma2_coef=(s0, s1)),
                               g.sunglint(w_eff, stats=stats), rtol=1e-12)


def test_tilted_plane_heavy_tail():
    g = sunglint(40, 30, 90, tilt=20, tilt_azi=90, pol_ref='local')
    h = sunglint(*np.degrees([g.sza, g.vza, g.azi]))
    np.testing.assert_allclose(g.sunglint(7, stats='cm_iso_mix'), h.sunglint(7, stats='cm_iso_mix'))
