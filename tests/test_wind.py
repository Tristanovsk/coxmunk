import numpy as np
import pytest

from coxmunk import sunglint
from coxmunk.wind import glint_whitecap, glint_directions, retrieve_wind_speed, whitecap_coverage

# PARASOL-like multidirectional acquisition: 14 directions along a track
# 30 deg off the principal plane, Sun at 30 deg
VZA = np.linspace(-55, 55, 14)
GEOM = np.array([(30, abs(v), 150 if v >= 0 else 330) for v in VZA])


def test_whitecap_coverage():
    assert whitecap_coverage(0) == 0
    assert whitecap_coverage(10) == pytest.approx(2.95e-6 * 10 ** 3.52)


def test_glint_whitecap_reduces_to_glint_without_foam():
    S = glint_whitecap(GEOM[:3], 5, foam_reflectance=0)
    ff = whitecap_coverage(5)
    ref = [sunglint(*g).sunglint(5, 0, stats='bh2006', shadow=True)[:3] for g in GEOM[:3]]
    np.testing.assert_allclose(S, (1 - ff) * np.array(ref))


@pytest.mark.parametrize('ws', [2., 7., 12.])
def test_retrieval_noise_free(ws):
    res = retrieve_wind_speed(glint_whitecap(GEOM, ws), GEOM)
    assert not res.flag
    assert res.ws == pytest.approx(ws, abs=1e-3)


def test_retrieval_noisy():
    rng = np.random.default_rng(0)
    obs = glint_whitecap(GEOM, 8.)
    res = retrieve_wind_speed(obs + rng.normal(0, 4e-4, obs.shape), GEOM)
    assert res.ws == pytest.approx(8., abs=0.3)
    assert 0 < res.sigma < 1


@pytest.mark.parametrize('components', [('I', 'Q', 'U'), ('I',), ('Q', 'U')])
def test_retrieval_with_kept_geometry_equals_glint_whitecap(components):
    # the retrieval sets the geometry up once (kept terms): same solution as the cost function written with
    # glint_whitecap, which builds it at every call
    from scipy import optimize
    rng = np.random.default_rng(1)
    obs = glint_whitecap(GEOM, 6., T=0.8, td=0.9, wl=865.)
    obs = obs + rng.normal(0, 4e-4, obs.shape)
    idx = [('I', 'Q', 'U').index(c) for c in components]
    res = retrieve_wind_speed(obs, GEOM, components=components, T=0.8, td=0.9, wl=865.)
    ref = optimize.least_squares(
        lambda x: (glint_whitecap(GEOM, x[0], T=0.8, td=0.9, wl=865.)[:, idx] - obs[:, idx]).ravel(),
        [res.ws], method='lm')
    assert res.ws == pytest.approx(abs(ref.x[0]), abs=1e-6)
    assert res.cost == pytest.approx(2 * ref.cost, rel=1e-9)


def test_glint_directions():
    flags = glint_directions(GEOM, 5.)
    # directions on the Sun side of the track are free of sunglint
    assert not flags[0]
    assert flags[-1]


def test_lambda_no_nan_at_zenith():
    assert np.all(np.isfinite(sunglint(0, 30, 180).sunglint(7, 0, stats='bh2006', shadow=True)))


def test_glint_whitecap_vectorized_equals_loop():
    from coxmunk import sunglint
    from coxmunk.wind import glint_whitecap, whitecap_coverage
    geos = np.array([(30, abs(v), 150 if v >= 0 else 330) for v in np.linspace(-55, 55, 14)])
    S = glint_whitecap(geos, 8.)
    Sg = np.array([sunglint(*g).sunglint(8., 0, stats='bh2006', shadow=True)[:3] for g in geos])
    ff = whitecap_coverage(8.)
    np.testing.assert_allclose(S, (1 - ff) * Sg + ff * np.array([0.13, 0., 0.]), rtol=1e-12, atol=1e-15)


@pytest.mark.parametrize('kw', [dict(stats='cm_iso_mix'), dict(preset='s2_aeronet_2026')])
def test_retrieval_with_heavy_tailed_statistics(kw):
    from coxmunk.wind import glint_whitecap, retrieve_wind_speed
    geos = np.array([(30, abs(v), 150 if v >= 0 else 330) for v in np.linspace(-55, 55, 14)])
    obs = glint_whitecap(geos, 4., **kw)
    assert retrieve_wind_speed(obs, geos, **kw).ws == pytest.approx(4., abs=1e-3)
    # the same sea retrieved with the Gaussian is biased
    assert abs(retrieve_wind_speed(obs, geos, stats='cm_iso').ws - 4.) > 0.1


def test_preset():
    from coxmunk import sunglint
    g = sunglint(np.array([30., 45.]), np.array([20., 50.]), np.array([160., 100.]))
    a = g.sunglint(4., preset='s2_aeronet_2026')
    b = g.sunglint(4., stats='cm_iso_mix', sigma2_coef=(3e-3, 3.5e-3), f_tail=0.10, sigma2_tail=0.08)
    np.testing.assert_array_equal(a, b)
    with pytest.raises(ValueError):
        g.sunglint(4., preset='unknown')


def test_whitecap_coverage_models():
    """Coverage models: the coefficients of Salisbury et al. (2013, Eqs. 1, 2, 10, in percent there), the
    piecewise Callaghan et al. (2008) continuous at its switch, the default unchanged, unknown model refused."""
    from coxmunk.wind import COVERAGE_MODELS, CALLAGHAN2008_SWITCH
    u = 10.
    assert whitecap_coverage(u) == whitecap_coverage(u, 'monahan1980') == pytest.approx(2.95e-6 * u ** 3.52)
    assert whitecap_coverage(u, 'monahan1980_rbf') == pytest.approx(3.84e-4 * u ** 3.41 / 100)
    assert whitecap_coverage(8., 'callaghan2008') == pytest.approx(3.18e-3 * (8. - 3.70) ** 3 / 100)
    assert whitecap_coverage(15., 'callaghan2008') == pytest.approx(4.82e-4 * (15. + 1.98) ** 3 / 100)
    assert whitecap_coverage(u, 'salisbury2013_10ghz') == pytest.approx(4.6e-3 * u ** 2.26 / 100)
    assert whitecap_coverage(u, 'salisbury2013_37ghz') == pytest.approx(3.97e-2 * u ** 1.59 / 100)
    # Callaghan: both pieces equal at the switch, inside their overlap; nil below 3.70 m/s
    assert 9.25 < CALLAGHAN2008_SWITCH < 11.25
    lo, hi = whitecap_coverage(np.array([CALLAGHAN2008_SWITCH - 1e-9, CALLAGHAN2008_SWITCH + 1e-9]), 'callaghan2008')
    assert lo == pytest.approx(hi, rel=1e-6)
    assert whitecap_coverage(3.5, 'callaghan2008') == 0.
    ws = np.linspace(0, 40, 81)
    for m in COVERAGE_MODELS:
        f = whitecap_coverage(ws, m)
        assert f.shape == ws.shape and np.all((f >= 0) & (f <= 1)) and np.all(np.diff(f) >= 0), m
    with pytest.raises(ValueError, match='unknown whitecap coverage model'):
        whitecap_coverage(5., 'koepke')


def test_glint_whitecap_coverage_model():
    """glint_whitecap(coverage=...): the whitecap term scales with the coverage of the model."""
    geom = [[30., 30., 90.]]
    base = glint_whitecap(geom, 12., stats='cm_iso', T=0., foam_reflectance=0.2)
    cal = glint_whitecap(geom, 12., stats='cm_iso', T=0., foam_reflectance=0.2, coverage='callaghan2008')
    assert cal[0, 0] / base[0, 0] == pytest.approx(whitecap_coverage(12., 'callaghan2008') / whitecap_coverage(12.))
