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
