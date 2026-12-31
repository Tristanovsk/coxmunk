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


def _map_scene(n_pix, seed=3):
    # pixels with different Sun, track azimuth and wind, the 14 directions of VZA
    rng = np.random.default_rng(seed)
    geo = np.stack([np.column_stack([np.full(14, rng.uniform(20, 50)), np.abs(VZA),
                                     (np.where(VZA >= 0, 1, -1) * rng.uniform(0, 40) + np.where(VZA >= 0, 150, 330))
                                     % 360]) for _ in range(n_pix)])
    ws = rng.uniform(3, 14, n_pix)
    return geo, ws, rng


@pytest.mark.parametrize('components, kw', [(('I', 'Q', 'U'), {}), (('I',), dict(stats='cm_iso_mix')),
                                            (('I', 'Q', 'U'), dict(T=0.8, td=0.9, wl=865., wazi=30.))])
def test_retrieval_map_equals_loop(components, kw):
    from coxmunk.wind import retrieve_wind_speed_map
    geo, ws, rng = _map_scene(12)
    obs = np.stack([glint_whitecap(g, w, **kw) for g, w in zip(geo, ws)])
    obs = obs + rng.normal(0, 4e-4, obs.shape)
    obs[3] = 0.     # a pixel without signal: flat cost, flagged by neither
    ref = [retrieve_wind_speed(o, g, components=components, **kw) for o, g in zip(obs, geo)]
    res = retrieve_wind_speed_map(obs, geo, components=components, **kw)
    assert res.ws.shape == (12,)
    ok = np.arange(12) != 3
    np.testing.assert_array_equal(res.flag, [r.flag for r in ref])
    ref_ws, ref_sigma, _, ref_cost = (np.array(a) for a in zip(*ref))
    np.testing.assert_allclose(res.ws[ok], ref_ws[ok], atol=1e-5)
    np.testing.assert_allclose(res.cost[ok], ref_cost[ok], rtol=1e-6)
    # bounds refined to 2e-12 m/s here, 1e-4 by brentq
    np.testing.assert_allclose(res.sigma[ok], ref_sigma[ok], atol=2e-4)


def test_retrieval_map_shapes_broadcast_and_blocks():
    from coxmunk.wind import retrieve_wind_speed_map
    geo, ws, rng = _map_scene(6)
    obs = np.stack([glint_whitecap(GEOM, w) for w in ws]).reshape(2, 3, 14, 3)
    # same directions everywhere: geometries (N, 3) broadcast against observed (2, 3, N, 3)
    res = retrieve_wind_speed_map(obs, GEOM)
    assert res.ws.shape == res.sigma.shape == res.flag.shape == res.cost.shape == (2, 3)
    np.testing.assert_allclose(res.ws, ws.reshape(2, 3), atol=1e-6)
    # results independent of the cut into blocks
    small = retrieve_wind_speed_map(obs, GEOM, size=50)
    for a, b in zip(res, small):
        np.testing.assert_array_equal(a, b)
    # a single pixel gives numbers
    one = retrieve_wind_speed_map(obs[0, 0], GEOM)
    assert np.ndim(one.ws) == 0 and one.ws == pytest.approx(ws[0], abs=1e-6)
    with pytest.raises(ValueError):
        retrieve_wind_speed_map(obs[..., :2], GEOM[:, :2])
    with pytest.raises(ValueError):
        retrieve_wind_speed_map(obs, GEOM, T=np.ones(5))


def test_retrieval_map_per_pixel_wind_direction_and_flag():
    from coxmunk.wind import retrieve_wind_speed_map
    geo, ws, rng = _map_scene(4)
    wazi = np.array([0., 45., 90., 135.])
    obs = np.stack([glint_whitecap(g, w, wazi=a, stats='cm_dir') for g, w, a in zip(geo, ws, wazi)])
    res = retrieve_wind_speed_map(obs, geo, wazi=wazi[:, None], stats='cm_dir')
    np.testing.assert_allclose(res.ws, ws, atol=1e-6)
    # directions hidden below the horizon: no information on the wind, flagged as by retrieve_wind_speed
    hidden = np.column_stack([np.full(14, 30.), np.full(14, 95.), np.full(14, 180.)])
    both = retrieve_wind_speed_map(np.stack([obs[0], np.zeros((14, 3))]), np.stack([geo[0], hidden]),
                                   foam_reflectance=0.)
    assert retrieve_wind_speed(np.zeros((14, 3)), hidden, foam_reflectance=0.).flag
    np.testing.assert_array_equal(both.flag, [False, True])
    assert np.isnan(both.ws[1]) and np.isnan(both.sigma[1]) and np.isnan(both.cost[1])
    # a NaN measurement (cloud, mask) flags its pixel only
    masked = obs.copy()
    masked[2, 5, 0] = np.nan
    res2 = retrieve_wind_speed_map(masked, geo, wazi=wazi[:, None], stats='cm_dir')
    np.testing.assert_array_equal(res2.flag, [False, False, True, False])
    np.testing.assert_array_equal(res2.ws[[0, 1, 3]], res.ws[[0, 1, 3]])


def test_gauss_newton_steps_bounded():
    # a step halves or doubles the wind at most (+1 m/s below 1 m/s): no jump through zero, where the cost is
    # flat below the floor, or far away, where it is flat above the saturation of the whitecaps
    from coxmunk.wind import _gauss_newton
    for target, x0, first in ((50., 1., [1, 2, 4, 8, 16, 32]), (0.5, 8., [8, 4, 2, 1, 0.5])):
        seen = []

        def make(rows):
            def residuals(x):
                seen.append(x[0, 0])
                return (np.maximum(np.abs(x), 1e-2) - target)[..., None]
            return residuals
        np.testing.assert_allclose(_gauss_newton(make, np.arange(1), [x0]), [target], rtol=1e-8)
        seen = np.array(seen)
        assert np.all(seen > 0)
        assert np.all((seen[1:] <= 2 * np.maximum(seen[:-1], 1.)) & (seen[1:] >= seen[:-1] / 2))
        # Gauss-Newton alone would reach the target at the first step
        np.testing.assert_allclose(seen[:len(first)], first)
