import numpy as np
import pytest

from coxmunk import foam
from coxmunk.wind import glint_whitecap, whitecap_coverage

GEOM = np.array([[30., 20., 90.], [40., 35., 150.], [20., 10., 60.]])


def test_water_absorption_values():
    # Segelstein (1981): a few m-1 at 865 nm, of the order of 10^3 m-1 in the SWIR, minimum in the blue
    aw = foam.water_absorption([443., 550., 865., 1610., 2190.])
    assert 0.01 < aw[0] < aw[1] < 0.1
    assert 3 < aw[2] < 8
    assert 300 < aw[3] < 1000 < aw[4] < 3000
    assert np.isnan(foam.water_absorption([200., 3000.])).all()


def test_dierssen2019_polynomial():
    # Figs. 3B and 4A of Dierssen (2019): about 39 % in the visible, 4 % at a_w = 10^3 m-1, 1.3 % at 10^4 m-1
    R = np.polyval(foam.DIERSSEN2019, np.log10([0.05, 1e3, 1e4]))
    assert R == pytest.approx([39.3, 3.9, 1.3], abs=0.1)
    # the reflectance decreases with the absorption between its turning points, a_w = 0.026 and 7600 m-1
    x = np.linspace(-1.55, 3.85, 100)
    assert np.all(np.diff(np.polyval(foam.DIERSSEN2019, x)) < 0)


@pytest.mark.parametrize('model', foam.MODELS)
def test_spectral_factor_visible_is_one(model):
    assert foam.spectral_factor(550., model) == pytest.approx(1.)
    assert np.allclose(foam.spectral_factor([443., 490.], model), 1., atol=0.02)


def test_spectral_factor_models_agree():
    # where both are defined, the two models agree within 0.08
    wl = [665., 865., 1020., 1650.]
    d, f = foam.spectral_factor(wl), foam.spectral_factor(wl, 'frouin1996')
    assert np.max(np.abs(d - f)) < 0.08
    # Frouin et al. (1996): -40 % at 850 nm, -50 % at 1020 nm, -85 % at 1650 nm; NaN beyond
    assert foam.spectral_factor([850., 1020., 1650.], 'frouin1996') == pytest.approx([0.6, 0.5, 0.15])
    assert np.isnan(foam.spectral_factor(2190., 'frouin1996'))


def test_spectral_factor_decreases_swir():
    a = foam.spectral_factor([550., 865., 1610., 2190.])
    assert np.all(np.diff(a) < 0)
    assert a[-1] == pytest.approx(0.064, abs=0.005)


def test_spectral_factor_unknown_model():
    with pytest.raises(ValueError):
        foam.spectral_factor(550., 'koepke')


def test_foam_reflectance():
    assert foam.foam_reflectance(550.) == pytest.approx(0.22)
    # consistent with the former default of glint_whitecap, 0.13 at 865 nm
    assert foam.foam_reflectance(865.) == pytest.approx(0.13, abs=0.015)
    assert foam.foam_reflectance(865., r_vis=0.11) == pytest.approx(foam.foam_reflectance(865.) / 2)
    assert np.shape(foam.foam_reflectance([443., 865.])) == (2,)
    assert isinstance(foam.foam_reflectance(865.), float)


def test_glint_whitecap_wavelength():
    ws = 12.
    ref = glint_whitecap(GEOM, ws)
    # default unchanged: 0.13
    assert np.allclose(ref, glint_whitecap(GEOM, ws, foam_reflectance=0.13))
    # the wavelength sets the foam reflectance, an explicit value has priority
    no_foam = glint_whitecap(GEOM, ws, foam_reflectance=0.)
    S = glint_whitecap(GEOM, ws, wl=2190.)
    ff = whitecap_coverage(ws)
    assert np.allclose(S[:, 0] - no_foam[:, 0], ff * foam.foam_reflectance(2190.))
    assert np.allclose(S[:, 1:], no_foam[:, 1:])
    assert np.allclose(glint_whitecap(GEOM, ws, wl=2190., foam_reflectance=0.13), ref)
    # one wavelength per geometry
    wl = np.array([550., 865., 2190.])
    S = glint_whitecap(GEOM, ws, wl=wl, td=0.9)
    assert np.allclose(S[:, 0] - no_foam[:, 0], ff * 0.9 * foam.foam_reflectance(wl))
