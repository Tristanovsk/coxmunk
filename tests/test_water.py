import numpy as np
import pytest

from coxmunk import sunglint
from coxmunk.water import refractive_index, WL_QF_K, WL_K_MC


@pytest.mark.parametrize('wl, n', [(443, 1.34597), (550, 1.34042), (865, 1.33310), (1610, 1.32006),
                                   (2190, 1.29955), (2499, 1.26732)])
def test_matches_mie_perso_composite(wl, n):
    # n_harmel of mie_perso (refractive_index/water_refractive_index/auxdata.py), 20 degC, 33 PSU
    assert refractive_index(wl) == pytest.approx(n, abs=1e-5)


@pytest.mark.parametrize('wl', [WL_QF_K, WL_K_MC])
def test_composite_is_continuous(wl):
    assert refractive_index(wl - 1e-6) == pytest.approx(refractive_index(wl), abs=1e-6)


def test_hale_querry_and_range():
    # Hale and Querry (1973), pure water: 1.317 at 1.6 um, 1.296 at 2.2 um
    assert refractive_index([1600, 2200], salinity=0) == pytest.approx([1.317, 1.296], abs=4e-3)
    assert np.isnan(refractive_index(3000))
    assert np.isscalar(refractive_index(550))


def test_salinity_temperature_and_broadcasting():
    n = refractive_index(550, temperature=[5, 25], salinity=[[0], [35]])
    assert n.shape == (2, 2)
    assert n[1, 0] > n[0, 0]          # salt raises the index
    assert n[0, 0] > n[0, 1]          # warmer water, lower index
    assert n[1, 0] - n[0, 0] == pytest.approx(0.0065, abs=1e-3)


def test_swir_glint_lower():
    m = refractive_index(2190)
    ratio = sunglint(30, 30, 180, m=m).sunglint(5)[0] / sunglint(30, 30, 180).sunglint(5)[0]
    assert ratio == pytest.approx(((m - 1) / (m + 1)) ** 2 / (0.334 / 2.334) ** 2, rel=0.02)


def test_unknown_model():
    with pytest.raises(ValueError):
        refractive_index(550, model='foo')
